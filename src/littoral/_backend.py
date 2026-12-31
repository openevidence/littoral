"""Native C++20 backend locator and portable just-in-time compiler."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
import platform
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

NATIVE_DIR = Path(__file__).resolve().parent / "_native"
ZLIB_NG_DIR = NATIVE_DIR / "zlib_ng"
SOURCE_FILES = ("amr_ref.z", "embed_amr.py", "main.cpp")

_ZNG_CORE_SRCS = (
    "adler32.c",
    "cpu_features.c",
    "crc32.c",
    "crc32_braid_comb.c",
    "deflate.c",
    "deflate_fast.c",
    "deflate_huff.c",
    "deflate_medium.c",
    "deflate_quick.c",
    "deflate_rle.c",
    "deflate_slow.c",
    "deflate_stored.c",
    "functable.c",
    "inflate.c",
    "inftrees.c",
    "insert_string.c",
    "insert_string_roll.c",
    "trees.c",
    "zutil.c",
)

_ZNG_GENERIC_BASE_SRCS = (
    "arch/generic/adler32_c.c",
    "arch/generic/adler32_fold_c.c",
    "arch/generic/crc32_braid_c.c",
    "arch/generic/crc32_chorba_c.c",
    "arch/generic/crc32_fold_c.c",
)

_ZNG_GENERIC_FALLBACK_SRCS = (
    "arch/generic/chunkset_c.c",
    "arch/generic/compare256_c.c",
    "arch/generic/slide_hash_c.c",
)

_ZNG_X86_SRCS: Tuple[Tuple[str, Tuple[str, ...]], ...] = (
    ("arch/x86/x86_features.c", ()),
    ("arch/x86/chunkset_sse2.c", ()),
    ("arch/x86/chorba_sse2.c", ()),
    ("arch/x86/compare256_sse2.c", ()),
    ("arch/x86/slide_hash_sse2.c", ()),
    ("arch/x86/adler32_ssse3.c", ("-mssse3",)),
    ("arch/x86/chunkset_ssse3.c", ("-mssse3",)),
    ("arch/x86/chorba_sse41.c", ("-msse4.1",)),
    ("arch/x86/adler32_sse42.c", ("-msse4.2",)),
    ("arch/x86/crc32_pclmulqdq.c", ("-msse4.2", "-mpclmul")),
    ("arch/x86/slide_hash_avx2.c", ("-mavx2", "-mbmi2")),
    ("arch/x86/chunkset_avx2.c", ("-mavx2", "-mbmi2")),
    ("arch/x86/compare256_avx2.c", ("-mavx2", "-mbmi2")),
    ("arch/x86/adler32_avx2.c", ("-mavx2", "-mbmi2")),
)

_ZNG_ARM64_SRCS: Tuple[Tuple[str, Tuple[str, ...]], ...] = (
    ("arch/arm/arm_features.c", ()),
    ("arch/arm/crc32_armv8.c", ("-march=armv8-a+crc",)),
)

_SYSTEM_LIB_DIRS = frozenset({
    "/lib",
    "/lib64",
    "/usr/lib",
    "/usr/lib64",
    "/usr/lib/x86_64-linux-gnu",
    "/usr/lib/aarch64-linux-gnu",
})

_ZLIB_NG_PROBE_CODE = (
    "#include <cstdint>\n"
    "#include <cstring>\n"
    "#include <zlib-ng.h>\n"
    "int main(){\n"
    "  const uint8_t in[4] = {'A', 'C', 'G', 'T'};\n"
    "  uint8_t gz[128]{}, out[16]{};\n"
    "  zng_stream ds{};\n"
    "  if (zng_deflateInit2(&ds, 1, Z_DEFLATED, 16 + MAX_WBITS, 8, Z_DEFAULT_STRATEGY) != Z_OK) return 1;\n"
    "  ds.next_in = const_cast<uint8_t*>(in); ds.avail_in = 4;\n"
    "  ds.next_out = gz; ds.avail_out = sizeof(gz);\n"
    "  int dr = zng_deflate(&ds, Z_FINISH);\n"
    "  uint32_t gz_len = static_cast<uint32_t>(sizeof(gz) - ds.avail_out);\n"
    "  zng_deflateEnd(&ds);\n"
    "  if (dr != Z_STREAM_END || gz_len == 0) return 2;\n"
    "  zng_stream is{};\n"
    "  if (zng_inflateInit2(&is, 16 + MAX_WBITS) != Z_OK) return 3;\n"
    "  is.next_in = gz; is.avail_in = gz_len;\n"
    "  is.next_out = out; is.avail_out = sizeof(out);\n"
    "  int ir = zng_inflate(&is, Z_FINISH);\n"
    "  int rr = zng_inflateReset(&is);\n"
    "  zng_inflateEnd(&is);\n"
    "  return (ir == Z_STREAM_END && rr == Z_OK && std::memcmp(in, out, 4) == 0) ? 0 : 4;\n"
    "}\n"
)


def _vendored_zng_files() -> List[Path]:
    if not ZLIB_NG_DIR.is_dir():
        return []
    return sorted(
        p for p in ZLIB_NG_DIR.rglob("*")
        if p.is_file() and p.suffix in (".c", ".h")
    )


def _vendored_zng_digest() -> str:
    h = hashlib.sha256()
    for p in _vendored_zng_files():
        rel = p.relative_to(ZLIB_NG_DIR).as_posix()
        h.update(rel.encode("ascii"))
        h.update(b"\0")
        h.update(p.read_bytes())
    return h.hexdigest()[:16]


def _source_digest() -> str:
    h = hashlib.sha256()
    # Include the same headers that the source package installs. A new
    # implementation header must invalidate a previously compiled reader.
    headers = sorted(p.name for p in NATIVE_DIR.glob("*.hpp") if p.is_file())
    for name in (*SOURCE_FILES, *headers):
        h.update(name.encode("utf-8"))
        h.update(b"\0")
        h.update((NATIVE_DIR / name).read_bytes())
    for p in _vendored_zng_files():
        rel = "zlib_ng/" + p.relative_to(ZLIB_NG_DIR).as_posix()
        h.update(rel.encode("ascii"))
        h.update(b"\0")
        h.update(p.read_bytes())
    return h.hexdigest()[:16]


def _pick_compiler() -> str:
    env_cxx = os.environ.get("CXX")
    if env_cxx:
        found = shutil.which(env_cxx)
        if found:
            return found
    for cand in ("c++", "g++", "clang++"):
        found = shutil.which(cand)
        if found:
            return found
    raise RuntimeError(
        "No C++20 compiler found (tried $CXX, c++, g++, clang++). "
        "Install GCC >= 10 or Clang >= 12 (or Xcode Command Line Tools on macOS)."
    )


def _pick_c_compiler(cxx: str) -> Optional[str]:
    env_cc = os.environ.get("CC")
    if env_cc:
        found = shutil.which(env_cc)
        if found:
            return found
    cxx_path = Path(cxx)
    name = cxx_path.name
    sibling_names: List[str] = []
    if "clang++" in name:
        sibling_names.append(name.replace("clang++", "clang"))
    if "g++" in name:
        sibling_names.append(name.replace("g++", "gcc"))
    if name == "c++":
        sibling_names.append("cc")
    for sname in sibling_names:
        cand = cxx_path.parent / sname
        if cand.is_file() and os.access(cand, os.X_OK):
            return str(cand)
        found = shutil.which(sname)
        if found:
            return found
    for cand in ("cc", "gcc", "clang"):
        found = shutil.which(cand)
        if found:
            return found
    return None


def _openmp_flags(cxx: str) -> Tuple[List[str], List[str]]:
    """Return (cflags, ldflags) for OpenMP on Linux/macOS, or -Wno-unknown-pragmas fallback."""
    if os.environ.get("LITTORAL_NO_OPENMP") == "1":
        return ["-Wno-unknown-pragmas"], []
    code = "#include <omp.h>\nint main(){ return omp_get_max_threads() > 0 ? 0 : 1; }\n"
    candidates: List[Tuple[List[str], List[str]]] = [(["-fopenmp"], ["-fopenmp"])]
    if sys.platform == "darwin":
        prefixes: List[str] = []
        for env_var in ("LIBOMP_PREFIX", "HOMEBREW_PREFIX"):
            val = os.environ.get(env_var)
            if val:
                prefixes.append(val if env_var == "LIBOMP_PREFIX" else os.path.join(val, "opt", "libomp"))
        prefixes.extend(["/opt/homebrew/opt/libomp", "/usr/local/opt/libomp"])
        brew = shutil.which("brew")
        if brew:
            proc_b = subprocess.run([brew, "--prefix", "libomp"], capture_output=True, text=True)
            if proc_b.returncode == 0 and proc_b.stdout.strip():
                prefixes.insert(0, proc_b.stdout.strip())
        seen_p: set[str] = set()
        for pref in prefixes:
            if not pref or pref in seen_p:
                continue
            seen_p.add(pref)
            inc = Path(pref) / "include"
            lib = Path(pref) / "lib"
            if (inc / "omp.h").is_file() and _has_lib(lib, "omp"):
                ld = [f"-L{lib}", "-lomp"]
                if os.environ.get("CIBUILDWHEEL") != "1" and _has_shared_lib(lib, "omp"):
                    ld.append(f"-Wl,-rpath,{lib}")
                candidates.append((["-Xpreprocessor", "-fopenmp", f"-I{inc}"], ld))
    with tempfile.TemporaryDirectory(prefix="littoral_omp_") as td:
        src = Path(td) / "t.cpp"
        out = Path(td) / "t"
        src.write_text(code, encoding="utf-8")
        for cf, lf in candidates:
            proc = subprocess.run(
                [cxx, "-std=c++20", *cf, str(src), *lf, "-o", str(out)],
                capture_output=True,
                text=True,
            )
            if proc.returncode == 0:
                return cf, lf
    return ["-Wno-unknown-pragmas"], []


def _probe_c_header(cc: str, header: str) -> bool:
    code = f"#include <{header}>\nint main(void){{ return 0; }}\n"
    with tempfile.TemporaryDirectory(prefix="littoral_chdr_") as td:
        src = Path(td) / "t.c"
        obj = Path(td) / "t.o"
        src.write_text(code, encoding="utf-8")
        proc = subprocess.run([cc, "-std=c11", "-c", str(src), "-o", str(obj)], capture_output=True, text=True)
        return proc.returncode == 0


def _probe_c_flag(cc: str, flag: str) -> bool:
    with tempfile.TemporaryDirectory(prefix="littoral_cflg_") as td:
        src = Path(td) / "t.c"
        obj = Path(td) / "t.o"
        src.write_text("int littoral_flag_probe(void){ return 0; }\n", encoding="utf-8")
        proc = subprocess.run([cc, "-std=c11", flag, "-c", str(src), "-o", str(obj)], capture_output=True, text=True)
        return proc.returncode == 0


def _probe_ld_export_symbol(cxx: str, symbol: str) -> List[str]:
    """Return Linux linker flags exporting `symbol` in .dynsym for static vendored libraries."""
    if not sys.platform.startswith("linux"):
        return []
    code = f'extern "C" int {symbol}() {{ return 0; }} int main() {{ return {symbol}(); }}\n'
    with tempfile.TemporaryDirectory(prefix="littoral_ldexp_") as td:
        src = Path(td) / "t.cpp"
        out = Path(td) / "t"
        src.write_text(code, encoding="utf-8")
        for flag in (f"-Wl,--export-dynamic-symbol={symbol}", "-rdynamic"):
            proc = subprocess.run(
                [cxx, "-std=c++20", "-fPIE", "-pie", str(src), flag, "-o", str(out)],
                capture_output=True,
                text=True,
            )
            if proc.returncode == 0:
                return [flag]
    return []


def _is_system_lib_dir(d: Path) -> bool:
    try:
        resolved = str(d.resolve())
    except OSError:
        resolved = str(d)
    return str(d) in _SYSTEM_LIB_DIRS or resolved in _SYSTEM_LIB_DIRS


def _has_lib(lib_dir: Path, stem: str) -> bool:
    return (
        lib_dir.is_dir()
        and any(
            (lib_dir / f"lib{stem}{ext}").exists()
            for ext in (".so", ".dylib", ".a")
        )
    )


def _has_shared_lib(lib_dir: Path, stem: str) -> bool:
    return (
        lib_dir.is_dir()
        and any(
            (lib_dir / f"lib{stem}{ext}").exists()
            for ext in (".so", ".dylib")
        )
    )


def _pkg_config_dirs(pkg: str) -> Tuple[List[Path], List[Path]]:
    """Query pkg-config for include and library directories of `pkg`."""
    pc = shutil.which("pkg-config")
    if not pc:
        return [], []
    inc_dirs: List[Path] = []
    lib_dirs: List[Path] = []
    for flag, dst, prefix in (("--cflags-only-I", inc_dirs, "-I"), ("--libs-only-L", lib_dirs, "-L")):
        proc = subprocess.run([pc, flag, pkg], capture_output=True, text=True)
        if proc.returncode != 0:
            return [], []
        for tok in shlex.split(proc.stdout):
            if tok.startswith(prefix) and len(tok) > len(prefix):
                p = Path(tok[len(prefix):])
                if p.is_dir() and p not in dst:
                    dst.append(p)
    return inc_dirs, lib_dirs


def _candidate_prefixes() -> List[Path]:
    raw = [
        os.environ.get("CONDA_PREFIX"),
        os.environ.get("PREFIX"),
        sys.prefix,
        getattr(sys, "base_prefix", None),
        "/opt/homebrew",
        "/usr/local",
        "/usr",
    ]
    out: List[Path] = []
    seen: set[str] = set()
    for item in raw:
        if not item:
            continue
        p = Path(item)
        key = str(p)
        if key not in seen and p.is_dir():
            seen.add(key)
            out.append(p)
    return out


def _lib_subdirs(prefix: Path) -> List[Path]:
    cands = [
        prefix / "lib",
        prefix / "lib64",
        prefix / "lib" / "x86_64-linux-gnu",
        prefix / "lib" / "aarch64-linux-gnu",
    ]
    return [d for d in cands if d.is_dir()]


def _run_zng_probe(cxx: str, cflags: Sequence[str], ldflags: Sequence[str]) -> bool:
    with tempfile.TemporaryDirectory(prefix="littoral_zng_") as td:
        src = Path(td) / "t.cpp"
        out = Path(td) / "t"
        src.write_text(_ZLIB_NG_PROBE_CODE, encoding="utf-8")
        cmd = [cxx, "-std=c++20", *cflags, str(src), *ldflags, "-o", str(out)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            return False
        run_proc = subprocess.run([str(out)], capture_output=True, text=True)
        return run_proc.returncode == 0


def _try_compile_and_run_zng(
    cxx: str,
    inc_dirs: List[Path],
    lib_dirs: List[Path],
) -> Optional[Tuple[List[str], List[str]]]:
    cflags: List[str] = []
    ldflags: List[str] = []
    for d in inc_dirs:
        cflags += ["-I", str(d)]
    for d in lib_dirs:
        ldflags += ["-L", str(d)]
        if _has_shared_lib(d, "z-ng") and not _is_system_lib_dir(d):
            ldflags.append(f"-Wl,-rpath,{d}")
    ldflags.append("-lz-ng")
    if not _run_zng_probe(cxx, cflags, ldflags):
        return None
    return cflags, ldflags


def _probe_zlib_ng(cxx: str, inc_dir: Optional[Path] = None, lib_dir: Optional[Path] = None) -> bool:
    """Return True if zlib-ng headers and library compile, link, and execute cleanly."""
    if os.environ.get("LITTORAL_NO_ZLIB_NG") == "1":
        return False
    inc_list = [inc_dir] if (inc_dir is not None and inc_dir.is_dir()) else []
    lib_list = [lib_dir] if (lib_dir is not None and _has_lib(lib_dir, "z-ng")) else []
    return _try_compile_and_run_zng(cxx, inc_list, lib_list) is not None


def _detect_zlib_ng(cxx: str) -> Optional[Tuple[List[str], List[str]]]:
    """Auto-detect system zlib-ng across pkg-config, conda/venv/prefix, and system paths."""
    if os.environ.get("LITTORAL_NO_ZLIB_NG") == "1":
        return None
    candidates: List[Tuple[List[Path], List[Path]]] = []
    pc_inc, pc_lib = _pkg_config_dirs("zlib-ng")
    if pc_inc or pc_lib:
        candidates.append((pc_inc, pc_lib))
    for prefix in _candidate_prefixes():
        inc = prefix / "include"
        if not (inc / "zlib-ng.h").is_file():
            continue
        libs = [d for d in _lib_subdirs(prefix) if _has_lib(d, "z-ng")]
        if libs:
            candidates.append(([inc], libs[:1]))
        else:
            candidates.append(([inc], []))
    # Final fallback: compiler default include/library search paths.
    candidates.append(([], []))

    seen_keys: set[Tuple[Tuple[str, ...], Tuple[str, ...]]] = set()
    for inc_dirs, lib_dirs in candidates:
        key = (tuple(str(p) for p in inc_dirs), tuple(str(p) for p in lib_dirs))
        if key in seen_keys:
            continue
        seen_keys.add(key)
        flags = _try_compile_and_run_zng(cxx, inc_dirs, lib_dirs)
        if flags is not None:
            return flags
    return None


def _cache_root() -> Path:
    xdg = os.environ.get("XDG_CACHE_HOME")
    base = Path(xdg) if xdg else (Path.home() / ".cache")
    return base / "littoral"


def _build_vendored_zlib_ng(cxx: str) -> Optional[Tuple[List[str], List[str]]]:
    """Compile bundled zlib-ng 2.3.3 C subset into a cached static archive with runtime SIMD dispatch."""
    if os.environ.get("LITTORAL_NO_ZLIB_NG") == "1":
        return None
    if not (ZLIB_NG_DIR / "zlib-ng.h").is_file():
        return None
    cc = _pick_c_compiler(cxx)
    ar = shutil.which("ar")
    if not cc or not ar:
        return None

    mach = platform.machine().lower()
    is_x86_64 = mach in ("x86_64", "amd64")
    is_arm64 = mach in ("aarch64", "arm64")

    cc_sig = hashlib.sha256(f"{cc}:{sys.platform}:{mach}".encode("utf-8")).hexdigest()[:10]
    zng_sig = _vendored_zng_digest()
    archive_path = _cache_root() / f"zng-{sys.platform}-{mach}-{cc_sig}-{zng_sig}" / "libzng_vendored.a"

    export_flags = _probe_ld_export_symbol(cxx, "zng_inflate")
    cflags = ["-I", str(ZLIB_NG_DIR)]
    ldflags = [str(archive_path), *export_flags]

    if archive_path.is_file() and _run_zng_probe(cxx, cflags, ldflags):
        return cflags, ldflags

    defs: List[str] = [
        "-DZLIBNG_NATIVE_API",
        "-DWITH_OPTIM",
        "-DHAVE_ATTRIBUTE_ALIGNED",
        "-DHAVE_BUILTIN_ASSUME_ALIGNED",
        "-DHAVE_BUILTIN_CTZ",
        "-DHAVE_BUILTIN_CTZLL",
        "-DHAVE_VISIBILITY_HIDDEN",
        "-DHAVE_VISIBILITY_INTERNAL",
    ]
    if sys.platform.startswith("linux"):
        defs += ["-D_LARGEFILE64_SOURCE=1", "-D__USE_LARGEFILE64"]

    compile_units: List[Tuple[str, Tuple[str, ...]]] = [
        (s, ()) for s in (*_ZNG_CORE_SRCS, *_ZNG_GENERIC_BASE_SRCS)
    ]

    if is_x86_64:
        defs += [
            "-DHAVE_CPUID_GNU",
            "-DX86_FEATURES",
            "-DX86_SSE2",
            "-DX86_SSSE3",
            "-DX86_SSE41",
            "-DX86_SSE42",
            "-DX86_PCLMULQDQ_CRC",
            "-DX86_AVX2",
        ]
        compile_units.extend(_ZNG_X86_SRCS)
    elif is_arm64:
        defs += ["-DARM_FEATURES", "-DARM_CRC32", "-DWITH_ALL_FALLBACKS"]
        if sys.platform.startswith("linux") and _probe_c_header(cc, "sys/auxv.h"):
            defs += ["-DHAVE_SYS_AUXV_H", "-DARM_AUXV_HAS_CRC32"]
        if _probe_c_header(cc, "arm_acle.h"):
            defs += ["-DHAVE_ARM_ACLE_H", "-DARM_CRC32_INTRIN"]
        crc_flag = ("-march=armv8-a+crc",) if _probe_c_flag(cc, "-march=armv8-a+crc") else ()
        for src_rel, extra in _ZNG_ARM64_SRCS:
            compile_units.append((src_rel, crc_flag if src_rel.endswith("crc32_armv8.c") else extra))
        compile_units.extend((s, ()) for s in _ZNG_GENERIC_FALLBACK_SRCS)
    else:
        defs.append("-DDISABLE_RUNTIME_CPU_DETECTION")
        compile_units.extend((s, ()) for s in _ZNG_GENERIC_FALLBACK_SRCS)

    base_c_flags: List[str] = [
        cc, "-std=c11", "-O3", "-ffp-contract=off", "-DNDEBUG",
        "-Wall", "-Wextra", "-I", str(ZLIB_NG_DIR), *defs,
    ]
    if sys.platform.startswith("linux"):
        base_c_flags.append("-fPIE")

    with tempfile.TemporaryDirectory(prefix="littoral_zng_bld_") as td:
        td_path = Path(td)

        def _compile_one(unit: Tuple[str, Tuple[str, ...]]) -> Path:
            rel, extra = unit
            obj = td_path / (rel.replace("/", "_") + ".o")
            cmd = [*base_c_flags, *extra, "-c", str(ZLIB_NG_DIR / rel), "-o", str(obj)]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode != 0:
                raise RuntimeError(f"Failed compiling vendored zlib-ng {rel}:\n{proc.stderr}")
            return obj

        try:
            max_workers = max(1, min(8, os.cpu_count() or 1))
            with ThreadPoolExecutor(max_workers=max_workers) as pool:
                objs = list(pool.map(_compile_one, compile_units))
            archive_path.parent.mkdir(parents=True, exist_ok=True)
            tmp_ar = archive_path.with_suffix(f".a.tmp.{os.getpid()}")
            proc = subprocess.run([ar, "rcs", str(tmp_ar), *(str(o) for o in objs)], capture_output=True, text=True)
            if proc.returncode != 0:
                tmp_ar.unlink(missing_ok=True)
                return None
            os.replace(tmp_ar, archive_path)
        except Exception:
            return None

    if not _run_zng_probe(cxx, cflags, ldflags):
        return None
    return cflags, ldflags


def _detect_zlib_fallback() -> Tuple[List[str], List[str]]:
    """Return include/link flags for standard system or prefix zlib (-lz)."""
    cflags: List[str] = []
    ldflags: List[str] = []
    prefix = os.environ.get("CONDA_PREFIX") or os.environ.get("PREFIX") or sys.prefix
    inc_dir = Path(prefix) / "include"
    lib_dir = Path(prefix) / "lib"
    if (inc_dir / "zlib.h").is_file():
        cflags += ["-I", str(inc_dir)]
    if _has_lib(lib_dir, "z"):
        ldflags += ["-L", str(lib_dir)]
        if _has_shared_lib(lib_dir, "z") and not _is_system_lib_dir(lib_dir):
            ldflags.append(f"-Wl,-rpath,{lib_dir}")
    ldflags.append("-lz")
    return cflags, ldflags


def _env_variant_tag() -> str:
    parts: List[str] = []
    if os.environ.get("LITTORAL_NO_ZLIB_NG") == "1":
        parts.append("nozng")
    if os.environ.get("LITTORAL_NO_OPENMP") == "1":
        parts.append("noomp")
    if os.environ.get("LITTORAL_DEBUG") == "1":
        parts.append("dbg")
    cxx_ov = os.environ.get("CXX", "").strip()
    flags_ov = os.environ.get("CXXFLAGS", "").strip()
    if cxx_ov or flags_ov:
        parts.append("cxx" + hashlib.sha256(f"{cxx_ov}\0{flags_ov}".encode("utf-8")).hexdigest()[:12])
    return ("-" + "-".join(parts)) if parts else ""


def _cache_binary_path(digest: str) -> Path:
    tag = f"{sys.platform}-{platform.machine()}-{digest}{_env_variant_tag()}"
    return _cache_root() / tag / "littoral"


def build_native(force: bool = False, output_path: Optional[Path] = None) -> Path:
    """Compile the native C++20 LITTORAL binary portably and return its path."""
    digest = _source_digest()
    dst = Path(output_path) if output_path is not None else _cache_binary_path(digest)
    if dst.is_file() and os.access(dst, os.X_OK) and not force:
        return dst
    cxx = _pick_compiler()
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(f".tmp.{os.getpid()}")
    cmd: List[str] = [cxx, "-std=c++20", "-O3", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-pthread"]
    _dbg = os.environ.get("LITTORAL_DEBUG") == "1" or "-fsanitize=" in os.environ.get("CXXFLAGS", "")
    if not _dbg:
        cmd.append("-g0")
    if sys.platform.startswith("linux"):
        cmd += ["-fPIE", "-pie"]
        if not _dbg:
            cmd.append("-Wl,-s")
    elif sys.platform == "darwin" and not _dbg:
        cmd.append("-Wl,-S")
    omp_cflags, omp_ldflags = _openmp_flags(cxx)
    cmd += omp_cflags
    zng_flags = None if os.environ.get("CIBUILDWHEEL") == "1" else _detect_zlib_ng(cxx)
    if zng_flags is None:
        zng_flags = _build_vendored_zlib_ng(cxx)
    if zng_flags is not None:
        z_cflags, z_ldflags = zng_flags
        cmd.append("-DLITTORAL_USE_ZLIB_NG")
    else:
        z_cflags, z_ldflags = _detect_zlib_fallback()
    embed_s = dst.parent / f"amr_ref_embed_{os.getpid()}.S"
    subprocess.run([sys.executable, str(NATIVE_DIR / "embed_amr.py"), str(NATIVE_DIR / "amr_ref.z"), str(embed_s)], check=True)
    try:
        cmd += ["-I", str(NATIVE_DIR), *z_cflags, str(NATIVE_DIR / "main.cpp"), str(embed_s), *z_ldflags, *omp_ldflags, "-o", str(tmp)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
    finally:
        embed_s.unlink(missing_ok=True)
    if proc.returncode != 0:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"Failed to compile LITTORAL native engine:\n{proc.stderr}")
    os.chmod(tmp, 0o755)
    os.replace(tmp, dst)
    if output_path is not None and dst.name == "_littoral":
        dst.with_suffix(".digest").write_text(digest + "\n", encoding="ascii")
    return dst


def get_binary() -> Path:
    """Return path to a ready-to-run LITTORAL binary, compiling on first use."""
    override = os.environ.get("LITTORAL_BIN")
    if override:
        p = Path(override)
        if not (p.is_file() and os.access(p, os.X_OK)):
            raise FileNotFoundError(f"LITTORAL_BIN is not executable: {p}")
        return p
    bundled = Path(__file__).resolve().parent / "_littoral"
    sig_file = bundled.with_suffix(".digest")
    if not _env_variant_tag() and bundled.is_file() and os.access(bundled, os.X_OK) and sig_file.is_file():
        if sig_file.read_text(encoding="ascii").strip() == _source_digest():
            return bundled
    return build_native(force=False)
