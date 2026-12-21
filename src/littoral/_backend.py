"""Native C++20 backend locator and portable just-in-time compiler."""
from __future__ import annotations

import hashlib
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import List, Optional

NATIVE_DIR = Path(__file__).resolve().parent / "_native"
SOURCE_FILES = (
    "io_util.hpp",
    "types.hpp",
    "stats.hpp",
    "chainer.hpp",
    "index_io.hpp",
    "stream_index.hpp",
    "profiler.hpp",
    "main.cpp",
)


def _source_digest() -> str:
    h = hashlib.sha256()
    for name in SOURCE_FILES:
        h.update(name.encode("ascii"))
        h.update(b"\0")
        h.update((NATIVE_DIR / name).read_bytes())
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


def _probe_openmp(cxx: str) -> bool:
    """Return True if the selected compiler supports OpenMP compile + link."""
    if sys.platform == "darwin" or os.environ.get("LITTORAL_NO_OPENMP") == "1":
        return False
    code = "#include <omp.h>\nint main(){ return omp_get_max_threads() > 0 ? 0 : 1; }\n"
    with tempfile.TemporaryDirectory(prefix="littoral_omp_") as td:
        src = Path(td) / "t.cpp"
        out = Path(td) / "t"
        src.write_text(code, encoding="utf-8")
        proc = subprocess.run(
            [cxx, "-std=c++20", "-fopenmp", str(src), "-o", str(out)],
            capture_output=True,
            text=True,
        )
        return proc.returncode == 0


def _probe_zlib_ng(cxx: str, inc_dir: Path, lib_dir: Path) -> bool:
    """Return True if zlib-ng headers and library compile and link cleanly."""
    if os.environ.get("LITTORAL_NO_ZLIB_NG") == "1":
        return False
    code = (
        "#include <cstring>\n"
        "#include <zlib-ng.h>\n"
        "int main(){\n"
        "  zng_stream s; std::memset(&s, 0, sizeof(s));\n"
        "  if (zng_inflateInit2(&s, 16 + MAX_WBITS) != Z_OK) return 1;\n"
        "  zng_inflateEnd(&s);\n"
        "  std::memset(&s, 0, sizeof(s));\n"
        "  if (zng_deflateInit2(&s, 1, Z_DEFLATED, 16 + MAX_WBITS, 8, Z_DEFAULT_STRATEGY) != Z_OK) return 1;\n"
        "  zng_deflateEnd(&s);\n"
        "  return 0;\n"
        "}\n"
    )
    with tempfile.TemporaryDirectory(prefix="littoral_zng_") as td:
        src = Path(td) / "t.cpp"
        out = Path(td) / "t"
        src.write_text(code, encoding="utf-8")
        cmd = [cxx, "-std=c++20"]
        if inc_dir.is_dir():
            cmd += ["-I", str(inc_dir)]
        cmd += [str(src)]
        if lib_dir.is_dir() and ((lib_dir / "libz-ng.so").exists() or (lib_dir / "libz-ng.dylib").exists()):
            cmd += ["-L", str(lib_dir), f"-Wl,-rpath,{lib_dir}"]
        cmd += ["-lz-ng", "-o", str(out)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        return proc.returncode == 0


def _cache_binary_path(digest: str) -> Path:
    xdg = os.environ.get("XDG_CACHE_HOME")
    base = Path(xdg) if xdg else (Path.home() / ".cache")
    tag = f"{sys.platform}-{platform.machine()}-{digest}"
    return base / "littoral" / tag / "littoral"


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
    if sys.platform.startswith("linux"):
        cmd += ["-fPIE", "-pie"]
    if _probe_openmp(cxx):
        cmd.append("-fopenmp")
    prefix = os.environ.get("CONDA_PREFIX") or sys.prefix
    inc_dir = Path(prefix) / "include"
    lib_dir = Path(prefix) / "lib"
    use_zng = _probe_zlib_ng(cxx, inc_dir, lib_dir)
    if use_zng:
        cmd.append("-DLITTORAL_USE_ZLIB_NG")
    cmd += ["-I", str(NATIVE_DIR)]
    if inc_dir.is_dir():
        cmd += ["-I", str(inc_dir)]
    cmd += [str(NATIVE_DIR / "main.cpp")]
    if lib_dir.is_dir() and (
        (use_zng and ((lib_dir / "libz-ng.so").exists() or (lib_dir / "libz-ng.dylib").exists()))
        or (not use_zng and ((lib_dir / "libz.so").exists() or (lib_dir / "libz.dylib").exists()))
    ):
        cmd += ["-L", str(lib_dir), f"-Wl,-rpath,{lib_dir}"]
    cmd += ["-lz-ng" if use_zng else "-lz", "-o", str(tmp)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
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
    if bundled.is_file() and os.access(bundled, os.X_OK) and sig_file.is_file():
        if sig_file.read_text(encoding="ascii").strip() == _source_digest():
            return bundled
    return build_native(force=False)
