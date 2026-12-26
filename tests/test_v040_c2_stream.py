# Permanent C2-stream (read-once fused verify-and-project, rolling ranks, unlinked spill) tests.
from __future__ import annotations

import json
import os
import shutil
import resource
import signal
import stat
import struct
import subprocess
import time
from pathlib import Path

import littoral
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, sample_reads, write_fq_gz


def _build_cpp(tmp_path: Path, name: str, code: str, openmp: bool = True) -> Path:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(code)
    cmd = [cxx, "-std=c++20", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-I", str(nat)]
    if openmp:
        _op = tmp_path / "_omp_probe"
        if subprocess.run(
            [cxx, "-fopenmp", "-x", "c++", "-", "-o", str(_op)],
            input="int main(){return 0;}\n", text=True, capture_output=True,
        ).returncode == 0:
            cmd.append("-fopenmp")
        _op.unlink(missing_ok=True)
    zng_inc = next(
        (str(p) for p in [os.environ.get("CONDA_PREFIX"), _sys.prefix, Path(cxx).resolve().parent.parent]
         if p and (Path(p) / "include" / "zlib-ng.h").exists()),
        None,
    )
    if zng_inc:
        cmd += ["-DLITTORAL_USE_ZLIB_NG", "-I", str(Path(zng_inc) / "include"), str(src),
                "-L", str(Path(zng_inc) / "lib"), f"-Wl,-rpath,{Path(zng_inc) / 'lib'}", "-lz-ng", "-lpthread", "-o", str(exe)]
    else:
        cmd += [str(src), "-lz", "-lpthread", "-o", str(exe)]
    subprocess.run(cmd, check=True)
    return exe


def _build_mini_index_and_reads(tmp_path: Path):
    g1 = make_random_genome(120_000, seed=9201)
    g2 = make_random_genome(120_000, seed=9202)
    g3 = make_random_genome(120_000, seed=9203)
    host = make_random_genome(150_000, seed=9204)
    amr = make_random_genome(3_000, seed=9205)

    for fn, seq in [("g1.fa", g1), ("g2.fa", g2), ("g3.fa", g3), ("host.fa", host)]:
        (tmp_path / fn).write_text(f">{fn[:-3]}\n{seq}\n")
    (tmp_path / "amr.fa").write_text(f">AMR001|blaTEST\n{amr}\n")
    (tmp_path / "manifest.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{tmp_path / 'g1.fa'}\t1001\t1001\t2001\t3001\tbacteria\t{len(g1)}\tBug alpha\n"
        f"G2\t{tmp_path / 'g2.fa'}\t1002\t1002\t2002\t3001\tbacteria\t{len(g2)}\tBug beta\n"
        f"G3\t{tmp_path / 'g3.fa'}\t1003\t1003\t2003\t3002\tbacteria\t{len(g3)}\tBug gamma\n"
    )
    (tmp_path / "tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tother\troot\n"
        "3001\t1\tfamily\tFamA\n"
        "3002\t1\tfamily\tFamB\n"
        "2001\t3001\tgenus\tGenA\n"
        "2002\t3001\tgenus\tGenB\n"
        "2003\t3002\tgenus\tGenC\n"
        "1001\t2001\tspecies\tBug alpha\n"
        "1002\t2002\tspecies\tBug beta\n"
        "1003\t2003\tspecies\tBug gamma\n"
    )
    idx_p = tmp_path / "stream.lit"
    littoral.build_index(tmp_path / "manifest.tsv", tmp_path / "tax.tsv", idx_p,
                         host=tmp_path / "host.fa", amr=tmp_path / "amr.fa", threads=2)

    r1, r2 = [], []
    for seq, n_pairs, s0 in [(g1, 11000, 111), (g2, 5500, 222), (host, 1500, 333), (amr, 300, 444)]:
        r1.extend(sample_reads(seq, n_pairs, 150, seed=s0))
        r2.extend(sample_reads(seq, n_pairs, 150, seed=s0 + 1000))
    uncls = make_random_genome(100_000, seed=9991)
    r1.extend(sample_reads(uncls, 500, 150, seed=555))
    r2.extend(sample_reads(uncls, 500, 150, seed=1555))
    fq1, fq2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    write_fq_gz(fq1, r1)
    write_fq_gz(fq2, r2)
    return idx_p, fq1, fq2


def test_c2_stream_3way_exact_byte_parity_and_cleanup(tmp_path: Path):
    idx_p, fq1, fq2 = _build_mini_index_and_reads(tmp_path)

    o_mmap = tmp_path / "o_mmap"
    o_stream_1t = tmp_path / "o_stream_1t"
    o_stream_4t = tmp_path / "o_stream_4t"

    sm_m = littoral.profile(idx_p, fq1, o_mmap, r2=fq2, threads=4, emit_reads=True, emit_unclassified=True, index_mode="mmap")
    sm_r1 = littoral.profile(idx_p, fq1, o_stream_1t, r2=fq2, threads=1, emit_reads=True, emit_unclassified=True, index_mode="stream")
    sm_r4 = littoral.profile(idx_p, fq1, o_stream_4t, r2=fq2, threads=4, emit_reads=True, emit_unclassified=True, index_mode="stream")

    assert sm_m["index_mode"] == "mmap"
    assert sm_r1["index_mode"] == "stream"
    assert sm_r4["index_mode"] == "stream"
    assert sm_r4["projected_bytes"] > 0

    for fn in ["species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv", "reads.tsv", "unclassified.fastq.gz"]:
        ref_b = (o_mmap / fn).read_bytes()
        assert (o_stream_1t / fn).read_bytes() == ref_b, f"stream 1t mismatch on {fn}"
        assert (o_stream_4t / fn).read_bytes() == ref_b, f"stream 4t mismatch on {fn}"

    # Forced-spill stream mode + empty FASTQ integrity check
    harness = r'''
#include "profiler.hpp"
#include <cstdlib>
int main(int argc, char** argv) {
    if (argc < 8) return 99;
    litd::ProfileConfig cfg;
    cfg.index_path = argv[1];
    cfg.r1_path = argv[2];
    cfg.r2_path = argv[3];
    cfg.out_dir = argv[4];
    cfg.threads = std::atoi(argv[5]);
    cfg.index_mode = litd::IndexMode::STREAM;
    cfg.stripe_count_override = static_cast<uint32_t>(std::atoi(argv[6]));
    cfg.stripe_ram_budget = static_cast<size_t>(std::strtoull(argv[7], nullptr, 10));
    cfg.stream_window_units = (argc > 8) ? static_cast<uint64_t>(std::strtoull(argv[8], nullptr, 10)) : 1ULL;
    cfg.emit_unclassified = true;
    cfg.emit_reads = true;
    return litd::profile_reads(cfg);
}
'''
    exe = _build_cpp(tmp_path, "stream_prof_harness", harness)
    spool_dir = tmp_path / "spool_stream"
    spool_dir.mkdir()
    env = os.environ.copy()
    env["TMPDIR"] = str(spool_dir)

    for wu in (1, 3):
        od = tmp_path / f"o_spill_wu{wu}"
        od.mkdir()
        subprocess.run([str(exe), str(idx_p), str(fq1), str(fq2), str(od), "4", "32", str(1 << 20), str(wu)],
                       env=env, check=True)
        import gzip as _gz
        for fn in ["species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv", "reads.tsv", "unclassified.fastq.gz"]:
            if fn.endswith(".gz"):
                assert _gz.decompress((od / fn).read_bytes()) == _gz.decompress((o_mmap / fn).read_bytes()), f"spilled stream wu={wu} mismatch on {fn}"
            else:
                assert (od / fn).read_bytes() == (o_mmap / fn).read_bytes(), f"spilled stream wu={wu} mismatch on {fn}"
        sm_sp = json.loads((od / "summary.json").read_text())
        assert sm_sp["spill_bytes"] > 0
    assert list(spool_dir.iterdir()) == [], f"Leaked spool files: {list(spool_dir.iterdir())}"

    # SIGTERM mid-run must leave ZERO temp files in TMPDIR (unlinked FDs)
    o_term = tmp_path / "o_sigterm"
    o_term.mkdir()
    proc = subprocess.Popen([str(exe), str(idx_p), str(fq1), str(fq2), str(o_term), "1", "32", str(1 << 20), "1"],
                            env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    time.sleep(0.05)
    if proc.poll() is None:
        proc.send_signal(signal.SIGTERM)
        proc.wait(timeout=10)
    assert list(spool_dir.iterdir()) == [], f"Leaked spool files after SIGTERM: {list(spool_dir.iterdir())}"


def test_c2_stream_corruption_key54_and_read_once_boundary_invariants(tmp_path: Path):
    idx_p, fq1, fq2 = _build_mini_index_and_reads(tmp_path)
    empty_fq = tmp_path / "empty.fq"
    empty_fq.write_text("")

    data = bytearray(idx_p.read_bytes())
    sz = len(data)
    meta_len = struct.unpack_from("<Q", data, 16)[0]
    hdr_off = ((24 + meta_len + 7) // 8) * 8
    fmt_ver = struct.unpack_from("<I", data, hdr_off)[0]
    if fmt_ver == 2:
        w = struct.unpack_from("<10I28Q", data, hdr_off)
        off_prefix, off_ks, off_val, off_ov = w[27], w[28], w[29], w[30]
        hdr_sz = 264
    else:
        assert fmt_ver == 3
        w = struct.unpack_from("<14I32Q", data, hdr_off)
        off_prefix, off_ks, off_val, off_ov = w[34], w[35], w[36], w[37]
        hdr_sz = 312
    begin = hdr_off + hdr_sz
    end = sz - 16

    # Bit flips at magic, metadata JSON, padding, header, front, prefix, key_suf, val, overflow, tail must ALL be refused
    # even on an EMPTY FASTQ, leaving ZERO files in out_dir!
    bin_p = str(littoral.get_binary())
    probe_offsets = [0, 15, 16, 24, 24 + meta_len - 1, hdr_off - 1, hdr_off, hdr_off + hdr_sz - 1, begin, off_prefix, off_ks, off_val, off_ov, end - 1, sz - 1]
    for pos in probe_offsets:
        dmg = tmp_path / f"dmg_{pos}.lit"
        buf = bytearray(data)
        buf[pos] ^= 1
        dmg.write_bytes(buf)
        od = tmp_path / f"od_{pos}"
        od.mkdir()
        r = subprocess.run([bin_p, "profile", "--index", str(dmg), "--r1", str(empty_fq),
                            "--out-dir", str(od), "--index-mode", "stream", "--emit-reads"],
                           capture_output=True, text=True)
        assert r.returncode == 2, f"Bit flip at offset {pos} was NOT rejected (rc={r.returncode})"
        assert list(od.iterdir()) == [], f"Leftover files in out_dir for corrupt offset {pos}: {list(od.iterdir())}"

    # Verify key >= 2^54 guard and read-once accounting directly on stream_index.hpp
    join_code = r'''
#include "stream_index.hpp"
#include <iostream>
int main(int argc, char** argv) {
    if (argc < 2) return 99;
    std::string err;
    litd::stream::ExternalKeySorter eks;
    if (!eks.init(4, 4096, err)) return 10;
    // Key >= 2^54 must be refused!
    if (eks.push(1ULL << 54, err)) return 11;
    // Read-once full scan of archive must read every body byte exactly once.
    litd::stream::StreamArchive a;
    if (!a.open(argv[1], err)) { std::cerr << err << "\n"; return 12; }
    litd::stream::ReadOnceAccounting acc;
    bool ok = a.hdr.has_amr
        ? acc.init(a, {a.hdr.off_prefix, a.hdr.off_key_suf, a.hdr.off_val, a.hdr.off_overflow, a.tail_start}, true, 1, err)
        : acc.init(a, {a.hdr.off_prefix, a.hdr.off_key_suf, a.hdr.off_val, a.hdr.off_overflow}, true, 1, err);
    if (!ok) { std::cerr << err << "\n"; return 13; }
    litd::stream::StreamCursor front, suf, val, ov;
    litd::stream::RollingRankDirectory rdir;
    if (!front.init(a, acc, a.begin, a.hdr.off_prefix, 1, err) || !front.drain(err)) return 14;
    if (!rdir.init(a, acc, 1, err) || !rdir.finish(err)) return 15;
    if (!suf.init(a, acc, a.hdr.off_key_suf, a.hdr.off_val, 1, err) || !suf.drain(err)) return 16;
    if (!val.init(a, acc, a.hdr.off_val, a.hdr.off_overflow, 1, err) || !val.drain(err)) return 17;
    if (!ov.init(a, acc, a.hdr.off_overflow, a.tail_start, 1, err) || !ov.drain(err)) return 18;
    if (a.hdr.has_amr) {
        litd::stream::StreamCursor tail;
        if (!tail.init(a, acc, a.tail_start, a.end, 1, err) || !tail.drain(err)) return 19;
    }
    if (!acc.finish(err)) { std::cerr << err << "\n"; return 20; }
    if (acc.bytes != a.end - a.begin) return 21;
    std::cout << "OK bytes=" << acc.bytes << " edges=" << acc.edges.size() << " reused=" << acc.reused << "\n";
    return 0;
}
'''
    jexe = _build_cpp(tmp_path, "test_read_once", join_code, openmp=False)
    jr = subprocess.run([str(jexe), str(idx_p)], capture_output=True, text=True, check=True)
    assert "OK bytes=" in jr.stdout


def test_index_mode_stripe_rejected_and_enospc_clean_exit(tmp_path: Path):
    """--index-mode stripe is removed in v0.4.0 (exit 2); RLIMIT_FSIZE simulates ENOSPC cleanly."""
    bin_p = str(littoral.get_binary())
    r = subprocess.run([bin_p, "profile", "--index", str(tmp_path / "x.lit"), "--r1", str(tmp_path / "r.fq"),
                        "--out-dir", str(tmp_path / "o"), "--index-mode", "stripe"], capture_output=True, text=True)
    assert r.returncode == 2, (r.returncode, r.stderr)
    # Build tiny index and trigger real spool write failure via non-existent TMPDIR and RLIMIT_FSIZE
    g = make_random_genome(60_000, seed=77)
    gfa = tmp_path / "g.fa"; gfa.write_text(f">g\n{g}\n")
    mf = tmp_path / "m.tsv"; mf.write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\ng\t{gfa}\t101\t101\t10\t1\tbacteria\t{len(g)}\tG\n")
    tf = tmp_path / "t.tsv"; tf.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tGen\n101\t10\tspecies\tG\n")
    idx = tmp_path / "ix.lit"
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(idx), "--threads", "2"], check=True, capture_output=True)
    fq = tmp_path / "r.fq"
    fq.write_text("".join(f"@r{i}\n{g[(i*211)%59000:(i*211)%59000+150]}\n+\n{'I'*150}\n" for i in range(400)))
    # 1. Read-only / non-existent TMPDIR when spool creation attempted: must exit cleanly (not crash) or succeed in-RAM if no spill
    ro_tmp = tmp_path / "ro_tmp"; ro_tmp.mkdir(); ro_tmp.chmod(0o555)
    od = tmp_path / "o_ro"
    r_ro = subprocess.run([bin_p, "profile", "--index", str(idx), "--r1", str(fq), "--out-dir", str(od), "--threads", "2", "--index-mode", "stream"],
                          env=dict(os.environ, TMPDIR=str(ro_tmp)), capture_output=True, text=True)
    ro_tmp.chmod(0o755)
    assert r_ro.returncode >= 0, f"Crashed with signal {-r_ro.returncode}: {r_ro.stderr}"
    assert list(ro_tmp.iterdir()) == [], f"Leftover temp files in ro_tmp: {list(ro_tmp.iterdir())}"
    # 2. Forced-spill EFBIG under RLIMIT_FSIZE=16 KiB with SIGXFSZ ignored must exit 2 with 0 leftover TSVs/spools
    if hasattr(resource, "RLIMIT_FSIZE") and hasattr(signal, "SIGXFSZ"):
        ef_harness = r'''
#include "profiler.hpp"
#include <cstdlib>
int main(int argc, char** argv) {
    if (argc < 5) return 99;
    litd::ProfileConfig cfg;
    cfg.index_path = argv[1];
    cfg.r1_path = argv[2];
    cfg.out_dir = argv[3];
    cfg.threads = 2;
    cfg.index_mode = litd::IndexMode::STREAM;
    cfg.stripe_ram_budget = static_cast<size_t>(std::strtoull(argv[4], nullptr, 10));
    return litd::profile_reads(cfg);
}
'''
        ef_exe = _build_cpp(tmp_path, "c2_efbig_harness", ef_harness)
        sp_ef = tmp_path / "sp_efbig"
        sp_ef.mkdir()
        od_ef = tmp_path / "od_efbig"
        od_ef.mkdir()
        # Generate 12,000 unique reads (~200k syncmers ~ 1.6 MiB > 1 MiB stripe_ram_budget) so key-only stream
        # spills well past RLIMIT_FSIZE=16 KiB and exits 2 cleanly on EFBIG with 0 leftover TSVs/spools.
        rng_fq = make_random_genome(1_850_000, seed=7701)
        fq_big = tmp_path / "r_big.fq"
        fq_big.write_text("".join(f"@rb{i}\n{rng_fq[i*150:i*150+150]}\n+\n{'I'*150}\n" for i in range(12000)))

        def _lim_fsize():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (16384, 16384))

        r_ef = subprocess.run(
            [str(ef_exe), str(idx), str(fq_big), str(od_ef), str(1 << 20)],
            env=dict(os.environ, TMPDIR=str(sp_ef)),
            preexec_fn=_lim_fsize,
            capture_output=True,
            text=True,
        )
        assert r_ef.returncode == 2, (r_ef.returncode, r_ef.stderr)
        assert list(od_ef.glob("*.tsv")) == [], f"Leftover TSVs after EFBIG: {list(od_ef.glob('*.tsv'))}"
        assert list(sp_ef.iterdir()) == [], f"Leftover temp files after EFBIG: {list(sp_ef.iterdir())}"
