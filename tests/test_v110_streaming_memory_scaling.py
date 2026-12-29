"""Streaming memory scaling (O(hit_genomes) lazy window allocation + 1-MiB streamed position inventory) and corruption-detection tests."""
from __future__ import annotations

import hashlib
import os
import random
import subprocess
import sys
from pathlib import Path

from littoral._backend import get_binary


def _rc(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def _tsv_sha(od: Path) -> dict[str, str]:
    return {
        fn: hashlib.sha256((od / fn).read_bytes()).hexdigest()
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")
    }


def _run_rss_mib(cmd: list[str], env: dict[str, str]) -> float:
    p = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    _, st, ru = os.wait4(p.pid, 0)
    rc = os.waitstatus_to_exitcode(st)
    err = p.stderr.read().decode("utf-8", "replace") if p.stderr else ""
    if p.stdout:
        p.stdout.close()
    if p.stderr:
        p.stderr.close()
    assert rc == 0, f"cmd failed rc={rc}: {err}"
    return ru.ru_maxrss / (1024.0 * 1024.0) if sys.platform == "darwin" else ru.ru_maxrss / 1024.0


def test_lazy_streaming_unhit_genome_memory_invariance_and_corrupt_inventory_check(tmp_path: Path) -> None:
    rng = random.Random(20261250)
    bin_p = str(get_binary())
    env = dict(os.environ, LD_LIBRARY_PATH=os.path.dirname(bin_p))

    n_unhit = 2000
    tax = tmp_path / "taxonomy.tsv"
    lines_tax = ["taxid\tparent_taxid\trank\tname\n", "1\t1\tno rank\troot\n", "2\t1\tsuperkingdom\tBacteria\n", "50\t2\tfamily\tF50\n", "500\t50\tgenus\tG500\n"]
    for i in range(2 + n_unhit):
        lines_tax.append(f"{6000+i}\t500\tspecies\tSp{i}\n")
    tax.write_text("".join(lines_tax))

    # 2 target genomes (240 kb real DNA) + 2,000 unhit scaffolded 4.1-Mb genomes (4,096 bins each = 8,192,000 unhit bins!):
    g0 = "".join(rng.choices("ACGT", k=240000))
    g1 = "".join(rng.choices("ACGT", k=240000))
    (tmp_path / "g0.fa").write_text(f">g0\n{g0}\n")
    (tmp_path / "g1.fa").write_text(f">g1\n{g1}\n")

    man_small = tmp_path / "man_small.tsv"
    man_large = tmp_path / "man_large.tsv"
    hdr = "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
    rows_small = [
        f"G0\t{tmp_path / 'g0.fa'}\t6000\t6000\t500\t50\tbacteria\t240000\tSp0\n",
        f"G1\t{tmp_path / 'g1.fa'}\t6001\t6001\t500\t50\tbacteria\t240000\tSp1\n",
    ]
    man_small.write_text(hdr + "".join(rows_small))

    n_pad = "N" * 4092000
    tmpls = []
    for t in range(16):
        u_dna = "".join(rng.choices("ACGT", k=8000))
        fp = tmp_path / f"tmpl{t}.fa"
        fp.write_text(f">t{t}\n{u_dna}{n_pad}\n")
        tmpls.append(fp)

    rows_large = list(rows_small)
    for i in range(2, 2 + n_unhit):
        fp = tmpls[i % len(tmpls)]
        rows_large.append(f"G{i}\t{fp}\t{6000+i}\t{6000+i}\t500\t50\tbacteria\t4100000\tSp{i}\n")
    man_large.write_text(hdr + "".join(rows_large))

    idx_small = tmp_path / "small.lit"
    idx_large = tmp_path / "large.lit"
    subprocess.run([bin_p, "build", "--manifest", str(man_small), "--taxonomy", str(tax), "--out", str(idx_small), "--threads", "4"], check=True, env=env)
    subprocess.run([bin_p, "build", "--manifest", str(man_large), "--taxonomy", str(tax), "--out", str(idx_large), "--threads", "4"], check=True, env=env)

    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    with open(r1, "w") as f1, open(r2, "w") as f2:
        for i in range(6000):
            st = rng.randrange(0, len(g0) - 320)
            frag = g0[st : st + 320]
            sa, sb = frag[:150], _rc(frag[-150:])
            f1.write(f"@r{i}/1\n{sa}\n+\n{'I'*150}\n")
            f2.write(f"@r{i}/2\n{sb}\n+\n{'I'*150}\n")

    o_s_st = tmp_path / "o_s_stream"
    o_l_st = tmp_path / "o_l_stream"
    o_l_mm = tmp_path / "o_l_mmap"
    o_l_1t = tmp_path / "o_l_1t"
    rss_small = _run_rss_mib([bin_p, "profile", "--index", str(idx_small), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o_s_st), "--threads", "2", "--index-mode", "stream"], env)
    rss_large = _run_rss_mib([bin_p, "profile", "--index", str(idx_large), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o_l_st), "--threads", "2", "--index-mode", "stream"], env)
    subprocess.run([bin_p, "profile", "--index", str(idx_large), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o_l_mm), "--threads", "2", "--index-mode", "mmap"], check=True, env=env)
    subprocess.run([bin_p, "profile", "--index", str(idx_large), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o_l_1t), "--threads", "1", "--index-mode", "stream"], check=True, env=env)

    # Exact 4-TSV SHA-256 parity across 1t/2t and mmap/stream across boundary-straddling 8,192,480-bin PossibleStream!
    assert _tsv_sha(o_l_st) == _tsv_sha(o_l_mm) == _tsv_sha(o_l_1t)

    # Eager Windows + full-vector possible (HEAD~1) allocates 8,192,000 * 20 bytes = +156.25 MiB of dirty heap pages;
    # lazy per-genome Windows + 1-MiB streamed PossibleStream adds < 30 MiB!
    if "ASAN_OPTIONS" not in os.environ:
        delta_mib = rss_large - rss_small
        assert delta_mib < 35.0, f"Unhit genome bins leaked eager RAM in stream mode: small={rss_small:.1f} MiB, large={rss_large:.1f} MiB (delta={delta_mib:+.1f} MiB)"

    # Corrupt a byte inside the position-inventory table (immediately preceding the 16-byte IDX_END_MAGIC trailer):
    corrupt_idx = tmp_path / "corrupt.lit"
    raw = bytearray(idx_small.read_bytes())
    raw[-48] ^= 0xFF
    corrupt_idx.write_bytes(bytes(raw))
    p_bad = subprocess.run([bin_p, "profile", "--index", str(corrupt_idx), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(tmp_path / "o_bad"), "--threads", "1", "--index-mode", "stream"], env=env, capture_output=True)
    assert p_bad.returncode > 0, f"Expected clean non-zero error exit on corrupt index, got {p_bad.returncode}"
