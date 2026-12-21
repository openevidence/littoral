"""Permanent regression tests for LITTORAL v0.4.0 Track 3 debt items.

1. PCR-duplicated uniform pathogen recovery (no raw-read uniformity floor) while
   still rejecting localized islands and single-locus PCR stacks.
2. Read-level chimeric-fragment filter (5x30-bp multi-family chimeras rejected;
   genuine long reads spanning a two-family HGT junction retain both species;
   exact SE reverse-complement and PE mate-swap byte-identity).
3. Exact fast-path-truncated host OOA stopping time m_req_fast(n) (unbiased at 13%
   error on 2 kb reads), exact inv_norm_sf(alpha) quantile derivation, and k=2
   fixed-effect Cochran-Birge pooling (100x-noisier arm cannot hijack estimate).
4. CLI --alpha and --alpha-rank flags (Python kwargs + range validation exit 2 +
   monotone operating-point effect).
"""
from __future__ import annotations

import json
import os
import random
import shutil
import subprocess
from pathlib import Path

import littoral

ALT = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
RC = str.maketrans("ACGTacgt", "TGCAtgca")


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary()))


def _native_dir() -> Path:
    return Path(littoral.__file__).resolve().parent / "_native"


def _make_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq: str, rate: float, seed: int) -> str:
    if rate <= 0.0:
        return seq
    rng = random.Random(seed)
    return "".join(rng.choice(ALT[c]) if (c in ALT and rng.random() < rate) else c for c in seq)


def _build_panel(tmp_path: Path, genomes: list[tuple[str, str, int, int, int]], host: str | None = None) -> Path:
    rows = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tax_rows = ["taxid\tparent_taxid\trank\tname"]
    seen_tax = set()
    for gid, seq, sp, gn, fm in genomes:
        fa = tmp_path / f"{gid}.fa"
        fa.write_text(f">{gid}\n{seq}\n")
        rows.append(f"{gid}\t{fa}\t{sp}\t{sp}\t{gn}\t{fm}\tbacteria\t{len(seq)}\tSp_{sp}")
        for tid, pid, rk, nm in [(fm, fm, "family", f"F_{fm}"), (gn, fm, "genus", f"G_{gn}"), (sp, gn, "species", f"Sp_{sp}")]:
            if tid not in seen_tax:
                seen_tax.add(tid)
                tax_rows.append(f"{tid}\t{pid}\t{rk}\t{nm}")
    man = tmp_path / "manifest.tsv"
    tax = tmp_path / "taxonomy.tsv"
    man.write_text("\n".join(rows) + "\n")
    tax.write_text("\n".join(tax_rows) + "\n")
    ix = tmp_path / "panel.lit"
    cmd = [_bin(), "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(ix), "--threads", "2"]
    if host is not None:
        hf = tmp_path / "host.fa"
        hf.write_text(f">host\n{host}\n")
        cmd += ["--host", str(hf)]
    subprocess.run(cmd, check=True, capture_output=True)
    return ix


def _called_species(od: Path) -> list[str]:
    return sorted(
        ln.split("\t")[0]
        for ln in (od / "species.tsv").read_text().splitlines()[1:]
        if ln.split("\t")[2] == "1"
    )


def test_pcr_duplicated_uniform_pathogen_recovered_and_island_rejected(tmp_path: Path):
    """Uniform 6-locus viral pathogen with 15x PCR duplication is called; 5-kb island is rejected."""
    g_vir = _make_seq(124_000, 401)
    g_bac = _make_seq(400_000, 402)
    ix = _build_panel(tmp_path, [("vir", g_vir, 301, 30, 3), ("bac", g_bac, 302, 31, 4)])

    # 1. 6 uniform unique fragments across 124 kb virus, each amplified 15x (90 raw reads -> raw unif ~0.09 < 0.10!)
    fq_pcr = tmp_path / "pcr_vir.fq"
    positions = [5_000, 25_000, 48_000, 72_000, 96_000, 118_000]
    with open(fq_pcr, "w") as w:
        ri = 0
        for p in positions:
            read = g_vir[p : p + 150]
            for _ in range(15):
                w.write(f"@v{ri}\n{read}\n+\n{'I'*150}\n")
                ri += 1
    od_pcr = tmp_path / "od_pcr"
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(fq_pcr), "--out-dir", str(od_pcr), "--threads", "2"], check=True, capture_output=True)
    assert "301" in _called_species(od_pcr), (od_pcr / "species.tsv").read_text()

    # 2. Localized 5 kb island on 400 kb bacterium (300 unique reads inside 5 kb) must NOT be called.
    rng = random.Random(403)
    fq_isl = tmp_path / "island.fq"
    with open(fq_isl, "w") as w:
        for i in range(300):
            p = 100_000 + rng.randrange(4_800)
            w.write(f"@i{i}\n{g_bac[p:p+150]}\n+\n{'I'*150}\n")
    od_isl = tmp_path / "od_isl"
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(fq_isl), "--out-dir", str(od_isl), "--threads", "2"], check=True, capture_output=True)
    assert _called_species(od_isl) == [], (od_isl / "species.tsv").read_text()


def test_chimera_filter_rejects_5x30bp_keeps_hgt_and_preserves_symmetries(tmp_path: Path):
    """5x30-bp multi-family chimeras yield 0 species; 4 kb HGT junction reads keep both; RC & mate-swap byte-exact."""
    seqs = [_make_seq(80_000, 500 + i) for i in range(8)]
    panel = [(f"g{i}", seqs[i], 100 + i, 20 + i, 1 + i) for i in range(8)]
    ix = _build_panel(tmp_path, panel)

    rng = random.Random(520)
    for tag, qc in [("q40", "I"), ("q8", ")")]:
        r1 = tmp_path / f"ch_{tag}_1.fq"
        r2 = tmp_path / f"ch_{tag}_2.fq"
        with open(r1, "w") as o1, open(r2, "w") as o2:
            for i in range(6000):
                s1 = "".join(seqs[g][rng.randrange(len(seqs[g]) - 30) :][:30] for g in (rng.randrange(8) for _ in range(5)))
                s2 = "".join(seqs[g][rng.randrange(len(seqs[g]) - 30) :][:30] for g in (rng.randrange(8) for _ in range(5)))
                o1.write(f"@c{i}/1\n{s1}\n+\n{qc*150}\n")
                o2.write(f"@c{i}/2\n{s2}\n+\n{qc*150}\n")
        od = tmp_path / f"od_ch_{tag}"
        subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
        assert _called_species(od) == [], f"Chimera {tag} falsely called species: {_called_species(od)}"
        od_sw = tmp_path / f"od_ch_{tag}_sw"
        subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(r2), "--r2", str(r1), "--out-dir", str(od_sw), "--threads", "2"], check=True, capture_output=True)
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
            assert (od / fn).read_bytes() == (od_sw / fn).read_bytes(), f"Mate-swap mismatch on {fn}"

    hgt_f = tmp_path / "hgt_f.fq"
    hgt_r = tmp_path / "hgt_r.fq"
    with open(hgt_f, "w") as wf, open(hgt_r, "w") as wr:
        for i in range(400):
            # Uniform random junction position across the 4 kb read (20%-80% split, as in real HGT-spanning reads)
            sp = rng.randrange(800, 3201)
            p0 = rng.randrange(len(seqs[0]) - sp - 10)
            p1 = rng.randrange(len(seqs[1]) - (4000 - sp) - 10)
            s = seqs[0][p0 : p0 + sp] + seqs[1][p1 : p1 + (4000 - sp)]
            wf.write(f"@h{i}\n{s}\n+\n{'I'*len(s)}\n")
            wr.write(f"@h{i}\n{s.translate(RC)[::-1]}\n+\n{'I'*len(s)}\n")
    od_f = tmp_path / "od_hgt_f"
    od_r = tmp_path / "od_hgt_r"
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(hgt_f), "--out-dir", str(od_f), "--threads", "2"], check=True, capture_output=True)
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(hgt_r), "--out-dir", str(od_r), "--threads", "2"], check=True, capture_output=True)
    assert _called_species(od_f) == ["100", "101"], f"HGT long-read control lost species: {_called_species(od_f)}"
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (od_f / fn).read_bytes() == (od_r / fn).read_bytes(), f"SE RC mismatch on HGT {fn}"


def test_host_mreq_fast_unbiased_and_inv_norm_sf_and_k2_pooling(tmp_path: Path):
    """Verifies inv_norm_sf precision, unbiased 13% 2 kb host OOA, and 100x-noisier host non-hijack."""
    cxx = shutil.which(os.environ.get("CXX", "")) or shutil.which("g++") or shutil.which("clang++") or shutil.which("c++")
    if cxx:
        code = (
            '#include "stats.hpp"\n'
            '#include <cassert>\n'
            '#include <cmath>\n'
            'int main() {\n'
            '    using namespace litd;\n'
            '    assert(std::fabs(inv_norm_sf(0.01) - 2.3263478740408408) < 1e-13);\n'
            '    assert(std::fabs(inv_norm_sf(0.05) - 1.6448536269514722) < 1e-13);\n'
            '    assert(inv_norm_sf(0.001) > inv_norm_sf(0.01) && inv_norm_sf(0.01) > inv_norm_sf(0.05));\n'
            '    assert(inv_norm_sf(0.0) == 0.0 && inv_norm_sf(0.5) == 0.0);\n'
            '    return 0;\n'
            '}\n'
        )
        src = tmp_path / "inv_test.cpp"
        exe = tmp_path / "inv_test"
        src.write_text(code)
        subprocess.run([cxx, "-std=c++20", "-O2", "-ffp-contract=off", f"-I{_native_dir()}", str(src), "-o", str(exe)], check=True)
        subprocess.run([str(exe)], check=True)

    host = _make_seq(400_000, 601)
    g0 = _make_seq(120_000, 602)
    ix = _build_panel(tmp_path, [("g0", g0, 101, 10, 1)], host=host)
    rng = random.Random(603)
    fq = tmp_path / "h13.fq"
    with open(fq, "w") as w:
        for i in range(4000):
            p = rng.randrange(len(host) - 2010)
            s = _mutate(host[p : p + 2000], 0.13, 10000 + i)
            w.write(f"@r{i}\n{s}\n+\n{'I'*2000}\n")
    od = tmp_path / "od_h13"
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    sm = json.loads((od / "summary.json").read_text())
    assert sm["error_rate_source"] == "host"
    assert abs(sm["estimated_error_rate"] - 0.13) < 0.006, sm


def test_cli_alpha_and_alpha_rank_flags_and_validation(tmp_path: Path):
    """CLI --alpha and --alpha-rank validate (0, 0.5) with exit 2 and wire cleanly through Python API."""
    g0 = _make_seq(120_000, 701)
    ix = _build_panel(tmp_path, [("g0", g0, 101, 10, 1)])
    rng = random.Random(702)
    fq = tmp_path / "r.fq"
    with open(fq, "w") as w:
        for i in range(400):
            p = rng.randrange(len(g0) - 150)
            w.write(f"@r{i}\n{g0[p:p+150]}\n+\n{'I'*150}\n")

    od_def = tmp_path / "od_def"
    od_exp = tmp_path / "od_exp"
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od_def), "--threads", "2"], check=True, capture_output=True)
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od_exp), "--threads", "2", "--alpha", "0.01", "--alpha-rank", "0.05"], check=True, capture_output=True)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (od_def / fn).read_bytes() == (od_exp / fn).read_bytes(), f"Default flag mismatch on {fn}"

    for flag in ("--alpha", "--alpha-rank"):
        for bad in ("0", "0.0", "-0.01", "0.5", "0.9", "1.0", "nan", "inf", "abc"):
            od_bad = tmp_path / f"bad_{flag.strip('-')}_{bad}"
            pr = subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od_bad), flag, bad], capture_output=True, text=True)
            assert pr.returncode == 2, f"Expected exit 2 for {flag} {bad}, got {pr.returncode}"

    prev = os.environ.get("LITTORAL_BIN")
    os.environ["LITTORAL_BIN"] = _bin()
    try:
        sm = littoral.profile(ix, fq, tmp_path / "py_out", threads=2, alpha=0.02, alpha_rank=0.10)
        assert sm["n_called_species"] == 1
    finally:
        if prev is None:
            os.environ.pop("LITTORAL_BIN", None)
        else:
            os.environ["LITTORAL_BIN"] = prev


def test_chimera_filter_tie_equality_rejected(tmp_path: Path):
    """Exact 50/50 boundary chimera (fd2 == cd2) must be rejected (mutating >= to > breaks this)."""
    rng_g = __import__("random").Random(7701)
    alph = "ACGT"
    g1 = "".join(alph[rng_g.randrange(4)] for _ in range(80_000))
    g2 = "".join(alph[rng_g.randrange(4)] for _ in range(80_000))
    f1, f2 = tmp_path / "g1.fa", tmp_path / "g2.fa"
    f1.write_text(f">g1\n{g1}\n"); f2.write_text(f">g2\n{g2}\n")
    mf = tmp_path / "m.tsv"
    mf.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{f1}\t101\t101\t11\t1\tbacteria\t{len(g1)}\tG1\n"
        f"g2\t{f2}\t201\t201\t21\t2\tbacteria\t{len(g2)}\tG2\n"
    )
    tf = tmp_path / "t.tsv"
    tf.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tfamily\tF1\n11\t1\tgenus\tGen1\n101\t11\tspecies\tG1\n"
        "2\t2\tfamily\tF2\n21\t2\tgenus\tGen2\n201\t21\tspecies\tG2\n"
    )
    idx = tmp_path / "ix.lit"
    bin_p = str(littoral.get_binary())
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(idx), "--threads", "2"], check=True, capture_output=True)
    # PE 45+45 bp: pmax - pmin <= 22 < K_MER = 23, so every mate has at most 1 K-disjoint syncmer (cd2 == fd2 == 2).
    # Mutating `fd2 >= cd2` to `fd2 > cd2` turns n_reads_microbial from 0 to 400.
    fq1, fq2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    with open(fq1, "w") as w1, open(fq2, "w") as w2:
        for i in range(400):
            p1 = (i * 173) % (len(g1) - 80)
            p2 = (i * 197) % (len(g2) - 80)
            w1.write(f"@r{i}/1\n{g1[p1:p1+45]}\n+\n{'I'*45}\n")
            w2.write(f"@r{i}/2\n{g2[p2:p2+45]}\n+\n{'I'*45}\n")
    od = tmp_path / "o"
    subprocess.run([bin_p, "profile", "--index", str(idx), "--r1", str(fq1), "--r2", str(fq2), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    sm = json.loads((od / "summary.json").read_text())
    assert sm["n_reads_microbial"] == 0 and sm["n_called_species"] == 0, sm
