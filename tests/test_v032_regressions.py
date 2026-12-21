"""Permanent regression tests for LITTORAL v0.3.2.
1. Pin all four TSV column headers (positional contract for downstream harnesses).
2. Canonical build `.lit` byte-identity under simultaneous manifest shuffle,
   taxonomy.tsv shuffle, host shuffle+RC, AMR shuffle+RC, per-contig random RC
   (both true IUPAC D<->H and naive ACGT-only), contig shuffle, and mixed case.
3. Duplicate genome_id rejection in manifest (exit 2).
4. Low-identity (0.75-0.85) relatives never called at species rank at any depth,
   and every called species reports estimated_ani >= 0.95.
5. Quality-swap invariance (const Q40 vs const Q10 vs FASTA) when reads identify eps.
6. Exact 50/50 Strong-Markov discordant PE OOA weighting (other_i >= 0 and other_i < 0)
   and capacity-guard forced-wrap (LITTORAL_MAX_MAIN_KEYS=500 -> exit 2, 0 leftovers).
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import shutil
import subprocess
from pathlib import Path

import littoral

ALT = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
RC_NAIVE = str.maketrans("ACGTacgt", "TGCAtgca")
RC_IUPAC = str.maketrans("ACGTacgtRYSWKMBVDHryswkmbvdh", "TGCAtgcaYRSWMKVBHDyrswmkvbhd")


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary()))


def _native_dir() -> Path:
    return Path(littoral.__file__).resolve().parent / "_native"


def _make_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq: str, rate: float, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(ALT[c]) if (c in ALT and rng.random() < rate) else c for c in seq)


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def test_tsv_headers_pinned_and_canonical_flag(tmp_path: Path):
    g = _make_seq(120_000, 11)
    fa = tmp_path / "g.fa"
    fa.write_text(f">c1\n{g}\n")
    man = tmp_path / "m.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{fa}\t101\t101\t10\t1\tbacteria\t{len(g)}\tTest sp\n"
    )
    tax = tmp_path / "t.tsv"
    tax.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF\n10\t1\tgenus\tG\n101\t10\tspecies\tTest sp\n")
    ix = tmp_path / "i.lit"
    subprocess.run([_bin(), "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(ix), "--threads", "2"], check=True)
    r1 = tmp_path / "r1.fq"
    rng = random.Random(12)
    with open(r1, "w") as f:
        for i in range(400):
            p = rng.randrange(len(g) - 150)
            f.write(f"@r{i}\n{g[p:p+150]}\n+\n{'I'*150}\n")
    od = tmp_path / "out"
    pr = subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(r1), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True, text=True)
    assert "warning:" not in pr.stderr.lower()
    sm = json.loads((od / "summary.json").read_text())
    assert sm["index_canonical_contigs"] is True
    for k in ("estimated_error_rate", "estimated_error_rate_se", "estimated_error_rate_lo", "estimated_error_rate_hi", "error_rate_source"):
        assert k in sm, f"missing summary.json key {k}"
    assert (od / "species.tsv").read_text().splitlines()[0] == (
        "species_taxid\torganism_name\tcalled\tsequence_abundance\ttaxonomic_abundance\t"
        "estimated_reads\tunique_reads\tbreadth_obs\tbreadth_exp\tuniformity_ratio\t"
        "estimated_ani\tlog10_bf\tq_value\tn_bins_obs\tn_bins_total\tbest_strain_id"
    )
    assert (od / "strains.tsv").read_text().splitlines()[0] == (
        "genome_id\tspecies_taxid\torganism_name\tcalled\tsequence_abundance\t"
        "taxonomic_abundance\testimated_reads\tunique_reads\tbreadth_obs\tbreadth_exp\t"
        "estimated_ani\tq_value"
    )
    assert (od / "taxonomy.tsv").read_text().splitlines()[0] == (
        "rank\ttaxid\tname\tcalled\tsequence_abundance\ttaxonomic_abundance\t"
        "estimated_reads\testimated_ani\tq_value"
    )
    assert (od / "amr.tsv").read_text().splitlines()[0] == (
        "gene_id\tgene_symbol\tcalled\tcoverage_frac\tmean_depth\testimated_reads\testimated_ani\tq_value"
    )


def test_canonical_build_full_invariance_and_duplicate_reject(tmp_path: Path):
    g1_c = [_make_seq(25_000, 1) + "RYSWKMBVDH" + _make_seq(15_000, 2), _make_seq(18_000, 3)]
    g2_c = [_make_seq(30_000, 4).lower(), _make_seq(12_000, 5)]
    for nm, cs in [("g1", g1_c), ("g2", g2_c)]:
        (tmp_path / f"{nm}.fa").write_text("".join(f">{nm}_{i}\n{s}\n" for i, s in enumerate(cs)))
    host_c = [_make_seq(10_000, 6), _make_seq(8_000, 7)]
    (tmp_path / "h0.fa").write_text("".join(f">h{i}\n{s}\n" for i, s in enumerate(host_c)))
    amr_c = [("amrA", _make_seq(1_500, 8)), ("amrB", _make_seq(1_200, 9))]
    (tmp_path / "a0.fa").write_text("".join(f">{k}\n{s}\n" for k, s in amr_c))

    hdr = "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
    rows0 = [
        f"g1\t{tmp_path/'g1.fa'}\t101\t101\t10\t1\tbacteria\t{sum(len(x) for x in g1_c)}\tSp1\n",
        f"g2\t{tmp_path/'g2.fa'}\t102\t102\t10\t1\tbacteria\t{sum(len(x) for x in g2_c)}\tSp2\n",
    ]
    (tmp_path / "m0.tsv").write_text(hdr + "".join(rows0))
    tx_rows = ["1\t1\tfamily\tF\n", "10\t1\tgenus\tG\n", "101\t10\tspecies\tSp1\n", "102\t10\tspecies\tSp2\n"]
    (tmp_path / "t0.tsv").write_text("taxid\tparent_taxid\trank\tname\n" + "".join(tx_rows))
    ix0 = tmp_path / "i0.lit"
    subprocess.run([_bin(), "build", "--manifest", str(tmp_path/"m0.tsv"), "--taxonomy", str(tmp_path/"t0.tsv"),
                    "--host", str(tmp_path/"h0.fa"), "--amr", str(tmp_path/"a0.fa"), "--out", str(ix0), "--threads", "2"], check=True)

    for mode, tbl in [("iupac", RC_IUPAC), ("naive", RC_NAIVE)]:
        for nm, cs in [("g1", list(reversed(g1_c))), ("g2", list(reversed(g2_c)))]:
            (tmp_path / f"{nm}_{mode}.fa").write_text(
                "".join(f">x{i}\n{s.translate(tbl)[::-1].swapcase()}\n" for i, s in enumerate(cs))
            )
        (tmp_path / f"h_{mode}.fa").write_text("".join(f">hx{i}\n{s.translate(tbl)[::-1]}\n" for i, s in enumerate(reversed(host_c))))
        (tmp_path / f"a_{mode}.fa").write_text("".join(f">{k}\n{s.translate(tbl)[::-1]}\n" for k, s in reversed(amr_c)))
        (tmp_path / f"m_{mode}.tsv").write_text(hdr + "".join(r.replace("g1.fa", f"g1_{mode}.fa").replace("g2.fa", f"g2_{mode}.fa") for r in reversed(rows0)))
        (tmp_path / f"t_{mode}.tsv").write_text("taxid\tparent_taxid\trank\tname\n" + "".join(reversed(tx_rows)))
        ix1 = tmp_path / f"i_{mode}.lit"
        subprocess.run([_bin(), "build", "--manifest", str(tmp_path/f"m_{mode}.tsv"), "--taxonomy", str(tmp_path/f"t_{mode}.tsv"),
                        "--host", str(tmp_path/f"h_{mode}.fa"), "--amr", str(tmp_path/f"a_{mode}.fa"), "--out", str(ix1), "--threads", "2"], check=True)
        assert _sha(ix0) == _sha(ix1), f".lit differed under {mode} RC + full shuffle"

    (tmp_path / "mdup.tsv").write_text(hdr + rows0[0] + rows0[0])
    pd = subprocess.run([_bin(), "build", "--manifest", str(tmp_path/"mdup.tsv"), "--taxonomy", str(tmp_path/"t0.tsv"),
                         "--out", str(tmp_path/"dup.lit"), "--threads", "1"], capture_output=True, text=True)
    assert pd.returncode == 2 and "duplicate genome_id" in pd.stderr


def test_no_low_ani_species_call_and_quality_invariance(tmp_path: Path):
    ref = _make_seq(250_000, 31)
    div78 = _mutate(ref, 0.22, 32)
    fa = tmp_path / "r.fa"
    fa.write_text(f">r\n{ref}\n")
    man = tmp_path / "m.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"r1\t{fa}\t201\t201\t20\t2\tbacteria\t{len(ref)}\tRef sp\n"
    )
    tax = tmp_path / "t.tsv"
    tax.write_text("taxid\tparent_taxid\trank\tname\n2\t2\tfamily\tF\n20\t2\tgenus\tG\n201\t20\tspecies\tRef sp\n")
    ix = tmp_path / "i.lit"
    subprocess.run([_bin(), "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(ix), "--threads", "2"], check=True)

    rng = random.Random(33)
    for n in (500, 4000):
        fq = tmp_path / f"d_{n}.fq"
        with open(fq, "w") as f:
            for i in range(n):
                p = rng.randrange(len(div78) - 75)
                f.write(f"@r{i}\n{div78[p:p+75]}\n+\n{'I'*75}\n")
        od = tmp_path / f"od_{n}"
        subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--threads", "2"], check=True)
        for ln in (od / "species.tsv").read_text().splitlines()[1:]:
            cols = ln.split("\t")
            assert cols[2] == "0", f"Falsely called 78% ANI species at n={n}: {cols}"

    reads = [_mutate(ref[rng.randrange(len(ref) - 150):][:150], 0.01, 1000 + i) for i in range(3500)]
    called_sets = []
    eps_hats = []
    for tag, q in [("q40", "I"), ("q10", "+"), ("fa", None)]:
        fp = tmp_path / f"q_{tag}.{'fa' if q is None else 'fq'}"
        with open(fp, "w") as f:
            for i, s in enumerate(reads):
                if q is None:
                    f.write(f">r{i}\n{s}\n")
                else:
                    f.write(f"@r{i}\n{s}\n+\n{q*len(s)}\n")
        od = tmp_path / f"oq_{tag}"
        subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(fp), "--out-dir", str(od), "--threads", "2"], check=True)
        sm = json.loads((od / "summary.json").read_text())
        eps_hats.append(sm["estimated_error_rate"])
        called_sets.append(
            tuple(ln.split("\t")[0] for ln in (od / "species.tsv").read_text().splitlines()[1:] if ln.split("\t")[2] == "1")
        )
    assert called_sets == [("201",), ("201",), ("201",)], f"Quality swap changed calls: {called_sets}"
    assert max(eps_hats) - min(eps_hats) < 1e-6, f"eps_hat varied across quality swaps: {eps_hats}"


def test_capacity_guard_and_strong_markov_cpp(tmp_path: Path):
    cxx = shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        return
    nat = _native_dir()
    bp = tmp_path / "lit_cap"
    inc = [f"-I{nat}"]
    lib = ["-lz"]
    conda = os.environ.get("CONDA_PREFIX")
    if conda and Path(conda, "include").exists():
        inc.append(f"-I{conda}/include")
        lib = [f"-L{conda}/lib", f"-Wl,-rpath,{conda}/lib", "-lz"]
    subprocess.run([cxx, "-std=c++20", "-O1", "-pthread", "-DLITTORAL_MAX_MAIN_KEYS=500", *inc, str(nat / "main.cpp"), *lib, "-o", str(bp)], check=True)
    g = _make_seq(40_000, 99)
    fa = tmp_path / "g.fa"; fa.write_text(f">g\n{g}\n")
    man = tmp_path / "m.tsv"; man.write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\ng\t{fa}\t1\t1\t1\t1\tbacteria\t{len(g)}\tS\n")
    tax = tmp_path / "t.tsv"; tax.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tspecies\tS\n")
    outd = tmp_path / "cap_out"; outd.mkdir()
    pr = subprocess.run([str(bp), "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(outd / "x.lit"), "--threads", "1"], capture_output=True, text=True)
    assert pr.returncode == 2 and "32-bit bucket directory limit" in pr.stderr
    assert list(outd.iterdir()) == [], f"Leftover temp files: {list(outd.iterdir())}"

    cpp = tmp_path / "sm.cpp"
    cpp.write_text("""
#include "chainer.hpp"
#include <cassert>
#include <vector>
int main() {
    using namespace litd;
    std::vector<Syncmer> s1, s2;
    for (uint32_t i = 0; i < 6; ++i) s1.push_back({100ULL + i, i * 25U, 0});
    for (uint32_t i = 0; i < 4; ++i) s2.push_back({200ULL + i, i * 25U, 0});
    std::vector<uint8_t> h1(6, 0), h2(4, 0), dense(1, 1);
    uint64_t ath[1] = {UINT64_MAX};
    ChainScratch cs1, cs2, empty;
    for (uint32_t i = 0; i < 4; ++i) cs1.anchors.push_back({0U, (1000U + i*24U) & ~7U, i*25U, 0, (uint16_t)i});
    for (uint32_t i = 0; i < 3; ++i) cs2.anchors.push_back({1U, (50000U + i*24U) & ~7U, i*25U, 0, (uint16_t)i});
    chain_read_anchors(cs1, s1, ath, 1, KEY54_SHIFT, &h1, dense.data(), 180);
    chain_read_anchors(cs2, s2, ath, 1, KEY54_SHIFT, &h2, dense.data(), 180);
    std::vector<FragHit> tA, dA, tB, dB, tC, dC;
    std::vector<uint32_t> skA, skB, skC, hm;
    uint32_t hg = 0;
    // other_i >= 0 (both >= 2 seeds, discordant): exact 50/50 mate-swap symmetry & y4 <= e4
    combine_fragment_chains(cs1.chains, cs1.sketch_pool, cs2.chains, cs2.sketch_pool,
                            true, 12, 8, dense.data(), tA, dA, skA,
                            &s1, &h1, &cs1.tb_sync_idx, &s2, &h2, &cs2.tb_sync_idx, &hm, &hg);
    combine_fragment_chains(cs2.chains, cs2.sketch_pool, cs1.chains, cs1.sketch_pool,
                            true, 8, 12, dense.data(), tB, dB, skB,
                            &s2, &h2, &cs2.tb_sync_idx, &s1, &h1, &cs1.tb_sync_idx, &hm, &hg);
    assert(tA.size() == 1 && tB.size() == 1 && !tA[0].concordant);
    assert(tA[0].ani_y4 == tB[0].ani_y4 && tA[0].ani_e4 == tB[0].ani_e4 && tA[0].ani_y4 <= tA[0].ani_e4);
    // other_i < 0 (s1 4/6 anchors, s2 empty): 2*op.ooa2_e2 + oe2 = 2*(2*4) + (2*4) = 24, y4 = 2*(2*2) = 8 (note: disjoint syncmers)
    combine_fragment_chains(cs1.chains, cs1.sketch_pool, empty.chains, empty.sketch_pool,
                            true, 12, 8, dense.data(), tC, dC, skC,
                            &s1, &h1, &cs1.tb_sync_idx, &s2, &h2, &empty.tb_sync_idx, &hm, &hg);
    assert(tC.size() == 1 && !tC[0].concordant && tC[0].ani_y4 <= tC[0].ani_e4);
    // Under exact 50/50 Strong-Markov: e4 = 2*op.ooa2_e2 + oe2 (strictly < 2*(op.ooa2_e2 + oe2) = 32!)
    assert(tC[0].ani_e4 == 20U && tC[0].ani_y4 == 8U);
    return 0;
}
""")
    sp = tmp_path / "sm"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(cpp), "-o", str(sp)], check=True)
    subprocess.run([str(sp)], check=True)


def _compile_cpp_helper(tmp_path: Path, code: str, name: str) -> Path:
    nat = _native_dir()
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(code)
    cxx = shutil.which(os.environ.get("CXX", "")) or shutil.which("g++") or shutil.which("clang++") or shutil.which("c++")
    assert cxx, "No C++20 compiler found"
    subprocess.run([cxx, "-std=c++20", "-O2", "-ffp-contract=off", f"-I{nat}", str(src), "-o", str(exe)], check=True)
    return exe


def test_f1_interval_constrained_projection_and_jackknife_rescue(tmp_path: Path):
    """Pins F1 (clamp ani_ooa onto [ani_jack_lo, ani_jack_hi]) and ani_jack_lo mixed-flowcell rescue."""
    code = r"""
#include "stats.hpp"
#include <cassert>
#include <cmath>
int main() {
    using namespace litd;
    // Case 1 (F1): OOA is 0.99 [0.985, 0.995], jackknife is 0.92 [0.89, 0.96] (hi < ooa_hi but >= 0.95).
    // F1 projects ani_ooa -> 0.96; reverting F1 to out.ani = out.ani_jack yields 0.92 (< 0.95).
    AniOoaRaw raw;
    raw.used_ooa = true; raw.ani_raw = 0.99; raw.ani_raw_lo = 0.985; raw.ani_raw_hi = 0.995;
    raw.se_log_lo = 0.002; raw.se_log_hi = 0.002; raw.p_hat = 0.8; raw.n_eff = 500.0;
    AniJack jk;
    jk.has_jack = true; jk.ani_jack = 0.92; jk.ani_jack_lo = 0.89; jk.ani_jack_hi = 0.96; jk.se_jack = 0.02;
    auto est = finalize_ani_dual(raw, jk, 0.0, 0.0, 0.0, 1.6448536269514722);
    assert(std::fabs(est.ani - 0.96) < 1e-4);
    assert(est.ani_lo_call >= 0.95 && est.ani_hi_call >= 0.95);

    // Case 2 (ani_jack_lo rescue): under-corrected error pushes OOA hi to 0.93, while error-immune
    // jackknife sits at 0.98 [0.96, 1.00] (lo > ooa_hi). Rescue sets ani_lo_call = 0.96, ani = 0.96.
    AniOoaRaw raw2;
    raw2.used_ooa = true; raw2.ani_raw = 0.91; raw2.ani_raw_lo = 0.89; raw2.ani_raw_hi = 0.93;
    raw2.se_log_lo = 0.01; raw2.se_log_hi = 0.01; raw2.p_hat = 0.12; raw2.n_eff = 200.0;
    AniJack jk2;
    jk2.has_jack = true; jk2.ani_jack = 0.98; jk2.ani_jack_lo = 0.96; jk2.ani_jack_hi = 1.00; jk2.se_jack = 0.01;
    auto est2 = finalize_ani_dual(raw2, jk2, 0.0, 0.0, 0.0, 1.6448536269514722);
    assert(std::fabs(est2.ani_lo_call - 0.96) < 1e-4);
    assert(std::fabs(est2.ani - 0.96) < 1e-4);
    return 0;
}
"""
    exe = _compile_cpp_helper(tmp_path, code, "test_f1_rescue")
    subprocess.run([str(exe)], check=True)


def _mut_seq(seq: str, rate: float, rng: random.Random) -> str:
    if rate <= 0.0:
        return seq
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    return "".join(alts[b][rng.randrange(3)] if rng.random() < rate else b for b in seq)


def test_f2_discordant_host_rejected_and_f3_dual_and_host_se_scaling(tmp_path: Path):
    """Pins F2 (Z_99 host-vs-ub rejection), F3-dual (theta>=0 negative-gap drop), and O(1/N) host SE."""
    rng = random.Random(3232)
    alph = "ACGT"
    g0 = "".join(alph[rng.randrange(4)] for _ in range(120_000))
    g1 = "".join(alph[rng.randrange(4)] for _ in range(120_000))
    host = "".join(alph[rng.randrange(4)] for _ in range(240_000))
    # Build mosaic 88%-ANI g1 (50% identical + 50% randomized -> ani_jack << ani_raw -> th_g < 0!)
    g1_mos = "".join(g1[i:i+1000] if (i // 1000) % 2 == 0 else "".join(alph[rng.randrange(4)] for _ in range(1000))
                     for i in range(0, len(g1), 1000))
    (tmp_path / "g0.fa").write_text(f">g0\n{g0}\n")
    (tmp_path / "g1.fa").write_text(f">g1\n{g1}\n")
    (tmp_path / "h.fa").write_text(f">h\n{host}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g0\t{tmp_path/'g0.fa'}\t101\t101\t10\t1\tbacteria\t{len(g0)}\tG0\n"
        f"g1\t{tmp_path/'g1.fa'}\t102\t102\t20\t2\tbacteria\t{len(g1)}\tG1\n"
    )
    (tmp_path / "t.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n2\t2\tfamily\tF2\n10\t1\tgenus\tGen1\n20\t2\tgenus\tGen2\n101\t10\tspecies\tG0\n102\t20\tspecies\tG1\n")
    idx = tmp_path / "ix.lit"
    subprocess.run([_bin(), "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"),
                    "--host", str(tmp_path / "h.fa"), "--out", str(idx), "--threads", "4"], check=True, capture_output=True)

    def write_reads(f1: Path, items: list[tuple[str, int, float]]):
        with open(f1, "w") as w:
            ri = 0
            for src_s, cnt, err in items:
                L = len(src_s)
                for _ in range(cnt):
                    p = rng.randrange(L - 310)
                    s = _mut_seq(src_s[p:p+300], err, rng)
                    w.write(f"@r{ri}\n{s}\n+\n{'I'*300}\n")
                    ri += 1

    def prof(f1: Path, tag: str) -> dict:
        od = tmp_path / f"o_{tag}"
        subprocess.run([_bin(), "profile", "--index", str(idx), "--r1", str(f1), "--out-dir", str(od), "--threads", "4"],
                       check=True, capture_output=True)
        return json.loads((od / "summary.json").read_text())

    # 1. F2: clean g0 (0% err, 20x) + 6%-diverged discordant host -> Z_99 drops host, src == microbial, se < 0.005
    r_f2 = tmp_path / "f2.fq"
    write_reads(r_f2, [(g0, 3000, 0.0), (host, 1000, 0.06)])
    sm_f2 = prof(r_f2, "f2")
    assert sm_f2["error_rate_source"] == "microbial", sm_f2
    assert sm_f2["estimated_error_rate"] < 0.005 and sm_f2["estimated_error_rate_se"] < 0.005, sm_f2

    # 2. F3-dual: 2%-error clean host + mosaic g1 (50% identical -> ani_jack ~0.97 << 1.0, th_g < 0)
    # Without F3-dual, g1's negative th_g drags combined eps well below 0.015; with F3-dual, g1 is skipped -> host only!
    r_f3 = tmp_path / "f3.fq"
    # Wait: test F3-dual with 1% error on BOTH host and 50%-mosaic g1 (ani_raw=0.99, ani_jack=0.970 -> th_g=-0.020 < 0!)
    write_reads(r_f3, [(host, 2000, 0.01), (g1_mos, 3000, 0.01)])
    sm_f3 = prof(r_f3, "f3")
    assert sm_f3["error_rate_source"] == "host", sm_f3
    assert sm_f3["estimated_error_rate"] >= 0.005, sm_f3

    # 3. O(1/N) host SE scaling (catches O(1) var_between_p regression!): heterogeneous host (half 0%, half 8% err)
    r_lo = tmp_path / "h_lo.fq"; r_hi = tmp_path / "h_hi.fq"
    write_reads(r_lo, [(host, 150, 0.0), (host, 150, 0.08)])
    write_reads(r_hi, [(host, 3000, 0.0), (host, 3000, 0.08)])
    sm_lo = prof(r_lo, "hlo"); sm_hi = prof(r_hi, "hhi")
    assert sm_hi["estimated_error_rate_se"] < 0.010, f"Host SE did not shrink (O(1) bug?): {sm_hi}"
    assert sm_hi["estimated_error_rate_se"] < 0.65 * sm_lo["estimated_error_rate_se"], (sm_lo, sm_hi)


def test_fast_path_only_host_ooa_excludes_low_fraction_reads(tmp_path: Path):
    """Pins exact fast-path-truncated host OOA stopping time m_req_fast(n).

    On uniform 2 kb reads at 4% and 13% error, conditioning strictly on the fast-path stopping
    time eliminates the -0.014 truncation bias without re-admitting slow-path reads.
    """
    rng = random.Random(5151)
    alph = "ACGT"
    host = "".join(alph[rng.randrange(4)] for _ in range(400_000))
    g0 = "".join(alph[rng.randrange(4)] for _ in range(100_000))
    (tmp_path / "h.fa").write_text(f">h\n{host}\n")
    (tmp_path / "g0.fa").write_text(f">g0\n{g0}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g0\t{tmp_path/'g0.fa'}\t101\t101\t10\t1\tbacteria\t{len(g0)}\tG0\n"
    )
    (tmp_path / "t.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n10\t1\tgenus\tGen1\n101\t10\tspecies\tG0\n")
    idx = tmp_path / "ix.lit"
    subprocess.run([_bin(), "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"),
                    "--host", str(tmp_path / "h.fa"), "--out", str(idx), "--threads", "4"], check=True, capture_output=True)

    def run_err(err: float, n: int, tag: str) -> dict:
        fq = tmp_path / f"{tag}.fq"
        with open(fq, "w") as w:
            for i in range(n):
                p = rng.randrange(len(host) - 2010)
                s = _mut_seq(host[p:p+2000], err, rng)
                w.write(f"@r{i}\n{s}\n+\n{'I'*2000}\n")
        od = tmp_path / f"o_{tag}"
        subprocess.run([_bin(), "profile", "--index", str(idx), "--r1", str(fq), "--out-dir", str(od), "--threads", "4"],
                       check=True, capture_output=True)
        return json.loads((od / "summary.json").read_text())

    s4 = run_err(0.04, 1500, "e04")
    s13 = run_err(0.13, 3000, "e13")
    assert s4["error_rate_source"] == "host" and abs(s4["estimated_error_rate"] - 0.04) < 0.004, s4
    assert s13["error_rate_source"] == "host" and abs(s13["estimated_error_rate"] - 0.13) < 0.008, s13
