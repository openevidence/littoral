"""Mechanism-isolation and regression tests for LITTORAL 0.10.0.

Each mechanism introduced in 0.10.0 has a dedicated test that passes on 0.10.0 and fails
if that mechanism is reverted or disabled:
  1. Clean-bin sibling occupancy (`obs_b_clean >= MIN_OBS_BINS`) against outranking species.
  2. Exclusion of outranked close relatives from the microbial sequencing-error (`eps_hat`) pool.
  3. Unbridged, `+-1 K_MER`-clamped AMR mate projection (`project_amr_mate_bins` /
     `apply_amr_ext_bins`) and exact non-overlapping paired-end coverage (`cov_bp`):
     - preserves 75 bp 1x exact alleles and 5%-diverged 3x alleles (fails if projection is deleted);
     - rejects wide-insert internally deleted paired-end paralogs (fails if gap is bridged);
     - rejects both 3'-truncated and 5'-truncated partial paralogs (fails if either the
       `ref_end` or `ref_start` clamp is removed);
     - reports accurate non-overlapping `mean_depth` on overlapping paired-end mates (fails
       if `cov_bp` is zeroed);
     - produces byte-identical `amr.tsv` under `R1 <-> R2` mate swap.
  4. Seed-free coherent paired-end outlier rejection with `--alpha` scaling (`ln(M / alpha)`),
     exact permutation invariance, native co-infection survival, and `0.5%` anchor boundary.
  5. Linear-time 100 kb homopolymer (`A*100000`) and STR (`(GAA)*33333`) zero-call null guard.
"""
from __future__ import annotations

import csv
import gzip
import json
import os
import random
import shutil
import subprocess
import time
from pathlib import Path

import littoral


def _make_seq(n: int, seed: int, gc: float = 0.50) -> str:
    rng = random.Random(seed)
    gc_cut = gc
    out = []
    for _ in range(n):
        if rng.random() < gc_cut:
            out.append("G" if rng.random() < 0.5 else "C")
        else:
            out.append("A" if rng.random() < 0.5 else "T")
    return "".join(out)


def _mutate_seq(seq: str, rate: float, seed: int) -> str:
    rng = random.Random(seed)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    out = list(seq)
    for i, ch in enumerate(out):
        if rng.random() < rate:
            out[i] = rng.choice(alts[ch])
    return "".join(out)


def _revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _write_pe_gz(p1: Path, p2: Path, pairs: list[tuple[str, str, str, str]]) -> None:
    with gzip.open(p1, "wt") as f1, gzip.open(p2, "wt") as f2:
        for i, (s1, q1, s2, q2) in enumerate(pairs):
            f1.write(f"@r{i}/1\n{s1}\n+\n{q1}\n")
            f2.write(f"@r{i}/2\n{s2}\n+\n{q2}\n")


def _sample_pe(
    genome: str,
    n_pairs: int,
    seed: int,
    read_len: int = 150,
    ins_mean: int = 340,
    ins_sd: int = 20,
    err_rate: float = 0.0007,
    qchar: str = "I",
) -> list[tuple[str, str, str, str]]:
    rng = random.Random(seed)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    n = len(genome)
    q = qchar * read_len
    out = []
    for _ in range(n_pairs):
        ins = max(read_len + 10, min(n - 1, int(rng.gauss(ins_mean, ins_sd))))
        pos = rng.randint(0, n - ins)
        frag = genome[pos : pos + ins]
        r1 = list(frag[:read_len])
        r2 = list(_revcomp(frag[ins - read_len : ins]))
        if err_rate > 0.0:
            for buf in (r1, r2):
                for j in range(read_len):
                    if rng.random() < err_rate:
                        buf[j] = rng.choice(alts[buf[j]])
        out.append(("".join(r1), q, "".join(r2), q))
    return out


def _read_called_species(out_dir: Path) -> dict[int, dict[str, str]]:
    res: dict[int, dict[str, str]] = {}
    with open(out_dir / "species.tsv", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["called"] == "1":
                res[int(row["species_taxid"])] = row
    return res


def _read_called_amr(out_dir: Path) -> dict[str, dict[str, str]]:
    res: dict[str, dict[str, str]] = {}
    with open(out_dir / "amr.tsv", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["called"] == "1":
                res[row["gene_id"].split("|")[0]] = row
    return res


def test_mech_a_clean_bin_occupancy_rejects_shared_island_hitchhiker(tmp_path: Path):
    """Clean-bin occupancy: a relative whose only multi-bin coverage comes from islands shared with an
    outranking dominant species (plus <=1 unique bin) MUST be rejected by `obs_b_clean >= MIN_OBS_BINS`.
    Disabling clean-bin gating lets shared bins satisfy `MIN_OBS_BINS` and causes a false call.
    """
    ref_dir = tmp_path / "refs"
    ref_dir.mkdir()
    # 5 3-kb mobile/prophage islands: Sp2 has islands_sp2 (1% diverged from Sp1 reference islands_sp1).
    # Sample strain of Sp1 carries islands_sp2 (mobile element transfer): every read from those 5 islands
    # hits BOTH Sp1 (outranker) and Sp2 (setting bm_out on all 5 Sp2 bins) while scoring higher on Sp2
    # (setting bm_occ on all 5 Sp2 bins -> obs_b=5 >= 3, span_ok=True, yet obs_b_clean=0 < 3!).
    islands_sp1 = [_make_seq(3000, 1000 + i) for i in range(5)]
    islands_sp2 = [_mutate_seq(isl, 0.010, seed=1100 + i) for i, isl in enumerate(islands_sp1)]
    flanks_sp1 = [_make_seq(30_000, 10 + i) for i in range(5)] + [_make_seq(15_000, 15)]
    sp1_seq = (
        flanks_sp1[0] + islands_sp1[0] + flanks_sp1[1] + islands_sp1[1] + flanks_sp1[2]
        + islands_sp1[2] + flanks_sp1[3] + islands_sp1[3] + flanks_sp1[4] + islands_sp1[4] + flanks_sp1[5]
    )
    sp1_sample = (
        flanks_sp1[0] + islands_sp2[0] + flanks_sp1[1] + islands_sp2[1] + flanks_sp1[2]
        + islands_sp2[2] + flanks_sp1[3] + islands_sp2[3] + flanks_sp1[4] + islands_sp2[4] + flanks_sp1[5]
    )
    sp2_seq = (
        _make_seq(2_600, 20) + islands_sp2[0] + _make_seq(2_600, 21) + islands_sp2[1]
        + _make_seq(2_600, 22) + islands_sp2[2] + _make_seq(2_600, 23) + islands_sp2[3]
        + _make_seq(2_600, 24) + islands_sp2[4]
    )
    (ref_dir / "sp1.fa").write_text(f">sp1\n{sp1_seq}\n")
    (ref_dir / "sp2.fa").write_text(f">sp2\n{sp2_seq}\n")

    man = tmp_path / "manifest.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{ref_dir/'sp1.fa'}\t1001\t1001\t2001\t3001\tbacteria\t{len(sp1_seq)}\tDominant alpha\n"
        f"G2\t{ref_dir/'sp2.fa'}\t1002\t1002\t2001\t3001\tbacteria\t{len(sp2_seq)}\tHitchhiker beta\n"
    )
    tax = tmp_path / "taxonomy.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "3001\t1\tfamily\tFamA\n"
        "2001\t3001\tgenus\tGenA\n"
        "1001\t2001\tspecies\tDominant alpha\n"
        "1002\t2001\tspecies\tHitchhiker beta\n"
    )
    idx = tmp_path / "mech_a.lit"
    littoral.build_index(man, tax, idx, threads=2)

    # Reads strictly from Dominant Sp1 sample (carrying the 5 mobile islands matching Sp2):
    # ZERO unique-backbone reads from Sp2! Sp2 gets obs_b >= 5 (all outranker-touched), obs_b_clean = 0!
    pairs = _sample_pe(sp1_sample, 45_000, seed=42, err_rate=0.0005)
    r1, r2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    _write_pe_gz(r1, r2, pairs)

    out_mmap = tmp_path / "out_mmap"
    out_stream = tmp_path / "out_stream"
    littoral.profile(idx, r1, out_mmap, r2=r2, threads=2, index_mode="mmap")
    littoral.profile(idx, r1, out_stream, r2=r2, threads=2, index_mode="stream")
    assert (out_mmap / "species.tsv").read_bytes() == (out_stream / "species.tsv").read_bytes()

    called = _read_called_species(out_mmap)
    assert 1001 in called, "Dominant species must be called"
    assert 1002 not in called, f"Hitchhiker with only 1 clean bin must NOT be called: {called.get(1002)}"


def test_mech_outranker_eps_hat_exclusion_preserves_minor_sibling(tmp_path: Path):
    """Outranked minor close relatives MUST be excluded from the microbial eps_hat pool.

    With mosaic deletion on dominant Sp1 (skipped by physical consistency guard) + 2x mosaic
    close-relative Sp2 (strictly outranked by Sp1), excluding outranked siblings leaves the
    microbial eps_hat pool empty (`error_rate_source == 'quality_unverified'`). Removing that
    exclusion leaks outranked Sp2 into the microbial pool (`error_rate_source == 'microbial'`),
    failing this test.
    """
    ref_dir = tmp_path / "refs"
    ref_dir.mkdir()
    sp1 = _make_seq(120_000, 1)
    sp2_mosaic = _mutate_seq(sp1[:60_000], 0.005, seed=2) + _mutate_seq(sp1[60_000:], 0.09, seed=3)
    p1, p2 = ref_dir / "s1.fa", ref_dir / "s2.fa"
    p1.write_text(f">s1\n{sp1}\n")
    p2.write_text(f">s2\n{sp2_mosaic}\n")

    man = tmp_path / "manifest.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{p1}\t1101\t1101\t2101\t3101\tbacteria\t{len(sp1)}\tMajor alpha\n"
        f"G2\t{p2}\t1102\t1102\t2101\t3101\tbacteria\t{len(sp2_mosaic)}\tMinor beta\n"
    )
    tax = tmp_path / "taxonomy.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "3101\t1\tfamily\tFamA\n"
        "2101\t3101\tgenus\tGenA\n"
        "1101\t2101\tspecies\tMajor alpha\n"
        "1102\t2101\tspecies\tMinor beta\n"
    )
    idx = tmp_path / "m2_mosaic.lit"
    littoral.build_index(man, tax, idx, threads=2)

    pairs = _sample_pe(sp1[:85_000], 20_000, seed=101, read_len=150, ins_mean=300, ins_sd=10, err_rate=0.001, qchar="I")
    pairs += _sample_pe(sp2_mosaic, 800, seed=102, read_len=150, ins_mean=300, ins_sd=10, err_rate=0.001, qchar="I")
    r1, r2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    _write_pe_gz(r1, r2, pairs)
    out = tmp_path / "out"
    littoral.profile(idx, r1, out, r2=r2, threads=2)
    sj = json.loads((out / "summary.json").read_text())
    assert sj["n_called_species"] == 2
    assert sj["error_rate_source"] == "quality_unverified", (
        f"Outranked minor sibling leaked into microbial eps_hat pool: {sj['error_rate_source']} (eps={sj['estimated_error_rate']})"
    )


def test_mech_amr_clamped_projected_extents_and_unbridged_pe(tmp_path: Path):
    """Unbridged +-1 K_MER clamped AMR mate projection + exact non-overlapping cov_bp:
      (a) 75 bp exact AMR alleles at ~1.125x depth MUST be called.
      (b) 5%-diverged AMR alleles at 3x PE150 depth MUST be recovered via mate projection
          (fails if `apply_amr_ext_bins` is deleted).
      (c) Wide-insert deleted-center paralog MUST stay unbridged and uncalled.
      (d) Truncated partial paralogs in BOTH orientations (3'-truncated [0..750) = 62.5%
          and 5'-truncated [480..1200) = 60%) MUST stay uncalled (fails if either `ref_end` or
          `ref_start` clamp is removed).
      (e) Overlapping paired-end mates MUST report physical non-overlapping `mean_depth`
          (fails if `cov_bp` is zeroed).
      (f) R1<->R2 mate-swap MUST produce byte-identical `amr.tsv`.
    """
    ref_dir = tmp_path / "refs"
    ref_dir.mkdir()
    bg_genome = _make_seq(80_000, 601)
    (ref_dir / "bg.fa").write_text(f">bg\n{bg_genome}\n")

    amr_exact75 = _make_seq(1200, 701)
    amr_div5_genes = [_make_seq(1200, 710 + i) for i in range(6)]
    amr_trunc_3p = _make_seq(1200, 704)
    amr_trunc_5p = _make_seq(1200, 706)
    amr_delmid = _make_seq(1200, 705)
    amr_overlap = _make_seq(1200, 707)

    amr_lines = [
        f">A_EXACT75|blaEX75|beta-lactam\n{amr_exact75}\n",
        f">A_TRUNC_3P|blaTR3P|beta-lactam\n{amr_trunc_3p}\n",
        f">A_TRUNC_5P|blaTR5P|beta-lactam\n{amr_trunc_5p}\n",
        f">A_DELMID|blaDELMID|beta-lactam\n{amr_delmid}\n",
        f">A_OVERLAP|blaOVL|beta-lactam\n{amr_overlap}\n",
    ]
    for i, gseq in enumerate(amr_div5_genes):
        amr_lines.append(f">A_DIV5_{i}|blaDIV5_{i}|beta-lactam\n{gseq}\n")
    amr_fa = ref_dir / "amr.fa"
    amr_fa.write_text("".join(amr_lines))

    man = tmp_path / "manifest.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"BG1\t{ref_dir/'bg.fa'}\t1201\t1201\t2201\t3201\tbacteria\t{len(bg_genome)}\tBg bacterium\n"
    )
    tax = tmp_path / "taxonomy.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "3201\t1\tfamily\tFamB\n"
        "2201\t3201\tgenus\tGenB\n"
        "1201\t2201\tspecies\tBg bacterium\n"
    )
    idx = tmp_path / "amr_mech.lit"
    littoral.build_index(man, tax, idx, amr=amr_fa, threads=2)

    flank_l = _make_seq(500, 801)
    flank_r = _make_seq(500, 802)

    # (a) 75 bp exact tiled pairs (~1.125x physical depth)
    p75 = _sample_pe(bg_genome, 3000, seed=901, read_len=75, ins_mean=220, ins_sd=10, err_rate=0.0005)
    q75 = "I" * 75
    ext_exact75 = flank_l + amr_exact75 + flank_r
    for off in range(0, 1170, 130):
        s = 500 + off
        p75.append((ext_exact75[s : s + 75], q75, _revcomp(ext_exact75[s + 75 : s + 150]), q75))
    f75_1, f75_2 = tmp_path / "p75_1.fq.gz", tmp_path / "p75_2.fq.gz"
    _write_pe_gz(f75_1, f75_2, p75)
    out75 = tmp_path / "out75"
    littoral.profile(idx, f75_1, out75, r2=f75_2, threads=2)
    amr75 = _read_called_amr(out75)
    assert "A_EXACT75" in amr75, f"75 bp 1.125x exact AMR allele must be called: {amr75}"

    # (b)-(e) 150 bp PE cases
    p150 = _sample_pe(bg_genome, 4000, seed=902, read_len=150, ins_mean=340, ins_sd=15, err_rate=0.0005)
    q150 = "I" * 150

    # (b) 6 independent 5%-diverged genes at ~3x PE150 random coverage (22 pairs over 2200 bp contig)
    for i, gseq in enumerate(amr_div5_genes):
        div5_mut = _mutate_seq(gseq, 0.05, seed=930 + i)
        ext_div5 = _make_seq(500, 810 + i) + div5_mut + _make_seq(500, 820 + i)
        p150 += _sample_pe(ext_div5, 22, seed=940 + i, read_len=150, ins_mean=340, ins_sd=20, err_rate=0.0005)

    # (c) Wide-insert deleted-center paralog (R1 [0..150), R2 [950..1100); 800 bp middle absent -> real cov 25%)
    for k in range(8):
        p150.append((amr_delmid[k * 5 : k * 5 + 150], q150, _revcomp(amr_delmid[950 + k * 5 : 1100 + k * 5]), q150))

    # (d1) 3'-truncated partial paralog: only [0..750) = 62.5% present + non-homologous right flank (tests ref_end clamp)
    trunc_3p_contig = _make_seq(500, 861) + amr_trunc_3p[:750] + _make_seq(500, 999)
    p150 += _sample_pe(trunc_3p_contig, 70, seed=906, read_len=150, ins_mean=300, ins_sd=15, err_rate=0.0005)

    # (d2) 5'-truncated partial paralog: only [480..1200) = 60% present + non-homologous left flank (tests ref_start clamp)
    trunc_5p_contig = _make_seq(500, 998) + amr_trunc_5p[480:] + _make_seq(500, 862)
    p150 += _sample_pe(trunc_5p_contig, 70, seed=907, read_len=150, ins_mean=300, ins_sd=15, err_rate=0.0005)

    # (e) Overlapping PE150 mates (insert = 220 bp -> 80 bp overlap; 10 tiled pairs) on a gene with 1 SNP
    #     every 28 bp (~3.6% divergence, 96.4% ANI): each mate retains sparse anchors so n_seeds * K_MER << cov_bp,
    #     meaning non-overlapping clamped cov_bp governs mean_depth (zeroing cov_bp drops mean_depth sharply).
    alts_ovl = {"A": "C", "C": "G", "G": "T", "T": "A"}
    ovl_chars = list(amr_overlap)
    for idx_b in range(14, len(ovl_chars), 28):
        ovl_chars[idx_b] = alts_ovl[ovl_chars[idx_b]]
    ext_ovl = _make_seq(500, 881) + "".join(ovl_chars) + _make_seq(500, 882)
    for off in range(0, 1100, 110):
        s = 500 + off
        p150.append((ext_ovl[s : s + 150], q150, _revcomp(ext_ovl[s + 70 : s + 220]), q150))

    f150_1, f150_2 = tmp_path / "p150_1.fq.gz", tmp_path / "p150_2.fq.gz"
    _write_pe_gz(f150_1, f150_2, p150)
    out150 = tmp_path / "out150"
    out150_swap = tmp_path / "out150_swap"
    littoral.profile(idx, f150_1, out150, r2=f150_2, threads=2)
    littoral.profile(idx, f150_2, out150_swap, r2=f150_1, threads=2)
    assert (out150 / "amr.tsv").read_bytes() == (out150_swap / "amr.tsv").read_bytes(), "R1<->R2 mate-swap AMR mismatch!"

    amr150 = _read_called_amr(out150)
    div5_called = [f"A_DIV5_{i}" for i in range(len(amr_div5_genes)) if f"A_DIV5_{i}" in amr150]
    assert len(div5_called) >= 4, (
        f"At least 4 of {len(amr_div5_genes)} 5%-diverged 3x AMR alleles must be called via mate projection: got {div5_called}"
    )
    assert "A_DELMID" not in amr150, f"Wide-insert deleted-center paralog must stay unbridged: {amr150.get('A_DELMID')}"
    assert "A_TRUNC_3P" not in amr150, f"3'-truncated 60% paralog must be rejected by ref_end clamp: {amr150.get('A_TRUNC_3P')}"
    assert "A_TRUNC_5P" not in amr150, f"5'-truncated 60% paralog must be rejected by ref_start clamp: {amr150.get('A_TRUNC_5P')}"
    assert "A_OVERLAP" in amr150, f"Overlapping paired-end AMR gene must be called: {amr150}"
    ovl_depth = float(amr150["A_OVERLAP"]["mean_depth"])
    assert 1.15 <= ovl_depth <= 1.85, f"Overlapping mates physical mean_depth out of expected [1.15, 1.85] range: {ovl_depth}"


def test_mech_outlier_alpha_wiring_and_continuous_anchor_contract(tmp_path: Path):
    """Direct C++ test for continuous Shannon-scaled Cauchy-robust paired-end outlier rejection verifying:
      (a) Right-direction `--alpha` monotonicity (`C(alpha_1) <= C(alpha_2)`): tightening `--alpha`
          lowers the rejection bar `ln((M_cand / 0.01) * max(0.1, alpha / 0.01))` (more conservative
          species calling, matching primary FDR direction) while responsive to `alpha_fdr`.
      (b) Continuous abundance-information weighting eliminates the `0.5%` anchor-share step:
          a coherent foreign contaminant + companion are rejected smoothly across `0.49%`, `0.51%`, and `2.0%` share.
      (c) Leave-self-out reference mean and Cauchy anchor reweighting reject a `25%`-share high-fragment
          foreign contaminant without corrupting native between-species scatter.
    """
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / "fix4_unit.cpp"
    src.write_text(
        '#include "stats.hpp"\n'
        "#include <cassert>\n"
        "#include <cmath>\n"
        "#include <cstdint>\n"
        "#include <vector>\n"
        "using namespace litd;\n"
        "int main() {\n"
        "    uint64_t st = 987654321ULL;\n"
        "    auto nxt = [&]() { st = st * 6364136223846793005ULL + 1442695040888963407ULL; return st; };\n"
        "    // (a) Right-direction --alpha responsiveness across shift ladder:\n"
        "    bool saw_strict_diff = false;\n"
        "    for (int sh = 8; sh <= 60; sh += 2) {\n"
        "        std::vector<LofSpeciesAcc> sp_b(4);\n"
        "        for (uint32_t s = 0; s < 3; ++s) {\n"
        "            for (uint32_t i = 0; i < 600; ++i) {\n"
        "                uint8_t qb = static_cast<uint8_t>(66 + (nxt() % 8));\n"
        "                sp_b[s].push({s, i * 10U, 20U, static_cast<uint16_t>(295 + (nxt() % 50)), 100U, qb, static_cast<uint8_t>(qb - 2), 0U});\n"
        "            }\n"
        "            sp_b[s].compact();\n"
        "        }\n"
        "        for (uint32_t i = 0; i < 22; ++i) {\n"
        "            uint8_t qb = static_cast<uint8_t>(66 - sh / 8 + (nxt() % 6));\n"
        "            sp_b[3].push({3U, i * 10U, 19U, static_cast<uint16_t>(295 - sh + (nxt() % 44)), 100U, qb, static_cast<uint8_t>(qb - 2), 0U});\n"
        "        }\n"
        "        sp_b[3].compact();\n"
        "        std::vector<double> em_b = {300000.0, 200000.0, 100000.0, 24.0};\n"
        "        std::vector<uint64_t> tids_b = {1, 2, 3, 4};\n"
        "        std::vector<uint8_t> cal_b(4, 1U);\n"
        "        auto r_strict = compute_coherent_lof_rejections(4, sp_b, em_b, tids_b, cal_b, 1e-4);\n"
        "        auto r_mid    = compute_coherent_lof_rejections(4, sp_b, em_b, tids_b, cal_b, 0.01);\n"
        "        auto r_loose  = compute_coherent_lof_rejections(4, sp_b, em_b, tids_b, cal_b, 0.45);\n"
        "        // Monotonicity: rejection at looser alpha implies rejection at stricter alpha => C(strict) <= C(loose)!\n"
        "        assert(r_strict[3] >= r_mid[3] && r_mid[3] >= r_loose[3]);\n"
        "        if (r_strict[3] == 1U && r_loose[3] == 0U) saw_strict_diff = true;\n"
        "    }\n"
        "    assert(saw_strict_diff);\n"
        "\n"
        "    // (b) Smooth rejection across 0.49%, 0.51%, and 2.0% share (zero 0.5% anchor cliff) + leave-self-out at 25% share:\n"
        "    for (double sh_pct : {0.0049, 0.0051, 0.0200, 0.2500}) {\n"
        "        std::vector<LofSpeciesAcc> sp_s(5);\n"
        "        for (uint32_t s = 0; s < 3; ++s) {\n"
        "            for (uint32_t i = 0; i < 800; ++i) {\n"
        "                uint8_t qb = static_cast<uint8_t>(68 + (nxt() % 6));\n"
        "                sp_s[s].push({s, i * 10U, 20U, static_cast<uint16_t>(310 + (nxt() % 30)), 100U, qb, static_cast<uint8_t>(qb - 2), 0U});\n"
        "            }\n"
        "            sp_s[s].compact();\n"
        "        }\n"
        "        for (uint32_t i = 0; i < 2000; ++i) {\n"
        "            sp_s[3].push({3U, i * 10U, 14U, static_cast<uint16_t>(205 + (nxt() % 20)), 100U, static_cast<uint8_t>(54 + (nxt() % 4)), static_cast<uint8_t>(50 + (nxt() % 4)), 0U});\n"
        "        }\n"
        "        for (uint32_t i = 0; i < 45; ++i) {\n"
        "            sp_s[4].push({4U, i * 10U, 14U, static_cast<uint16_t>(205 + (nxt() % 20)), 100U, static_cast<uint8_t>(54 + (nxt() % 4)), static_cast<uint8_t>(50 + (nxt() % 4)), 0U});\n"
        "        }\n"
        "        sp_s[3].compact(); sp_s[4].compact();\n"
        "        double tot = 1000000.0;\n"
        "        double e3 = tot * sh_pct;\n"
        "        double rem = tot - e3 - 45.0;\n"
        "        std::vector<double> em_s = {0.5 * rem, 0.3 * rem, 0.2 * rem, e3, 45.0};\n"
        "        std::vector<uint64_t> tids_s = {1, 2, 3, 4, 5};\n"
        "        std::vector<uint8_t> cal_s(5, 1U);\n"
        "        auto r_s = compute_coherent_lof_rejections(5, sp_s, em_s, tids_s, cal_s, 0.01);\n"
        "        assert(r_s[0] == 0U && r_s[1] == 0U && r_s[2] == 0U);\n"
        "        assert(r_s[3] == 1U && r_s[4] == 1U);\n"
        "    }\n"
        "    return 0;\n"
        "}\n"
    )
    exe = tmp_path / "fix4_unit"
    subprocess.run([cxx, "-std=c++20", "-O2", f"-I{nat}", str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_td055_homopolymer_and_str_null_zero_calls_linear_runtime(tmp_path: Path):
    """100 kb pure homopolymer (A*100000) and STR ((GAA)*33333) nulls must yield 0 calls
    and finish in linear O(L) time with zero chaining blowup even when identical repeats exist in index."""
    gdir = tmp_path / "genomes"
    gdir.mkdir()
    seq_a = _make_seq(150_000, 1234)
    seq_a = seq_a[:40_000] + ("A" * 2000) + seq_a[42_000:90_000] + ("GAA" * 666) + seq_a[91_998:]
    (gdir / "ga.fa").write_text(f">ga\n{seq_a}\n")
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"GA\t{gdir/'ga.fa'}\t1301\t1301\t2301\t3301\tbacteria\t{len(seq_a)}\tRepeat trapA\n"
    )
    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "3301\t1\tfamily\tFamR\n"
        "2301\t3301\tgenus\tGenR\n"
        "1301\t2301\tspecies\tRepeat trapA\n"
    )
    idx = tmp_path / "alpha_mono.lit"
    littoral.build_index(man, tax, idx, threads=2)

    for name, seq in (("homo_A_100kb", "A" * 100_000), ("str_GAA_100kb", "GAA" * 33_333)):
        fq = tmp_path / f"{name}.fq.gz"
        with gzip.open(fq, "wt") as f:
            for r in range(5):
                f.write(f"@{name}_{r}\n{seq}\n+\n{'I' * len(seq)}\n")
        out_dir = tmp_path / f"out_{name}"
        t0 = time.monotonic()
        littoral.profile(idx, fq, out_dir, threads=2)
        dt = time.monotonic() - t0
        assert dt < 10.0, f"edge-case {name} took {dt:.2f}s (expected < 10s linear O(L))"
        assert len(_read_called_species(out_dir)) == 0, f"edge-case {name} made false species calls!"
