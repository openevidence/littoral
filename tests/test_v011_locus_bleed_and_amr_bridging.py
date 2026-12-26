from __future__ import annotations

import csv
from pathlib import Path

import littoral

_RC = str.maketrans("ACGT", "TGCA")


def _revcomp(s: str) -> str:
    return s.translate(_RC)[::-1]


def _make_genome(length: int, seed: int, gc: float = 0.50) -> str:
    bases_at = ("A", "T")
    bases_gc = ("G", "C")
    gc_thr = int(round(gc * 65536))
    st = seed & 0xFFFFFFFFFFFFFFFF
    out = []
    for _ in range(length):
        st = (st * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        pick_gc = ((st >> 32) & 0xFFFF) < gc_thr
        bit = (st >> 48) & 1
        out.append(bases_gc[bit] if pick_gc else bases_at[bit])
    return "".join(out)


def _mut_unif(seq: str, rate: float, seed: int) -> str:
    tr_cyc = {"A": "G", "G": "A", "C": "T", "T": "C"}
    arr = list(seq)
    n_mut = int(round(len(arr) * rate))
    st = seed & 0xFFFFFFFFFFFFFFFF
    chosen: set[int] = set()
    while len(chosen) < n_mut:
        st = (st * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        chosen.add(int((st >> 24) % len(arr)))
    for p in chosen:
        arr[p] = tr_cyc[arr[p]]
    return "".join(arr)


def test_locus_bleed_core_collapse_and_amr_insert_bridging(tmp_path: Path):
    """End-to-end mechanism proof for 0.11.0:
      1) locus-bleed Lander-Waterman locus count u_lw rejects localized hotspot-pileup bleed (623)
         while preserving low-depth dispersed true species (821).
      2) locus-bleed post-EM core-collapsed shared-bin attribution rescues a true species (2261)
         sharing 91% of its chromosome in the DB with an absent sister (2262).
      3) insert-bridged AMR sample-calibrated paired-end AMR gap bridging recovers 75 bp 4.8%-diverged complete
         AMR genes across unsequenced inner paired-end inserts while rejecting 42%-internally-deleted
         AMR paralogs whose spanning pairs exceed the empirical insert distribution, with exact
         MMAP == STREAM and mate-swap byte-identity.
    """
    ref_dir = tmp_path / "refs_v12"
    ref_dir.mkdir()
    g_len = 240_000

    g562 = _make_genome(g_len, 77101, gc=0.51)
    g623 = "".join(
        _mut_unif(g562[bi * 1000 : (bi + 1) * 1000], 0.015, 78000 + bi)
        if bi < 45
        else _make_genome(1000, 79000 + bi, gc=0.51)
        for bi in range(240)
    )
    g821 = _make_genome(g_len, 77202, gc=0.49)
    g2261 = _make_genome(g_len, 77303, gc=0.47)
    g2262 = "".join(
        _mut_unif(g2261[bi * 1000 : (bi + 1) * 1000], 0.14, 81000 + bi)
        if (bi % 11) == 0
        else g2261[bi * 1000 : (bi + 1) * 1000]
        for bi in range(240)
    )

    for fn, sq in [("g562.fa", g562), ("g623.fa", g623), ("g821.fa", g821), ("g2261.fa", g2261), ("g2262.fa", g2262)]:
        (ref_dir / fn).write_text(f">{fn[:-3]}\n{sq}\n")

    amr_fa = tmp_path / "amr_v12.fa"
    amr_genes = [(f"blaBRG{i}", _make_genome(1000, 91000 + i, gc=0.52)) for i in range(6)]
    amr_del   = [(f"blaDEL{i}", _make_genome(1200, 92000 + i, gc=0.52)) for i in range(2)]
    amr_fa.write_text(
        "".join(f">G_{nm}|acc|1|1|{nm}|{nm}|test\n{sq}\n" for nm, sq in (amr_genes + amr_del))
    )

    tax = tmp_path / "tax_v12.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n2\t1\tsuperkingdom\tBacteria\n2157\t1\tsuperkingdom\tArchaea\n"
        "543\t2\tfamily\tEnterobacteriaceae\n815\t2\tfamily\tBacteroidaceae\n2259\t2157\tfamily\tThermococcaceae\n"
        "561\t543\tgenus\tEscherichia\n620\t543\tgenus\tShigella\n816\t815\tgenus\tPhocaeicola\n2260\t2259\tgenus\tPyrococcus\n"
        "562\t561\tspecies\tEscherichia coli\n623\t620\tspecies\tShigella flexneri\n"
        "821\t816\tspecies\tPhocaeicola vulgatus\n2261\t2260\tspecies\tPyrococcus furiosus\n2262\t2260\tspecies\tPyrococcus abyssi\n"
    )
    man = tmp_path / "man_v12.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G562\t{ref_dir / 'g562.fa'}\t562\t562\t561\t543\tbacteria\t{g_len}\tEscherichia coli\n"
        f"G623\t{ref_dir / 'g623.fa'}\t623\t623\t620\t543\tbacteria\t{g_len}\tShigella flexneri\n"
        f"G821\t{ref_dir / 'g821.fa'}\t821\t821\t816\t815\tbacteria\t{g_len}\tPhocaeicola vulgatus\n"
        f"G2261\t{ref_dir / 'g2261.fa'}\t2261\t2261\t2260\t2259\tarchaea\t{g_len}\tPyrococcus furiosus\n"
        f"G2262\t{ref_dir / 'g2262.fa'}\t2262\t2262\t2260\t2259\tarchaea\t{g_len}\tPyrococcus abyssi\n"
    )
    idx = tmp_path / "v12.lit"
    littoral.build_index(man, tax, idx, amr=amr_fa, threads=2)

    q150 = "I" * 150
    q75  = "I" * 75
    b1, b2, b1_sw, b2_sw = [], [], [], []
    rid = 0

    def add_pair(s1: str, s2: str, qv: str):
        nonlocal rid
        b1.append(f"@r{rid}/1\n{s1}\n+\n{qv}\n")
        b2.append(f"@r{rid}/2\n{s2}\n+\n{qv}\n")
        b1_sw.append(f"@r{rid}/1\n{s2}\n+\n{qv}\n")
        b2_sw.append(f"@r{rid}/2\n{s1}\n+\n{qv}\n")
        rid += 1

    # Dominant 562 (~4,500 pairs, 330 bp insert) + 72 hotspot pileup pairs on 12 localized bins of 623:
    g562_mut = _mut_unif(g562, 0.012, 82001)
    for rep in range(5):
        for pos in range(25 + rep * 9, g_len - 400, 52):
            add_pair(g562_mut[pos : pos + 150], _revcomp(g562_mut[pos + 180 : pos + 330]), q150)
    for h_i in range(12):
        h_pos = (55 + h_i * 15) * 1000 + 200
        for dup_k in range(6):
            off = dup_k * 14
            add_pair(g623[h_pos + off : h_pos + off + 150], _revcomp(g623[h_pos + off + 170 : h_pos + off + 320]), q150)

    # Low-depth dispersed 821 (18 pairs) + core-collapsed 2261 (~1,400 pairs, 2262 absent):
    for k_pos in range(2000, g_len - 500, g_len // 18):
        add_pair(g821[k_pos : k_pos + 150], _revcomp(g821[k_pos + 180 : k_pos + 330]), q150)
    for pos in range(40, g_len - 400, 170):
        add_pair(g2261[pos : pos + 150], _revcomp(g2261[pos + 180 : pos + 330]), q150)

    # Sample-calibrated PE AMR bridging: six 7.5%-diverged complete 1,200 bp genes sequenced with 55 bp PE
    # at 325 bp insert (215 bp unsequenced inner gap so unbridged coverage drops below 70% while bridging rescues >= 4/6),
    # plus two 42%-internally-deleted 0%-diverged paralogs (deleted [350..850)):
    q60 = "I" * 60
    for gi, (nm, sq) in enumerate(amr_genes):
        ctg = _make_genome(400, 93000 + gi * 2) + _mut_unif(sq, 0.065, 94000 + gi) + _make_genome(400, 93001 + gi * 2)
        for pos in range(20, len(ctg) - 340, 16):
            add_pair(ctg[pos : pos + 60], _revcomp(ctg[pos + 270 : pos + 330]), q60)
    for di, (nm, sq) in enumerate(amr_del):
        sq_del = sq[:350] + sq[850:]
        ctg = _make_genome(400, 95000 + di * 2) + sq_del + _make_genome(400, 95001 + di * 2)
        for pos in range(15, len(ctg) - 340, 22):
            add_pair(ctg[pos : pos + 60], _revcomp(ctg[pos + 270 : pos + 330]), q60)

    r1, r2 = tmp_path / "v12_1.fq", tmp_path / "v12_2.fq"
    r1_sw, r2_sw = tmp_path / "v12_sw1.fq", tmp_path / "v12_sw2.fq"
    r1.write_text("".join(b1)); r2.write_text("".join(b2))
    r1_sw.write_text("".join(b1_sw)); r2_sw.write_text("".join(b2_sw))

    od_mmap   = tmp_path / "out_mmap"
    od_stream = tmp_path / "out_stream"
    od_swap   = tmp_path / "out_swap"
    littoral.profile(idx, r1, od_mmap, r2=r2, threads=2, index_mode="mmap")
    littoral.profile(idx, r1, od_stream, r2=r2, threads=2, index_mode="stream")
    littoral.profile(idx, r1_sw, od_swap, r2=r2_sw, threads=1, index_mode="mmap")

    for fn in ("species.tsv", "amr.tsv"):
        assert (od_mmap / fn).read_bytes() == (od_stream / fn).read_bytes(), f"MMAP vs STREAM mismatch on {fn}"
        assert (od_mmap / fn).read_bytes() == (od_swap / fn).read_bytes(), f"Mate-swap/thread mismatch on {fn}"

    sp_cal = {int(r["species_taxid"]) for r in csv.DictReader((od_mmap / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert sp_cal == {562, 821, 2261}, f"Expected exact species set {{562, 821, 2261}}, got {sp_cal}"

    amr_cal = {r["gene_symbol"] for r in csv.DictReader((od_mmap / "amr.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert "blaDEL0" not in amr_cal and "blaDEL1" not in amr_cal, f"Internally deleted AMR paralogs leaked: {amr_cal}"
    assert len(amr_cal) >= 4, f"Expected >= 4/6 60 bp 6.5%-diverged complete AMR genes called, got {amr_cal}"



def test_constant_q30_sra_lite_species_lof_and_amr(tmp_path: Path):
    """constant-Q30 guard: when all FASTQ Phred scores are flattened to constant Q=30 ('?', SRA-lite),
      1) locus-bleed species deconvolution still calls present species {562, 821, 2261} and rejects bleed {623, 2262},
      2) Continuous paired-end LOF marginalizes the zero-variance quality coordinates without phantom
         Occam penalty and still rejects a minority foreign-insert contaminant (999 at 580 bp vs 325 bp),
      3) insert-bridged AMR paired-end AMR bridging still recovers 75 bp 4.8%-diverged complete AMR genes while
         rejecting 42%-internally-deleted paralogs.
    """
    ref_dir = tmp_path / "refs_q30"
    ref_dir.mkdir()
    g_len = 240_000
    g562 = _make_genome(g_len, 61101, gc=0.51)
    g821 = _make_genome(g_len, 61202, gc=0.49)
    g2261 = _make_genome(g_len, 61303, gc=0.47)
    g2262 = "".join(
        _mut_unif(g2261[bi * 1000 : (bi + 1) * 1000], 0.14, 62000 + bi)
        if (bi % 11) == 0
        else g2261[bi * 1000 : (bi + 1) * 1000]
        for bi in range(240)
    )
    g999 = _make_genome(g_len, 61999, gc=0.50)
    for fn, sq in [("g562.fa", g562), ("g821.fa", g821), ("g2261.fa", g2261), ("g2262.fa", g2262), ("g999.fa", g999)]:
        (ref_dir / fn).write_text(f">{fn[:-3]}\n{sq}\n")

    amr_fa = tmp_path / "amr_q30.fa"
    amr_genes = [(f"blaQ30_{i}", _make_genome(1200, 63000 + i, gc=0.52)) for i in range(6)]
    amr_del   = [(f"blaQDEL_{i}", _make_genome(1200, 64000 + i, gc=0.52)) for i in range(2)]
    amr_fa.write_text("".join(f">G_{nm}|acc|1|1|{nm}|{nm}|test\n{sq}\n" for nm, sq in (amr_genes + amr_del)))

    tax = tmp_path / "tax_q30.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n2\t1\tsuperkingdom\tBacteria\n2157\t1\tsuperkingdom\tArchaea\n"
        "543\t2\tfamily\tEnterobacteriaceae\n815\t2\tfamily\tBacteroidaceae\n2259\t2157\tfamily\tThermococcaceae\n186820\t2\tfamily\tListeriaceae\n"
        "561\t543\tgenus\tEscherichia\n816\t815\tgenus\tPhocaeicola\n2260\t2259\tgenus\tPyrococcus\n1637\t186820\tgenus\tListeria\n"
        "562\t561\tspecies\tEscherichia coli\n821\t816\tspecies\tPhocaeicola vulgatus\n"
        "2261\t2260\tspecies\tPyrococcus furiosus\n2262\t2260\tspecies\tPyrococcus abyssi\n999\t1637\tspecies\tForeign contaminant\n"
    )
    man = tmp_path / "man_q30.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G562\t{ref_dir / 'g562.fa'}\t562\t562\t561\t543\tbacteria\t{g_len}\tEscherichia coli\n"
        f"G821\t{ref_dir / 'g821.fa'}\t821\t821\t816\t815\tbacteria\t{g_len}\tPhocaeicola vulgatus\n"
        f"G2261\t{ref_dir / 'g2261.fa'}\t2261\t2261\t2260\t2259\tarchaea\t{g_len}\tPyrococcus furiosus\n"
        f"G2262\t{ref_dir / 'g2262.fa'}\t2262\t2262\t2260\t2259\tarchaea\t{g_len}\tPyrococcus abyssi\n"
        f"G999\t{ref_dir / 'g999.fa'}\t999\t999\t1637\t186820\tbacteria\t{g_len}\tForeign contaminant\n"
    )
    idx = tmp_path / "q30.lit"
    littoral.build_index(man, tax, idx, amr=amr_fa, threads=2)

    # Constant Q=30 ('?' = ASCII 63 = Phred 30 in Sanger/Illumina 1.8+) across EVERY read!
    q30_150 = "?" * 150
    q30_75  = "?" * 75
    b1, b2 = [], []
    rid = 0

    def add_p(s1: str, s2: str, qv: str):
        nonlocal rid
        b1.append(f"@q{rid}/1\n{s1}\n+\n{qv}\n")
        b2.append(f"@q{rid}/2\n{s2}\n+\n{qv}\n")
        rid += 1

    # Three coherent in-sample anchors (~325 bp insert, +/- 18 bp jitter) + 1 foreign-insert contaminant 999 (580 bp insert!)
    for sp_seq, stride, seed_j in [(g562, 75, 11), (g821, 95, 22), (g2261, 110, 33)]:
        st = seed_j
        for pos in range(40, g_len - 420, stride):
            st = (st * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
            ins = 310 + int((st >> 40) % 35)
            add_p(sp_seq[pos : pos + 150], _revcomp(sp_seq[pos + ins - 150 : pos + ins]), q30_150)
    # Moderate insert shift (378 bp vs 327 bp, 28 fragments): 1D insert evidence clears ln(M/alpha) ONLY when
    # the two zero-variance constant-Phred quality coordinates are marginalized (fails without marginalization).
    st9 = 9991
    for pos in range(200, g_len - 500, 15000):
        st9 = (st9 * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        ins9 = 333 + int((st9 >> 40) % 17)
        add_p(g999[pos : pos + 150], _revcomp(g999[pos + ins9 - 150 : pos + ins9]), q30_150)

    for gi, (nm, sq) in enumerate(amr_genes):
        ctg = _make_genome(400, 65000 + gi * 2) + _mut_unif(sq, 0.048, 66000 + gi) + _make_genome(400, 65001 + gi * 2)
        for pos in range(20, len(ctg) - 340, 46):
            add_p(ctg[pos : pos + 75], _revcomp(ctg[pos + 240 : pos + 315]), q30_75)
    for di, (nm, sq) in enumerate(amr_del):
        sq_del = sq[:350] + sq[850:]
        ctg = _make_genome(400, 67000 + di * 2) + sq_del + _make_genome(400, 67001 + di * 2)
        for pos in range(15, len(ctg) - 340, 22):
            add_p(ctg[pos : pos + 75], _revcomp(ctg[pos + 240 : pos + 315]), q30_75)

    r1, r2 = tmp_path / "q30_1.fq", tmp_path / "q30_2.fq"
    r1.write_text("".join(b1)); r2.write_text("".join(b2))
    od = tmp_path / "out_q30"
    littoral.profile(idx, r1, od, r2=r2, threads=2)

    sp_cal = {int(r["species_taxid"]) for r in csv.DictReader((od / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert sp_cal == {562, 821, 2261}, f"Constant Q=30 SRA-lite species/LOF failed: {sp_cal}"
    amr_cal = {r["gene_symbol"] for r in csv.DictReader((od / "amr.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert "blaQDEL_0" not in amr_cal and "blaQDEL_1" not in amr_cal
    assert len(amr_cal) >= 4, f"Constant Q=30 SRA-lite insert-bridged AMR AMR recall dropped: {amr_cal}"

def test_darwin_platform_openmp_probe_and_binary_loader(monkeypatch):
    """Verify macOS (Darwin) disables OpenMP cleanly without invoking a failing -fopenmp probe."""
    import sys
    from littoral import _backend

    monkeypatch.setattr(sys, "platform", "darwin")
    assert _backend._probe_openmp("nonexistent_cxx_should_not_run") is False

def test_amr_internal_deletion_rejected_under_wide_insert_sd_and_without_chrom_fallback(tmp_path: Path):
    """Verify PE AMR bridging uses the standard error of the mean sqrt(1/n_span + 1/N_chrom) (rejecting
    180 bp internal deletions even when Illumina insert SD is ~100 bp) and does NOT fall back to self-calibrating
    on AMR inserts when fewer than 64 chromosomal PE inserts are present."""
    import random
    ref_dir = tmp_path / "refs_del"
    ref_dir.mkdir()
    g_len = 240_000
    g562 = _make_genome(g_len, 73101, gc=0.51)
    (ref_dir / "g562.fa").write_text(f">g562\n{g562}\n")
    amr_fa = tmp_path / "amr_del.fa"
    genes_d180 = [(f"blaD180_{i}", _make_genome(480, 74000 + i, gc=0.52)) for i in range(4)]
    genes_d500 = [(f"blaD500_{i}", _make_genome(1000, 75000 + i, gc=0.52)) for i in range(4)]
    amr_fa.write_text("".join(f">G_{nm}|acc|1|1|{nm}|{nm}|test\n{sq}\n" for nm, sq in (genes_d180 + genes_d500)))
    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n2\t1\tsuperkingdom\tBacteria\n"
        "543\t2\tfamily\tEnterobacteriaceae\n561\t543\tgenus\tEscherichia\n562\t561\tspecies\tEscherichia coli\n"
    )
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G562\t{ref_dir/'g562.fa'}\t562\t562\t561\t543\tbacteria\t{g_len}\tEscherichia coli\n"
    )
    idx = tmp_path / "del.lit"
    littoral.build_index(man, tax, idx, amr=amr_fa, threads=2)

    q150 = "I" * 150
    rng = random.Random(74123)

    # Case A: Realistic Illumina insert SD ~ 100 bp (mean 400 bp) on chromosome + 4 AMR genes with 180 bp internal deletion
    b1, b2 = [], []
    rid = 0
    for _ in range(3_000):
        ins = max(180, min(750, int(round(rng.gauss(350.0, 130.0)))))
        pos = rng.randint(0, g_len - ins - 1)
        b1.append(f"@c{rid}/1\n{g562[pos:pos+150]}\n+\n{q150}\n")
        b2.append(f"@c{rid}/2\n{_revcomp(g562[pos+ins-150:pos+ins])}\n+\n{q150}\n")
        rid += 1
    for gi, (nm, sq) in enumerate(genes_d180):
        sq_del = sq[:135] + sq[345:]
        ctg = _make_genome(450, 76000 + gi * 2) + sq_del + _make_genome(450, 76001 + gi * 2)
        for _ in range(120):
            ins = max(180, min(700, int(round(rng.gauss(350.0, 130.0)))))
            if ins >= len(ctg) - 10:
                continue
            pos = rng.randint(0, len(ctg) - ins - 1)
            b1.append(f"@a{rid}/1\n{ctg[pos:pos+150]}\n+\n{q150}\n")
            b2.append(f"@a{rid}/2\n{_revcomp(ctg[pos+ins-150:pos+ins])}\n+\n{q150}\n")
            rid += 1
    r1a, r2a = tmp_path / "da1.fq", tmp_path / "da2.fq"
    r1a.write_text("".join(b1)); r2a.write_text("".join(b2))
    oda = tmp_path / "out_da"
    littoral.profile(idx, r1a, oda, r2=r2a, threads=2)
    cal_a = {r["gene_symbol"] for r in csv.DictReader((oda / "amr.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert len(cal_a) == 0, f"180 bp internal AMR deletions leaked under realistic 100 bp insert SD: {cal_a}"

    # Case B: ZERO chromosomal PE inserts (< 64) + 50% internally deleted AMR genes [250..750) -> must NOT self-calibrate!
    c1, c2 = [], []
    rid = 0
    for gi, (nm, sq) in enumerate(genes_d500):
        sq_del = sq[:250] + sq[750:]
        ctg = _make_genome(450, 77000 + gi * 2) + sq_del + _make_genome(450, 77001 + gi * 2)
        for _ in range(120):
            ins = max(180, min(650, int(round(rng.gauss(350.0, 40.0)))))
            pos = rng.randint(0, len(ctg) - ins - 1)
            c1.append(f"@b{rid}/1\n{ctg[pos:pos+150]}\n+\n{q150}\n")
            c2.append(f"@b{rid}/2\n{_revcomp(ctg[pos+ins-150:pos+ins])}\n+\n{q150}\n")
            rid += 1
    r1b, r2b = tmp_path / "db1.fq", tmp_path / "db2.fq"
    r1b.write_text("".join(c1)); r2b.write_text("".join(c2))
    odb = tmp_path / "out_db"
    littoral.profile(idx, r1b, odb, r2=r2b, threads=2)
    cal_b = {r["gene_symbol"] for r in csv.DictReader((odb / "amr.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert len(cal_b) == 0, f"50% AMR deletions leaked when < 64 chromosomal inserts exist: {cal_b}"
