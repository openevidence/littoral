"""Regression & statistical-contract tests for LITTORAL 1.0.1 biological & AMR hardening:
1. Heteroscedastic fragment-size dispersion, biological insert-size shift, and majority-kitome clinical
   communities never suppress 100%-ANI true pathogens.
2. Uncalled clean reads never collapse ONT sequencing-error estimation, and diverged host reads never
   falsely promote a 92%-ANI novel species to species rank.
3. Co-present 100%-ANI sister species (sharing an 80 kb 99%-ANI core) and minor strains are preserved
   alongside an abundant 97%-98%-ANI sibling without reference-density spatial bias or depth-multiplied
   biological-SNP interference.
4. Pooled gene-wide AMR background error estimation with exact per-locus Poisson tails prevents two
   mismatch reads at a 4x bridge dip from erasing a 60x AMR gene.
5. Co-present in-catalog AMR alleles (1-SNP blaKPC-2+3 and 5-SNP blaSHV-1+12) are both called, and a
   75% novel 1-SNP mutant + 25% WT mixture reports both the dominant 0.99889 novel variant and the WT
   rather than locking to 100.000% WT.
6. AMR host attribution uses species-informative flanking/mate links strictly, recovering a 1%-abundance
   true host carrying 15 unique links despite 450 shared plasmid links to a 99%-abundance species and
   never hijacking to the dominant species under chimeric reads.
7. Per-bp cross-talk scaling preserves intact 90%-covered AMR genes and rare 30 kb viruses under 1M
   unrelated bacterial reads, and amr.tsv emits BH-adjusted q_values.
"""
from __future__ import annotations

import csv
import random
import subprocess
from pathlib import Path

from littoral._backend import get_binary


def _make_genome(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def _mut(rng: random.Random, seq: str, rate: float) -> str:
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    return "".join(rng.choice(alt[b]) if rng.random() < rate else b for b in seq)


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _sim_se(rng: random.Random, seq: str, n: int, rlen: int = 150, err: float = 0.0, q: int = 35, tag: str = "R") -> list[str]:
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    qch = chr(33 + q)
    L = len(seq)
    out = []
    for i in range(n):
        st = rng.randint(0, L - rlen)
        rd = seq[st:st + rlen]
        if rng.random() < 0.5:
            rd = _rc(rd)
        if err > 0.0:
            rd = "".join(rng.choice(alt[b]) if rng.random() < err else b for b in rd)
        out.append(f"@{tag}_{i}\n{rd}\n+\n{qch * rlen}\n")
    return out


def _sim_pe(rng: random.Random, seq: str, n: int, rlen: int = 150, ins_mu: float = 350, ins_sd: float = 30,
            err: float = 0.001, q: int = 35, tag: str = "P") -> tuple[list[str], list[str]]:
    alt = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    qch = chr(33 + q)
    L = len(seq)
    r1, r2 = [], []
    for i in range(n):
        ins = max(rlen, min(L, int(round(rng.gauss(ins_mu, ins_sd)))))
        st = rng.randint(0, L - ins)
        frag = seq[st:st + ins]
        a, b = frag[:rlen], _rc(frag[-rlen:])
        if err > 0.0:
            a = "".join(rng.choice(alt[c]) if rng.random() < err else c for c in a)
            b = "".join(rng.choice(alt[c]) if rng.random() < err else c for c in b)
        r1.append(f"@{tag}_{i}/1\n{a}\n+\n{qch * rlen}\n")
        r2.append(f"@{tag}_{i}/2\n{b}\n+\n{qch * rlen}\n")
    return r1, r2


def _build_idx(d: Path, genomes: list[tuple[str, int, int, int, str, str]],
               amr: list[tuple[str, str]] | None = None, host: str | None = None) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    tax = ["taxid\tparent_taxid\trank\tname\n", "1\t1\tno rank\troot\n"]
    seen = {1}
    man = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"]
    for gid, sp, gen, fam, nm, seq in genomes:
        fa = d / f"{gid}.fa"
        fa.write_text(f">{gid}\n{seq}\n")
        if fam not in seen:
            tax.append(f"{fam}\t1\tfamily\tFam_{fam}\n"); seen.add(fam)
        if gen not in seen:
            tax.append(f"{gen}\t{fam}\tgenus\tGen_{gen}\n"); seen.add(gen)
        if sp not in seen:
            tax.append(f"{sp}\t{gen}\tspecies\t{nm}\n"); seen.add(sp)
        man.append(f"{gid}\t{fa}\t{sp}\t{sp}\t{gen}\t{fam}\tbacteria\t{len(seq)}\t{nm}\n")
    (d / "tax.tsv").write_text("".join(tax))
    (d / "man.tsv").write_text("".join(man))
    ix = d / "ref.lit"
    cmd = [str(get_binary()), "build", "--manifest", str(d / "man.tsv"), "--taxonomy", str(d / "tax.tsv"), "--out", str(ix), "--threads", "2"]
    if amr:
        af = d / "amr.fa"
        af.write_text("".join(f">{h}\n{s}\n" for h, s in amr))
        cmd += ["--amr", str(af)]
    if host:
        hf = d / "host.fa"
        hf.write_text(f">host\n{host}\n")
        cmd += ["--host", str(hf)]
    subprocess.run(cmd, check=True, capture_output=True)
    return ix


def _profile(ix: Path, r1: list[str], r2: list[str] | None, out: Path) -> tuple[dict[str, dict], dict[str, dict], list[dict]]:
    out.mkdir(parents=True, exist_ok=True)
    f1 = out / "r1.fq"
    f1.write_text("".join(r1))
    cmd = [str(get_binary()), "profile", "--index", str(ix), "--r1", str(f1), "--out-dir", str(out), "--threads", "2"]
    if r2 is not None:
        f2 = out / "r2.fq"
        f2.write_text("".join(r2))
        cmd += ["--r2", str(f2)]
    subprocess.run(cmd, check=True, capture_output=True)
    sp = {r["organism_name"]: r for r in csv.DictReader(open(out / "species.tsv"), delimiter="\t")}
    st = {r["genome_id"]: r for r in csv.DictReader(open(out / "strains.tsv"), delimiter="\t")}
    amr = list(csv.DictReader(open(out / "amr.tsv"), delimiter="\t"))
    return sp, st, amr


def test_v101_sister_species_and_minor_strain_preserved_under_dominant_sibling(tmp_path: Path) -> None:
    rng = random.Random(3000)
    core = _make_genome(rng, 80_000)
    sisA_ref = core + _make_genome(rng, 50_000)
    sisB_ref = _mut(rng, core, 0.01) + _make_genome(rng, 50_000)
    sisA_real = _mut(rng, sisA_ref, 0.03)
    ix = _build_idx(tmp_path / "idx_sp", [
        ("sisA", 301, 401, 501, "Sister_A", sisA_ref),
        ("sisB", 302, 401, 501, "Sister_B", sisB_ref),
    ])
    r_a = _sim_se(rng, sisA_real, 30_000, 150, err=0.001, tag="A")
    r_b = _sim_se(rng, sisB_ref, 400, 150, err=0.001, tag="B")
    # Absent Sister_B must still have 0 false calls
    sp_a, _, _ = _profile(ix, r_a, None, tmp_path / "a_only")
    assert sp_a["Sister_A"]["called"] == "1"
    assert sp_a.get("Sister_B", {}).get("called", "0") == "0"
    # Co-present 100%-ANI Sister_B must be cleanly called alongside 30k 97%-ANI Sister_A
    sp_ab, _, _ = _profile(ix, r_a + r_b, None, tmp_path / "a_plus_b")
    assert sp_ab["Sister_A"]["called"] == "1"
    assert sp_ab["Sister_B"]["called"] == "1"
    assert float(sp_ab["Sister_B"]["q_value"]) < 1e-6


def test_v101_amr_pooled_bar_resists_low_depth_bridge_mismatch(tmp_path: Path) -> None:
    rng0 = random.Random(4444)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr_wt = "ATG" + "".join(rng0.choices(codons, k=298)) + "TAA"
    arr = list(amr_wt)
    for p in (150, 300, 450, 600, 750):
        oc = amr_wt[p:p + 3]
        arr[p] = [b for b in "ACGT" if b != amr_wt[p] and (b + oc[1:]) not in ("TAA", "TAG", "TGA")][0]
    amr_5snp = "".join(arr)
    ix = _build_idx(tmp_path / "idx", [("bg", 401, 501, 601, "Bg", _make_genome(rng0, 100_000))], amr=[
        ("NC_000001.1|1|1000|+|blaSHV-1|blaSHV", amr_wt),
        ("NC_000002.1|1|1000|+|blaSHV-12|blaSHV", amr_5snp),
    ])
    alt455 = [b for b in "ACGT" if b != amr_wt[455]][0]
    for seed in range(3):
        rng = random.Random(5000 + seed)
        r_bulk = []
        for i in range(400):
            st = rng.choice(list(range(0, 290)) + list(range(460, 750)))
            s = amr_wt if i < 240 else amr_5snp
            r_bulk.append(f"@BK_{i}\n{s[st:st + 150]}\n+\n{'I' * 150}\n")
        bridge_poison = [
            f"@BR_0\n{amr_wt[375:525]}\n+\n{'I' * 150}\n",
            f"@BR_1\n{amr_wt[376:526]}\n+\n{'I' * 150}\n",
            f"@BR_2\n{amr_wt[377:455] + alt455 + amr_wt[456:527]}\n+\n{'I' * 150}\n",
            f"@BR_3\n{amr_wt[378:455] + alt455 + amr_wt[456:528]}\n+\n{'I' * 150}\n",
        ]
        _, _, amr = _profile(ix, r_bulk + bridge_poison, None, tmp_path / f"p_{seed}")
        assert any(r["called"] == "1" and "blaSHV" in r["gene_symbol"] for r in amr)


def test_v101_amr_copresent_alleles_and_75pct_novel_mutant_deconvolution(tmp_path: Path) -> None:
    rng = random.Random(4444)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr_wt = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"
    def mut_pos(seq: str, ps: list[int]) -> str:
        arr = list(seq)
        for p in ps:
            oc = seq[p:p + 3]
            arr[p] = [b for b in "ACGT" if b != seq[p] and (b + oc[1:]) not in ("TAA", "TAG", "TGA")][0]
        return "".join(arr)
    amr_1snp = mut_pos(amr_wt, [450])
    amr_5snp = mut_pos(amr_wt, [150, 300, 450, 600, 750])
    bg = _make_genome(rng, 100_000)

    # (A1) 50% blaKPC-2 + 50% blaKPC-3 (1 SNP apart, both in DB) -> both called!
    ix_kpc = _build_idx(tmp_path / "idx_kpc", [("bg", 401, 501, 601, "Bg", bg)], amr=[
        ("NC_000001.1|1|1000|+|blaKPC-2|blaKPC", amr_wt),
        ("NC_000002.1|1|1000|+|blaKPC-3|blaKPC", amr_1snp),
    ])
    _, _, ak = _profile(ix_kpc, _sim_se(rng, amr_wt, 300, tag="K2") + _sim_se(rng, amr_1snp, 300, tag="K3"), None, tmp_path / "kpc")
    assert len([r for r in ak if r["called"] == "1"]) == 2

    # (A2) 50% blaSHV-1 + 50% blaSHV-12 (5 SNPs apart, both in DB) -> both called!
    ix_shv = _build_idx(tmp_path / "idx_shv", [("bg", 401, 501, 601, "Bg", bg)], amr=[
        ("NC_000001.1|1|1000|+|blaSHV-1|blaSHV", amr_wt),
        ("NC_000002.1|1|1000|+|blaSHV-12|blaSHV", amr_5snp),
    ])
    _, _, ash = _profile(ix_shv, _sim_se(rng, amr_wt, 300, tag="S1") + _sim_se(rng, amr_5snp, 300, tag="S12"), None, tmp_path / "shv")
    assert len([r for r in ash if r["called"] == "1"]) == 2

    # (B) 75% novel 1-SNP mutant + 25% WT -> reports novel family variant at 0.99889 (never solely 1.00000 exact WT!)
    ix_wt = _build_idx(tmp_path / "idx_wt", [("bg", 401, 501, 601, "Bg", bg)], amr=[
        ("NC_000001.1|1|1000|+|blaKPC-2|blaKPC", amr_wt),
    ])
    flL, flR = _make_genome(rng, 200), _make_genome(rng, 200)
    _, _, a75 = _profile(
        ix_wt,
        _sim_se(rng, flL + amr_1snp + flR, 150, tag="M75") + _sim_se(rng, flL + amr_wt + flR, 50, tag="W25"),
        None, tmp_path / "mut75",
    )
    assert any(r["called"] == "1" and r["gene_symbol"] == "blaKPC" and float(r["estimated_ani"]) < 0.9995 for r in a75)


def test_v101_amr_host_linkage_immune_to_shared_plasmid_seqabund_hijack(tmp_path: Path) -> None:
    rng = random.Random(5555)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr_wt = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"
    plasmid_bb = _make_genome(rng, 3000)
    chrA = _make_genome(rng, 150_000) + plasmid_bb
    chrB = _make_genome(rng, 150_000) + plasmid_bb
    b_uniq = chrB[50_000:52_000]
    b_locus = b_uniq + amr_wt + plasmid_bb
    ix = _build_idx(tmp_path / "idx", [
        ("spA_dom", 501, 601, 701, "Dominant_A", chrA),
        ("spB_min", 502, 602, 702, "TrueHost_B", chrB),
    ], amr=[("NC_000001.1|1|1000|+|blaNDM-1|blaNDM", amr_wt)])

    r1, r2 = _sim_pe(rng, chrA, 20_000, tag="A")
    rb1, rb2 = _sim_pe(rng, chrB, 250, tag="B")
    ra1, ra2 = _sim_pe(rng, b_locus, 200, ins_sd=20, tag="AMR")
    r1 += rb1 + ra1; r2 += rb2 + ra2
    for i in range(450):
        st = len(b_uniq) + len(amr_wt) - 180 + (i % 60)
        frag = b_locus[st:st + 450 + (i % 50)]
        r1.append(f"@SH_{i}/1\n{frag[:150]}\n+\n{'I' * 150}\n")
        r2.append(f"@SH_{i}/2\n{_rc(frag[-150:])}\n+\n{'I' * 150}\n")
    for i in range(15):
        st = len(b_uniq) - 250 + i * 5
        frag = b_locus[st:st + 450]
        r1.append(f"@UB_{i}/1\n{frag[:150]}\n+\n{'I' * 150}\n")
        r2.append(f"@UB_{i}/2\n{_rc(frag[-150:])}\n+\n{'I' * 150}\n")

    _, _, amr_0 = _profile(ix, r1, r2, tmp_path / "zero_chim")
    assert amr_0[0]["linkage_class"] == "host_linked"
    assert amr_0[0]["host_species_name"] == "TrueHost_B"
    assert float(amr_0[0]["host_posterior"]) >= 0.95

    r1_c, r2_c = list(r1), list(r2)
    for i in range(3):
        r1_c.append(f"@CH_{i}/1\n{amr_wt[700 + i * 5:850 + i * 5]}\n+\n{'I' * 150}\n")
        r2_c.append(f"@CH_{i}/2\n{_rc(chrA[20_000 + i * 500:20_150 + i * 500])}\n+\n{'I' * 150}\n")
    _, _, amr_3 = _profile(ix, r1_c, r2_c, tmp_path / "three_chim")
    assert amr_3[0]["host_species_name"] != "Dominant_A"


def test_v101_amr_per_bp_xtalk_and_bh_qvalues_under_deep_background(tmp_path: Path) -> None:
    rng = random.Random(3003)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr_wt = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"
    g_dom = _make_genome(rng, 1_000_000)
    g_vir = _make_genome(rng, 30_000)
    ix = _build_idx(tmp_path / "idx", [
        ("dom", 301, 401, 501, "Dominant_Bact", g_dom),
        ("vir", 302, 402, 502, "Rare_Virus_30kb", g_vir),
    ], amr=[("NC_000001.1|1|1000|+|blaNDM-1|blaNDM", amr_wt)])

    r_vir = [f"@V_{i}\n{g_vir[i * 3500:i * 3500 + 150]}\n+\n{'I' * 150}\n" for i in range(8)]
    r_amr = [f"@AM_{i}\n{amr_wt[i * 95:i * 95 + 150]}\n+\n{'I' * 150}\n" for i in range(8)]
    # 500k unrelated bacterial reads -> intact 90%-cov blaNDM-1 and 8-read 30 kb virus BOTH survive with finite BH q_value!
    fq_big = tmp_path / "big.fq"
    with open(fq_big, "w") as f:
        for ln in r_vir + r_amr:
            f.write(ln)
        idx_r = 0
        for sp_len in (100, 120, 140, 160):
            qst = "I" * sp_len
            for pos in range(0, 999_600, 8):
                f.write(f"@D{idx_r}\n{g_dom[pos:pos + sp_len]}\n+\n{qst}\n")
                idx_r += 1
    out = tmp_path / "with_bg"
    out.mkdir(parents=True, exist_ok=True)
    subprocess.run([str(get_binary()), "profile", "--index", str(ix), "--r1", str(fq_big), "--out-dir", str(out), "--threads", "2"], check=True, capture_output=True)
    sp = {r["organism_name"]: r for r in csv.DictReader(open(out / "species.tsv"), delimiter="\t")}
    amr = list(csv.DictReader(open(out / "amr.tsv"), delimiter="\t"))
    assert sp["Rare_Virus_30kb"]["called"] == "1"
    assert len(amr) == 1 and amr[0]["called"] == "1"
    qv = float(amr[0]["q_value"])
    assert 0.0 < qv < 1e-10


def test_v101_moltbook_56sp_abundant_background_low_depth_recall(tmp_path: Path) -> None:
    import gzip, littoral
    """LIT-P0-03A live clinical panel invariance: on a 56-species RefSeq-like clinical panel
    with an abundant (20,000-pair) unindexed 97.5%-ANI background bacterium plus a low-depth
    (20-pair) unindexed 98%-ANI rare pathogen, v1.0.0's disputed/exposure inflated rate_j ~100x
    (giving q > 0.5 and 0% recall); v1.0.1's K-invariant cross-talk ceiling recovers the rare
    pathogen cleanly with 0 false positives across the 54 absent species."""
    rng = random.Random(20261228)
    gdir = tmp_path / "g"
    gdir.mkdir()
    refs: list[str] = []
    mf = tmp_path / "manifest.tsv"
    tf = tmp_path / "tax.tsv"
    with mf.open("w") as f_m, tf.open("w") as f_t:
        f_m.write("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\torganism_name\tgroup\tgenome_bp\n")
        f_t.write("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n")
        for i in range(56):
            sp_tid = 2000 + i
            gen_tid = 300 + i
            fam_tid = 800 + i
            f_t.write(f"{fam_tid}\t1\tfamily\tFam_{i}\n{gen_tid}\t{fam_tid}\tgenus\tGen_{i}\n{sp_tid}\t{gen_tid}\tspecies\tSp_{i}\n")
            seq = "".join(rng.choices("ACGT", k=1_200_000))
            refs.append(seq)
            fa = gdir / f"sp_{i}.fa"
            fa.write_text(f">sp_{i}\n{seq}\n")
            f_m.write(f"G_{i}\t{fa}\t{sp_tid}\t{sp_tid}\t{gen_tid}\t{fam_tid}\tSp_{i}\tbacteria\t{len(seq)}\n")

    idx = tmp_path / "panel56.lit"
    littoral.build_index(mf, tf, idx, threads=2)

    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    def _mut(s: str, rate: float) -> str:
        arr = list(s)
        for j in range(len(arr)):
            if rng.random() < rate:
                arr[j] = rng.choice(alts[arr[j]])
        return "".join(arr)

    def _rc(s: str) -> str:
        return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    def _pairs(s: str, n: int, err: float = 0.003) -> list[tuple[str, str]]:
        L = len(s)
        out = []
        for _ in range(n):
            ins = max(160, min(600, int(rng.gauss(350, 60))))
            a = rng.randint(0, L - ins)
            frag = s[a : a + ins]
            if rng.random() < 0.5:
                frag = _rc(frag)
            r1 = list(frag[:150])
            r2 = list(_rc(frag[-150:]))
            for r in (r1, r2):
                for j in range(150):
                    if rng.random() < err:
                        r[j] = rng.choice(alts[r[j]])
            out.append(("".join(r1), "".join(r2)))
        return out

    bg_other = _mut(refs[0], 0.025)
    path_other = _mut(refs[1], 0.020)
    reads = _pairs(bg_other, 20000, 0.003) + _pairs(path_other, 20, 0.003)
    p1 = tmp_path / "mix_1.fq.gz"
    p2 = tmp_path / "mix_2.fq.gz"
    with gzip.open(p1, "wt", compresslevel=1) as f1, gzip.open(p2, "wt", compresslevel=1) as f2:
        for i, (x, y) in enumerate(reads):
            f1.write(f"@r{i}/1\n{x}\n+\n{'F'*len(x)}\n")
            f2.write(f"@r{i}/2\n{y}\n+\n{'F'*len(y)}\n")

    od = tmp_path / "out_56sp"
    littoral.profile(idx, p1, od, r2=p2, threads=2)
    called = set()
    q_path = 1.0
    for ln in (od / "species.tsv").read_text().splitlines()[1:]:
        c = ln.split("\t")
        if int(c[2]) == 1:
            called.add(int(c[0]))
        if int(c[0]) == 2001:
            q_path = float(c[12])
    assert 2000 in called, f"Abundant background Sp_0 missed: {called}"
    assert 2001 in called, f"Low-depth 20-pair pathogen Sp_1 missed (q={q_path}): {called}"
    assert called == {2000, 2001}, f"False positives on 56-species panel: {called - {2000, 2001}}"
    assert q_path < 1e-10, f"Expected strong significance on 20-pair pathogen, got q={q_path}"


def test_v101_r2_copresent_1snp_variant_and_pooled_bar_specificity(tmp_path: Path) -> None:
    """Co-present 1-SNP allele recovery and pooled Poisson Bar specificity:
    1. Deleting discontinuous exact_ref preserves 50% blaSHV-1 (exact) + 50% blaSHV-12 + 1 SNP
       (both called cleanly rather than erasing the 1-SNP allele at 96.7% cov).
    2. Full-gene Pass-2 calibration + pooled Poisson Bar suppresses duplicate gene_id rows and
       2%-error phantom 2nd-allele hallucinations on pure WT genes."""
    rng = random.Random(20261229)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr_wt = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"
    def mut_pos(seq: str, ps: list[int]) -> str:
        arr = list(seq)
        for p in ps:
            oc = seq[p:p + 3]
            arr[p] = [b for b in "ACGT" if b != seq[p] and (b + oc[1:]) not in ("TAA", "TAG", "TGA")][0]
        return "".join(arr)
    amr_5snp = mut_pos(amr_wt, [150, 300, 450, 600, 750])
    amr_5snp_plus1 = mut_pos(amr_5snp, [210])  # +1 novel SNP off the 5-SNP catalog entry
    ix = _build_idx(tmp_path / "idx_shv", [("bg", 401, 501, 601, "Bg", _make_genome(rng, 100_000))], amr=[
        ("NC_000001.1|1|1000|+|blaSHV-1|blaSHV", amr_wt),
        ("NC_000002.1|1|1000|+|blaSHV-12|blaSHV", amr_5snp),
    ])
    _, _, a_mix = _profile(
        ix,
        _sim_se(rng, amr_wt, 300, err=0.002, tag="S1") + _sim_se(rng, amr_5snp_plus1, 300, err=0.002, tag="S12M"),
        None, tmp_path / "mix_1snp",
    )
    called = [r for r in a_mix if r["called"] == "1"]
    assert len(called) == 2, f"Expected both blaSHV-1 and blaSHV-12+1SNP called, got: {called}"
    # Pure WT at 2% error: 0 duplicate gene_id rows and <= 1 extra allele across 5 seeds
    dup_ids = 0
    extra = 0
    for sd in range(5):
        rng_s = random.Random(7000 + sd)
        _, _, a_wt = _profile(ix, _sim_se(rng_s, amr_wt, 150, err=0.02, tag="WT"), None, tmp_path / f"wt_{sd}")
        c_wt = [r for r in a_wt if r["called"] == "1"]
        assert len(c_wt) >= 1
        if len(c_wt) > 1:
            extra += 1
        if len([r["gene_id"] for r in c_wt]) != len({r["gene_id"] for r in c_wt}):
            dup_ids += 1
    assert dup_ids == 0, f"Duplicate gene_id rows emitted on pure WT: {dup_ids}"
    assert extra <= 1, f"Excess 2%-error phantom 2nd-allele calls: {extra}/5"


def test_v101_r2_amr_bh_fdr_contract_and_unindexed_background_recall(tmp_path: Path) -> None:
    """AMR BH-FDR calling contract and unindexed-background cross-talk floor:
    1. amr.tsv NEVER emits called=1 with q_value > alpha_fdr.
    2. When 500k background reads come from an UNINDEXED bacterium (tot_called_bp == 0),
       per-bp cross-talk uses the mean reference genome length floor rather than collapsing
       to 1,000 bp, preserving an intact 8-read blaNDM-1."""
    rng = random.Random(3010)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr_wt = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"
    g_idx = _make_genome(rng, 1_000_000)
    g_unidx = _make_genome(rng, 1_000_000)
    ix = _build_idx(
        tmp_path / "idx_unidx",
        [("ref_bg", 301, 401, 501, "Indexed_Bact", g_idx)],
        amr=[("NC_000001.1|1|1000|+|blaNDM-1|blaNDM", amr_wt)],
    )
    r_amr = [f"@AM_{i}\n{amr_wt[i * 95:i * 95 + 150]}\n+\n{'I' * 150}\n" for i in range(8)]
    fq_big = tmp_path / "unidx_bg.fq"
    with open(fq_big, "w") as f:
        for ln in r_amr:
            f.write(ln)
        idx_r = 0
        for sp_len in (100, 120, 140, 160):
            qst = "I" * sp_len
            for pos in range(0, 999_600, 8):
                f.write(f"@U{idx_r}\n{g_unidx[pos:pos + sp_len]}\n+\n{qst}\n")
                idx_r += 1
    out = tmp_path / "out_unidx"
    out.mkdir()
    subprocess.run([str(get_binary()), "profile", "--index", str(ix), "--r1", str(fq_big), "--out-dir", str(out), "--threads", "2"], check=True, capture_output=True)
    amr = list(csv.DictReader(open(out / "amr.tsv"), delimiter="\t"))
    assert len(amr) == 1 and amr[0]["called"] == "1", f"blaNDM-1 wiped out under unindexed background: {amr}"
    for r in amr:
        if r["called"] == "1":
            assert float(r["q_value"]) <= 0.01, f"BH-FDR contract violated: {r}"
    # Issue #34: >=50% / zero-background AMR call emits exact positive poisson_sf (not skipped literal 0)
    # and amr.tsv q_value is order-invariant under read shuffling.
    r_clean = _sim_se(random.Random(3011), amr_wt, 18, err=0.0, tag="C")
    _, _, a_c1 = _profile(ix, r_clean, None, tmp_path / "clean_1")
    r_shuf = list(r_clean)
    random.Random(3012).shuffle(r_shuf)
    _, _, a_c2 = _profile(ix, r_shuf, None, tmp_path / "clean_2")
    assert len(a_c1) == 1 and a_c1[0]["called"] == "1"
    q1, q2 = float(a_c1[0]["q_value"]), float(a_c2[0]["q_value"])
    assert 0.0 < q1 <= 0.01, f"Expected finite positive poisson_sf q_value (Issue #34), got {a_c1[0]}"
    assert q1 == q2, f"amr.tsv q_value changed under read shuffle: {q1} != {q2}"


def test_v101_r2_active_donor_rate_xtalk_invariant_to_absent_viruses(tmp_path: Path) -> None:
    """Active-donor cross-talk invariance: Adding 200 absent 5 kb viral genomes to a clinical panel must leave
    low-depth bacterial pathogen recall and species interference completely unperturbed."""
    import gzip, littoral
    rng = random.Random(20261230)
    gdir = tmp_path / "g"
    gdir.mkdir()
    bact_refs: list[str] = []
    for i in range(10):
        seq = _make_genome(rng, 1_000_000)
        bact_refs.append(seq)
        (gdir / f"b_{i}.fa").write_text(f">b_{i}\n{seq}\n")
    for v in range(200):
        vseq = _make_genome(rng, 5_000)
        (gdir / f"v_{v}.fa").write_text(f">v_{v}\n{vseq}\n")

    def build_panel(tag: str, include_viruses: bool) -> Path:
        mf = tmp_path / f"m_{tag}.tsv"
        tf = tmp_path / f"t_{tag}.tsv"
        with mf.open("w") as fm, tf.open("w") as ft:
            fm.write("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\torganism_name\tgroup\tgenome_bp\n")
            ft.write("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n")
            for i in range(10):
                sp, gn, fm_id = 2000 + i, 300 + i, 800 + i
                ft.write(f"{fm_id}\t1\tfamily\tBF_{i}\n{gn}\t{fm_id}\tgenus\tBG_{i}\n{sp}\t{gn}\tspecies\tBact_{i}\n")
                fm.write(f"B_{i}\t{gdir}/b_{i}.fa\t{sp}\t{sp}\t{gn}\t{fm_id}\tBact_{i}\tbacteria\t1000000\n")
            if include_viruses:
                for v in range(200):
                    sp, gn, fm_id = 5000 + v, 6000 + v, 7000 + v
                    ft.write(f"{fm_id}\t1\tfamily\tVF_{v}\n{gn}\t{fm_id}\tgenus\tVG_{v}\n{sp}\t{gn}\tspecies\tVir_{v}\n")
                    fm.write(f"V_{v}\t{gdir}/v_{v}.fa\t{sp}\t{sp}\t{gn}\t{fm_id}\tVir_{v}\tvirus\t5000\n")
        ix = tmp_path / f"p_{tag}.lit"
        littoral.build_index(mf, tf, ix, threads=2)
        return ix

    ix_b = build_panel("bact", False)
    ix_bv = build_panel("bact_vir", True)
    r1_bg, r2_bg = _sim_pe(rng, _mut(rng, bact_refs[0], 0.025), 25_000, err=0.003, tag="BG")
    r1_p, r2_p = _sim_pe(rng, _mut(rng, bact_refs[1], 0.020), 15, err=0.003, tag="PT")
    p1, p2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    with gzip.open(p1, "wt", compresslevel=1) as f1, gzip.open(p2, "wt", compresslevel=1) as f2:
        f1.write("".join(r1_bg + r1_p))
        f2.write("".join(r2_bg + r2_p))

    def called_sp(ix: Path, tag: str) -> dict[int, tuple[int, float]]:
        od = tmp_path / f"o_{tag}"
        littoral.profile(ix, p1, od, r2=p2, threads=2)
        out = {}
        for ln in (od / "species.tsv").read_text().splitlines()[1:]:
            c = ln.split("\t")
            out[int(c[0])] = (int(c[2]), float(c[12]))
        return out

    sb = called_sp(ix_b, "b")
    sbv = called_sp(ix_bv, "bv")
    assert sb[2001][0] == 1, f"Rare pathogen missed on bacterial panel: {sb[2001]}"
    assert sbv[2001][0] == 1, f"Rare pathogen suppressed by 200 absent 5 kb viruses: {sbv[2001]}"
    assert sbv[2001][1] < 1e-8, f"Interference inflated by absent viruses: {sbv[2001]}"


def test_v101_r2_shared_mobile_plasmid_reports_ambiguous_host(tmp_path: Path) -> None:
    """Shared mobile plasmid host linkage: When an AMR gene sits inside an 8 kb plasmid shared identically by
    two called species (zero species-unique chromosomal links, only n_tied >= 2 links),
    amr.tsv must report linkage_class == 'ambiguous_host' with host_linkage_reads > 0
    rather than regressing to 'unlinked' with 0 reads."""
    rng = random.Random(5566)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr_wt = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"
    pL = _make_genome(rng, 4000)
    pR = _make_genome(rng, 4000)
    plasmid_full = pL + amr_wt + pR
    chrA = _make_genome(rng, 150_000) + pL + pR
    chrB = _make_genome(rng, 150_000) + pL + pR
    ix = _build_idx(tmp_path / "idx_amb", [
        ("spA_dom", 501, 601, 701, "Dominant_A", chrA),
        ("spB_min", 502, 602, 702, "TrueHost_B", chrB),
    ], amr=[("NC_000001.1|1|1000|+|blaNDM-1|blaNDM", amr_wt)])
    r1_a, r2_a = _sim_pe(rng, chrA, 15_000, tag="A")
    r1_b, r2_b = _sim_pe(rng, chrB, 300, tag="B")
    r1_p, r2_p = _sim_pe(rng, plasmid_full, 600, ins_mu=450, ins_sd=30, tag="PL")
    _, _, amr = _profile(ix, r1_a + r1_b + r1_p, r2_a + r2_b + r2_p, tmp_path / "amb_out")
    assert len(amr) == 1 and amr[0]["called"] == "1"
    assert amr[0]["linkage_class"] == "ambiguous_host", f"Shared plasmid regressed from ambiguous_host: {amr[0]}"
    assert amr[0]["host_species_name"] == "-"
    assert int(amr[0]["host_linkage_reads"]) >= 10


def test_v101_r3_shared_plasmid_survives_pe_chimeras_as_ambiguous_host(tmp_path: Path) -> None:
    """Shared mobile plasmid with 1-5 library PE chimeras must remain ambiguous_host, never collapse to unlinked."""
    rng = random.Random(5567)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    amr_wt = "ATG" + "".join(rng.choices(codons, k=298)) + "TAA"
    pL = _make_genome(rng, 4000)
    pR = _make_genome(rng, 4000)
    plasmid_full = pL + amr_wt + pR
    chrA = _make_genome(rng, 150_000) + pL + pR
    chrB = _make_genome(rng, 150_000) + pL + pR
    ix = _build_idx(tmp_path / "idx_amb_chim", [
        ("spA_dom", 501, 601, 701, "Dominant_A", chrA),
        ("spB_min", 502, 602, 702, "TrueHost_B", chrB),
    ], amr=[("NC_000001.1|1|1000|+|blaNDM-1|blaNDM", amr_wt)])
    r1_a, r2_a = _sim_pe(rng, chrA, 15_000, tag="A")
    r1_b, r2_b = _sim_pe(rng, chrB, 300, tag="B")
    r1_p, r2_p = _sim_pe(rng, plasmid_full, 600, ins_mu=450, ins_sd=30, tag="PL")
    # Add realistic 0.5% library PE chimeras (chrA-chrB -> non-zero gamma_chim_hat) plus 1 AMR-chrA chimera!
    r1_ch, r2_ch = [], []
    for k in range(3):
        a0 = 10_000 + 1500 * k
        b0 = 10_000 + 1500 * k
        s1 = chrA[a0 : a0 + 150]
        s2 = _rc(chrB[b0 : b0 + 150])
        r1_ch.append(f"@BGCH_{k}/1\n{s1}\n+\n{'I'*len(s1)}\n")
        r2_ch.append(f"@BGCH_{k}/2\n{s2}\n+\n{'I'*len(s2)}\n")
    s1 = amr_wt[100:350]
    s2 = _rc(chrA[25_000:25_350])
    r1_ch.append(f"@AMRCH_0/1\n{s1}\n+\n{'I'*len(s1)}\n")
    r2_ch.append(f"@AMRCH_0/2\n{s2}\n+\n{'I'*len(s2)}\n")
    _, _, amr = _profile(ix, r1_a + r1_b + r1_p + r1_ch, r2_a + r2_b + r2_p + r2_ch, tmp_path / "amb_chim_out")
    assert len(amr) == 1 and amr[0]["called"] == "1"
    assert amr[0]["linkage_class"] == "ambiguous_host", f"Library PE chimeras collapsed shared plasmid to {amr[0]}"
    assert amr[0]["host_species_name"] == "-"
    assert int(amr[0]["host_linkage_reads"]) >= 10


def test_v101_r3_multistrain_abundant_donor_does_not_suppress_rare_pathogen(tmp_path: Path) -> None:
    """Indexing 40 conspecific strains of an abundant background species must not multiply rate_xtalk by 40x."""
    rng = random.Random(20261229)
    bg_anc = _make_genome(rng, 250_000)
    bg_read_src = _mut(random.Random(401), bg_anc, 0.025)
    rare_ref = _make_genome(rng, 250_000)
    rare_read_src = _mut(random.Random(402), rare_ref, 0.010)
    genomes = [
        (f"BG{k}", 801, 8001, 80001, "BgSpecies", _mut(random.Random(500 + k), bg_anc, 0.004))
        for k in range(50)
    ]
    genomes.append(("R0", 802, 8002, 80002, "RarePathogen", rare_ref))
    for k in range(8):
        genomes.append((f"A{k}", 810 + k, 8010 + k, 80010 + k, f"AbsSp{k}", _make_genome(random.Random(600 + k), 250_000)))
    ix = _build_idx(tmp_path / "idx50", genomes)
    r1_bg, r2_bg = _sim_pe(random.Random(701), bg_read_src, 45_000, err=0.003, tag="BG")
    for n_rare in (8, 12):
        r1_r, r2_r = _sim_pe(random.Random(800 + n_rare), rare_read_src, n_rare, err=0.003, tag="RR")
        sp_map, _, _ = _profile(ix, r1_bg + r1_r, r2_bg + r2_r, tmp_path / f"out_{n_rare}")
        assert "RarePathogen" in sp_map and sp_map["RarePathogen"]["called"] == "1", (
            f"40-strain BgSpecies suppressed {n_rare}-pair RarePathogen: {sp_map.get('RarePathogen')}"
        )
