"""Behavioral tests for long-read stick-length spatial renewal scaling and multi-species AMR host-attribution sign-test calibration."""
from __future__ import annotations

import csv
import os
import random
import subprocess
from pathlib import Path

from littoral._backend import get_binary


def _rc(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def _make_cds(n_codons: int, rng: random.Random) -> str:
    stops = {"TAA", "TAG", "TGA"}
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if (a + b + c) not in stops]
    return "ATG" + "".join(rng.choice(sense) for _ in range(n_codons - 2)) + "TAA"


def test_longread_multicopy_operon_chromosome_and_bystander_rejection(tmp_path: Path) -> None:
    """A 4.8-Mb bacterial chromosome carrying an uncollapsed multicopy 32-kb locus sequenced with
    14-kb long reads is called cleanly under stick-length spatial renewal while a hotspot-only
    absent bystander genome is rejected."""
    rng = random.Random(20261228)
    bin_p = os.environ.get("LITTORAL_BIN") or str(get_binary())
    env = dict(os.environ, LD_LIBRARY_PATH=os.path.dirname(bin_p))

    L_big = 4_800_000
    L_dom = 600_000
    g_big = "".join(rng.choices("ACGT", k=L_big))
    g_bys = "".join(rng.choices("ACGT", k=2_000_000))
    g_dom = "".join(rng.choices("ACGT", k=L_dom))
    bg_seqs = ["".join(rng.choices("ACGT", k=200_000)) for _ in range(12)]

    (tmp_path / "big.fa").write_text(f">big\n{g_big}\n")
    (tmp_path / "bys.fa").write_text(f">bys\n{g_bys}\n")
    (tmp_path / "dom.fa").write_text(f">dom\n{g_dom}\n")
    for i, sq in enumerate(bg_seqs):
        (tmp_path / f"bg{i}.fa").write_text(f">bg{i}\n{sq}\n")

    tax_lines = [
        "taxid\tparent_taxid\trank\tname",
        "1\t1\tno rank\troot",
        "2\t1\tsuperkingdom\tBacteria",
        "10\t2\tfamily\tFamBig", "100\t10\tgenus\tGenBig", "1001\t100\tspecies\tPseudomonas test_lr",
        "30\t2\tfamily\tFamBys", "300\t30\tgenus\tGenBys", "3001\t300\tspecies\tBystander hotspot_only",
        "20\t2\tfamily\tFamDom", "200\t20\tgenus\tGenDom", "2001\t200\tspecies\tListeria test_lr",
    ]
    man_lines = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"GBIG\t{tmp_path/'big.fa'}\t1001\t1001\t100\t10\tbacteria\t{L_big}\tPseudomonas test_lr",
        f"GBYS\t{tmp_path/'bys.fa'}\t3001\t3001\t300\t30\tbacteria\t{len(g_bys)}\tBystander hotspot_only",
        f"GDOM\t{tmp_path/'dom.fa'}\t2001\t2001\t200\t20\tbacteria\t{L_dom}\tListeria test_lr",
    ]
    for i, sq in enumerate(bg_seqs):
        tid = 80000 + i * 10
        tax_lines += [f"{tid}\t2\tfamily\tFB{i}", f"{tid+1}\t{tid}\tgenus\tGB{i}", f"{tid+2}\t{tid+1}\tspecies\tSB{i}"]
        man_lines.append(f"GB{i}\t{tmp_path/f'bg{i}.fa'}\t{tid+2}\t{tid+2}\t{tid+1}\t{tid}\tbacteria\t{len(sq)}\tSB{i}")

    (tmp_path / "tax.tsv").write_text("\n".join(tax_lines) + "\n")
    (tmp_path / "man.tsv").write_text("\n".join(man_lines) + "\n")
    idx_p = tmp_path / "lr_sp.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
         "--out", str(idx_p), "--threads", "2"],
        env=env, check=True,
    )

    fq = tmp_path / "lr.fq"
    lines = []
    for i in range(136):
        pos = rng.randint(0, L_big - 14_500)
        s = g_big[pos : pos + 14_000]
        if i % 2:
            s = _rc(s)
        lines.append(f"@big_{i}\n{s}\n+\n{'I'*len(s)}\n")
    for i in range(60):
        pos = 2_000_000 + rng.randint(0, 20_000)
        s = g_big[pos : pos + 12_000]
        if i % 2:
            s = _rc(s)
        lines.append(f"@op_{i}\n{s}\n+\n{'I'*len(s)}\n")
    for i in range(25):
        pos = 1_000_000 + rng.randint(0, 4_000)
        s = g_bys[pos : pos + 12_000]
        if i % 2:
            s = _rc(s)
        lines.append(f"@bys_{i}\n{s}\n+\n{'I'*len(s)}\n")
    for i in range(350):
        pos = rng.randint(0, L_dom - 14_500)
        s = g_dom[pos : pos + 14_000]
        if i % 2:
            s = _rc(s)
        lines.append(f"@dom_{i}\n{s}\n+\n{'I'*len(s)}\n")
    fq.write_text("".join(lines))

    od = tmp_path / "out_lr"
    subprocess.run(
        [bin_p, "profile", "--index", str(idx_p), "--r1", str(fq), "--out-dir", str(od),
         "--threads", "2", "--index-mode", "stream"],
        env=env, check=True,
    )
    called = {int(r["species_taxid"]) for r in csv.DictReader((od / "species.tsv").open(), delimiter="\t") if int(r["called"]) == 1}
    assert 3001 not in called, f"Hotspot-only bystander 3001 must NOT be called: {called}"
    assert called == {1001, 2001}, f"Expected present long-read species {{1001, 2001}} called, got {called}"


def test_species_codon_aa_identity_calls_8967_pct_homolog_and_rejects_82_pct_paralog(tmp_path: Path) -> None:
    """Uncurated AMR family threshold equals exact 61-codon Jukes-Cantor expectation at SPECIES_ANI_CUTOFF (0.895932):
    calls a 269/300 (89.667% AA) homolog while rejecting a 246/300 (82.0% AA) distant paralog."""
    rng = random.Random(20261228)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    # Pick codons starting with GCT (Ala) vs GAT (Asp) at mutated sites so 1-nt transversion guarantees AA change!
    ref_codons = ["ATG"] + ["GCT" if (i % 6 == 2) else rng.choice(codons) for i in range(1, 299)] + ["TAA"]
    mut_897 = list(ref_codons)
    mut_820 = list(ref_codons)
    ala_idx = [i for i in range(1, 299) if ref_codons[i] == "GCT"]
    assert len(ala_idx) >= 49
    # Space 31 non-synonymous SNPs >= 18 bp apart so 15-mer syncmers between SNPs remain intact:
    # 300 total AA (incl. stop? E.aa excludes terminal stop -> 299 AA: 268/299 = 0.896321 > 0.895932 and < 0.9000!)
    # Check both 299 and 300: 269/300 = 0.896667, 268/299 = 0.896321 — BOTH sit strictly inside (0.895932, 0.9000)!
    for k in range(31):
        mut_897[ala_idx[k]] = "GAT"
    for k in range(49):
        mut_820[ala_idx[k]] = "GAT"
    seq_ref = "".join(ref_codons)
    seq_897 = "".join(mut_897)
    seq_820 = "".join(mut_820)

    bg = "".join(rng.choices("ACGT", k=80_000))
    (tmp_path / "bg.fa").write_text(f">bg\n{bg}\n")
    (tmp_path / "amr.fa").write_text(
        f">custom_homolog_1|custom_hom_fam|AMR\n{seq_ref}\n"
    )
    (tmp_path / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n10\t1\tgenus\tG1\n101\t10\tspecies\tBg\n")
    (tmp_path / "man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"bg\t{tmp_path/'bg.fa'}\t101\t101\t10\t1\tbacteria\t{len(bg)}\tBg\n"
    )
    bin_p = os.environ.get("LITTORAL_BIN") or str(get_binary())
    ix = tmp_path / "hom.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
                    "--amr", str(tmp_path / "amr.fa"), "--out", str(ix), "--threads", "2"], check=True)

    fl_l = "".join(rng.choices("ACGT", k=180))
    fl_r = "".join(rng.choices("ACGT", k=180))
    for tag, cand_seq, expect_called in [("hom896", seq_897, True), ("par820", seq_820, False)]:
        full_mol = fl_l + cand_seq + fl_r
        fq = tmp_path / f"{tag}.fq"
        rds = [f"@b{i}\n{bg[(i*600)%(len(bg)-150):(i*600)%(len(bg)-150)+150]}\n+\n{'I'*150}\n" for i in range(120)]
        for off in range(0, len(full_mol) - 150, 8):
            rds.append(f"@m{off}\n{full_mol[off:off+150]}\n+\n{'I'*150}\n")
        fq.write_text("".join(rds))
        od = tmp_path / f"out_{tag}"
        subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--threads", "2"], check=True)
        called_amr = [r for r in csv.DictReader((od / "amr.tsv").open(), delimiter="\t") if r["called"] == "1"]
        if expect_called:
            assert len(called_amr) == 1, f"Expected 89.6% AA homolog called via species_codon_aa_identity, got {called_amr}"
        else:
            assert len(called_amr) == 0, f"Expected 82% AA distant paralog rejected, got {called_amr}"
