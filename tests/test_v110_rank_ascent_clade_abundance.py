"""Behavioral test for copy-first unrepresented-clade representative abundance in rank ascent."""
from __future__ import annotations

import csv
import os
import random
import subprocess
from pathlib import Path

from littoral._backend import get_binary


def _rc(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def _mutate(seq: str, rate: float, rng: random.Random) -> str:
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    out = list(seq)
    for idx in range(len(out)):
        if rng.random() < rate:
            out[idx] = rng.choice(alts[out[idx]])
    return "".join(out)


def test_dominant_unrepresented_congener_abundance_not_masked_by_minor_closer_relative(tmp_path: Path) -> None:
    """When a genus contains:
      - G_called (99.8% ANI, present at 10x depth, called at species rank),
      - G_minor_rel (indexed relative hit at ~93.5% ANI by a 6x minor unrepresented sister), and
      - G_dom_rel   (indexed relative hit at ~90.5% ANI by an 80x dominant unrepresented sister),
    genus/family taxonomic abundance in taxonomy.tsv must retain the 80x dominant unrepresented
    clade (~80%+ of sample copies, vs ~20% for a distant outgroup species G_out at 20x) rather than
    selecting G_minor_rel by rank_margin alone (6x <= 10x called copies -> zeroed out -> ~33% share!)."""
    rng = random.Random(20261227)
    bin_p = os.environ.get("LITTORAL_BIN") or str(get_binary())
    env = dict(os.environ, LD_LIBRARY_PATH=os.path.dirname(bin_p))

    L = 240_000
    g_called = "".join(rng.choices("ACGT", k=L))
    g_minor_ref = "".join(rng.choices("ACGT", k=L))
    g_dom_ref = "".join(rng.choices("ACGT", k=L))
    g_out = "".join(rng.choices("ACGT", k=L))
    bg_seqs = ["".join(rng.choices("ACGT", k=200_000)) for _ in range(16)]

    for nm, sq in [("g_called.fa", g_called), ("g_minor.fa", g_minor_ref), ("g_dom.fa", g_dom_ref), ("g_out.fa", g_out)]:
        (tmp_path / nm).write_text(f">{nm}\n{sq}\n")
    for i, sq in enumerate(bg_seqs):
        (tmp_path / f"bg{i}.fa").write_text(f">bg{i}\n{sq}\n")

    tax_lines = [
        "taxid\tparent_taxid\trank\tname",
        "1\t1\tno rank\troot",
        "2\t1\tsuperkingdom\tBacteria",
        "10\t2\tfamily\tTargetaceae",
        "100\t10\tgenus\tTargetus",
        "1001\t100\tspecies\tTargetus called",
        "1002\t100\tspecies\tTargetus minor_ref",
        "1003\t100\tspecies\tTargetus dom_ref",
        "20\t2\tfamily\tOutaceae",
        "200\t20\tgenus\tOutus",
        "2001\t200\tspecies\tOutus control",
    ]
    man_lines = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"GC\t{tmp_path/'g_called.fa'}\t1001\t1001\t100\t10\tbacteria\t{L}\tTargetus called",
        f"GM\t{tmp_path/'g_minor.fa'}\t1002\t1002\t100\t10\tbacteria\t{L}\tTargetus minor_ref",
        f"GD\t{tmp_path/'g_dom.fa'}\t1003\t1003\t100\t10\tbacteria\t{L}\tTargetus dom_ref",
        f"GO\t{tmp_path/'g_out.fa'}\t2001\t2001\t200\t20\tbacteria\t{L}\tOutus control",
    ]
    for i, sq in enumerate(bg_seqs):
        tid = 70000 + i * 10
        tax_lines += [f"{tid}\t2\tfamily\tFB{i}", f"{tid+1}\t{tid}\tgenus\tGB{i}", f"{tid+2}\t{tid+1}\tspecies\tSB{i}"]
        man_lines.append(f"GB{i}\t{tmp_path/f'bg{i}.fa'}\t{tid+2}\t{tid+2}\t{tid+1}\t{tid}\tbacteria\t{len(sq)}\tSB{i}")

    tax = tmp_path / "taxonomy.tsv"
    tax.write_text("\n".join(tax_lines) + "\n")
    man = tmp_path / "genomes.tsv"
    man.write_text("\n".join(man_lines) + "\n")

    idx_p = tmp_path / "clade.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(idx_p), "--threads", "2"],
        env=env, check=True,
    )

    q_called = _mutate(g_called, 0.002, rng)     # 99.8% ANI -> called species (10x)
    q_minor  = _mutate(g_minor_ref, 0.065, rng)  # 93.5% ANI -> uncalled genus ascent (6x <= 10x, higher rank_margin!)
    q_dom    = _mutate(g_dom_ref, 0.095, rng)    # 90.5% ANI -> uncalled genus ascent (80x >> 10x, lower rank_margin!)
    q_out    = _mutate(g_out, 0.002, rng)        # 99.8% ANI -> called outgroup species (20x)

    r1_lines, r2_lines = [], []
    rid = 0
    for sq, depth in [(q_called, 10), (q_minor, 6), (q_dom, 80), (q_out, 20)]:
        n_pairs = (L * depth) // 300
        for _ in range(n_pairs):
            pos = rng.randint(0, L - 360)
            frag = sq[pos : pos + 350]
            s1, s2 = frag[:150], _rc(frag[-150:])
            if rng.random() < 0.5:
                s1, s2 = s2, s1
            r1_lines.append(f"@r{rid}/1\n{s1}\n+\n{'I'*150}\n")
            r2_lines.append(f"@r{rid}/2\n{s2}\n+\n{'I'*150}\n")
            rid += 1

    f1, f2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    f1.write_text("".join(r1_lines))
    f2.write_text("".join(r2_lines))
    od = tmp_path / "out"
    subprocess.run(
        [bin_p, "profile", "--index", str(idx_p), "--r1", str(f1), "--r2", str(f2),
         "--out-dir", str(od), "--threads", "2", "--index-mode", "stream"],
        env=env, check=True,
    )

    fam_tax_ab = {}
    with (od / "taxonomy.tsv").open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["rank"] == "family" and int(row["called"]) == 1:
                fam_tax_ab[int(row["taxid"])] = float(row["taxonomic_abundance"])

    assert 10 in fam_tax_ab and 20 in fam_tax_ab, fam_tax_ab
    assert fam_tax_ab[10] >= 0.72, f"Dominant unrepresented congener masked by minor closer relative: {fam_tax_ab}"
