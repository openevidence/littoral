"""Functional, null-calibration, and partition-invariance tests for library-scaled Karlin-Altschul AMR recruitment."""
from __future__ import annotations

import csv
import os
import random
import subprocess
from pathlib import Path

from littoral._backend import get_binary


def _rc(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def _make_orf(codons: int, rng: random.Random) -> str:
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if (a + b + c) not in ("TAA", "TAG", "TGA")]
    return "ATG" + "".join(rng.choice(sense) for _ in range(codons - 2)) + "TAA"


def test_short_overlap_amr_called_on_compact_catalog_with_zero_null_fps(tmp_path: Path) -> None:
    rng = random.Random(20261231)
    bin_p = str(get_binary())
    env = dict(os.environ, LD_LIBRARY_PATH=os.path.dirname(bin_p))

    host_seq = "".join(rng.choices("ACGT", k=120000))
    amr_orf = _make_orf(300, rng)  # 900 bp custom AMR coding gene

    host_fa = tmp_path / "host.fa"
    host_fa.write_text(f">h1\n{host_seq}\n")
    amr_fa = tmp_path / "custom_amr.fa"
    amr_fa.write_text(f">CUSTOM_TETX|NODE_TETX|TETX_FAM\n{amr_orf}\n")

    man_p = tmp_path / "manifest.tsv"
    man_p.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G0\t{host_fa}\t5001\t5001\t5000\t500\tbacteria\t120000\tSynthetic host\n"
    )
    tax_p = tmp_path / "taxonomy.tsv"
    tax_p.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "2\t1\tsuperkingdom\tBacteria\n"
        "500\t2\tfamily\tHostaceae\n"
        "5000\t500\tgenus\tHostus\n"
        "5001\t5000\tspecies\tSynthetic host\n"
    )

    idx_p = tmp_path / "compact_amr.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(man_p), "--taxonomy", str(tax_p),
         "--amr", str(amr_fa), "--out", str(idx_p), "--threads", "2"],
        env=env, check=True,
    )

    # 1. 150-bp reads carrying 26-bp conserved AMR segments flanked by divergent mobile-element context
    #    (max ungapped AMR alignment score = 26 < 32; KA threshold on 900-bp catalog + ~450 unique reads = 19 <= 26!)
    short_reads: list[str] = []
    seg_len = 26
    for st in range(0, len(amr_orf) - seg_len + 1, 2):
        flank = "".join(rng.choices("ACGT", k=150 - seg_len))
        read = amr_orf[st : st + seg_len] + flank
        short_reads.append(_rc(read) if (st % 4 == 2) else read)

    fq_short = tmp_path / "short_ov.fq"
    with open(fq_short, "w") as fq:
        for i, r in enumerate(short_reads):
            fq.write(f"@cf{i}\n{r}\n+\n" + "I" * len(r) + "\n")

    out_short = tmp_path / "out_short"
    subprocess.run(
        [bin_p, "profile", "--index", str(idx_p), "--r1", str(fq_short), "--out-dir", str(out_short), "--threads", "2"],
        env=env, check=True,
    )
    amr_rows = list(csv.DictReader(open(out_short / "amr.tsv"), delimiter="\t"))
    called = [r for r in amr_rows if r.get("called") == "1"]
    assert len(called) == 1, f"Expected 26-bp AMR segments to call CUSTOM_TETX on 900-bp catalog, got {amr_rows}"
    assert float(called[0]["coverage_frac"]) >= 0.95
    assert float(called[0]["estimated_ani"]) >= 0.999

    # 2. Exact 1x == 5x PCR-duplication invariance
    fq_5x = tmp_path / "short_ov_5x.fq"
    with open(fq_5x, "w") as fq:
        for rep in range(5):
            for i, r in enumerate(short_reads):
                fq.write(f"@cf{rep}_{i}\n{r}\n+\n" + "I" * len(r) + "\n")
    out_5x = tmp_path / "out_5x"
    subprocess.run(
        [bin_p, "profile", "--index", str(idx_p), "--r1", str(fq_5x), "--out-dir", str(out_5x), "--threads", "2"],
        env=env, check=True,
    )
    called_5x = [r for r in csv.DictReader(open(out_5x / "amr.tsv"), delimiter="\t") if r.get("called") == "1"]
    assert len(called_5x) == 1
    assert called_5x[0]["coverage_frac"] == called[0]["coverage_frac"]
    assert called_5x[0]["estimated_ani"] == called[0]["estimated_ani"]

    # 3. Null calibration: 30,000 uniform random + 80%-AT + homopolymer reads -> 0 false AMR calls
    fq_null = tmp_path / "null_mix.fq"
    with open(fq_null, "w") as fq:
        for i in range(12000):
            s = "".join(rng.choices("ACGT", k=150))
            fq.write(f"@u{i}\n{s}\n+\n" + "I" * 150 + "\n")
        for i in range(12000):
            s = "".join(rng.choices("ATACGTAATT", k=150))
            fq.write(f"@at{i}\n{s}\n+\n" + "I" * 150 + "\n")
        for i in range(6000):
            base = "ACGT"[i % 4]
            s = base * 150
            fq.write(f"@hp{i}\n{s}\n+\n" + "I" * 150 + "\n")
    out_null = tmp_path / "out_null"
    subprocess.run(
        [bin_p, "profile", "--index", str(idx_p), "--r1", str(fq_null), "--out-dir", str(out_null), "--threads", "2"],
        env=env, check=True,
    )
    called_null = [r for r in csv.DictReader(open(out_null / "amr.tsv"), delimiter="\t") if r.get("called") == "1"]
    assert called_null == [], f"Expected 0 null AMR calls, got {called_null}"


def test_karlin_altschul_split_vs_concat_catalog_partition_invariance(tmp_path: Path) -> None:
    rng = random.Random(20261232)
    bin_p = str(get_binary())
    env = dict(os.environ, LD_LIBRARY_PATH=os.path.dirname(bin_p))

    host_fa = tmp_path / "host.fa"
    host_fa.write_text(">h1\n" + "".join(rng.choices("ACGT", k=100000)) + "\n")
    man_p = tmp_path / "manifest.tsv"
    man_p.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G0\t{host_fa}\t5001\t5001\t5000\t500\tbacteria\t100000\tSynthetic host\n"
    )
    tax_p = tmp_path / "taxonomy.tsv"
    tax_p.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "2\t1\tsuperkingdom\tBacteria\n"
        "500\t2\tfamily\tHostaceae\n"
        "5000\t500\tgenus\tHostus\n"
        "5001\t5000\tspecies\tSynthetic host\n"
    )

    # Identical 5,994 total catalog bp partitioned as (A) 2 genes vs (B) 6 separate genes
    target_orf = _make_orf(333, rng)  # 999 bp target ORF
    decoy_orfs = [_make_orf(333, rng) for _ in range(5)]  # five 999-bp decoy ORFs (total_bp = 5,994 in both!)
    d_tail = "".join(decoy_orfs)

    amr_concat = tmp_path / "amr_2genes.fa"
    amr_concat.write_text(
        f">TARGET_A|N_A|FAM_A\n{target_orf}\n"
        f">MEGA_DECOY|N_D|FAM_D\n{d_tail}\n"
    )
    amr_split = tmp_path / "amr_6genes.fa"
    with open(amr_split, "w") as fa:
        fa.write(f">TARGET_A|N_A|FAM_A\n{target_orf}\n")
        for idx_d, dseq in enumerate(decoy_orfs):
            fa.write(f">DECOY_{idx_d}|N_D{idx_d}|FAM_D{idx_d}\n{dseq}\n")

    idx_c = tmp_path / "concat.lit"
    idx_s = tmp_path / "split.lit"
    for amr_in, idx_out in ((amr_concat, idx_c), (amr_split, idx_s)):
        subprocess.run(
            [bin_p, "build", "--manifest", str(man_p), "--taxonomy", str(tax_p),
             "--amr", str(amr_in), "--out", str(idx_out), "--threads", "2"],
            env=env, check=True,
        )

    fq_p = tmp_path / "reads27_150.fq"
    with open(fq_p, "w") as fq:
        for st in range(0, len(target_orf) - 27 + 1, 2):
            flank = "".join(rng.choices("ACGT", k=150 - 27))
            r = target_orf[st : st + 27] + flank
            fq.write(f"@r{st}\n{r}\n+\n" + "I" * len(r) + "\n")

    for tag, idx_in in (("concat", idx_c), ("split", idx_s)):
        od = tmp_path / f"out_{tag}"
        subprocess.run(
            [bin_p, "profile", "--index", str(idx_in), "--r1", str(fq_p), "--out-dir", str(od), "--threads", "2"],
            env=env, check=True,
        )
    rows_c = [r for r in csv.DictReader(open(tmp_path / "out_concat/amr.tsv"), delimiter="\t") if r.get("called") == "1"]
    rows_s = [r for r in csv.DictReader(open(tmp_path / "out_split/amr.tsv"), delimiter="\t") if r.get("called") == "1"]
    assert len(rows_c) == 1 and len(rows_s) == 1
    assert rows_c[0]["coverage_frac"] == rows_s[0]["coverage_frac"]
    assert rows_c[0]["estimated_ani"] == rows_s[0]["estimated_ani"]
