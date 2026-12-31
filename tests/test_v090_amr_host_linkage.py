"""Regression & adversarial controls for v0.9.0 L3 single-pass AMR-to-host linkage.

Verifies:
1. Host-swap control (paired-end & long-read): 2-species mixture (SpA + SpB) where AMR is
   embedded in SpA vs swapped into SpB flips host_species_taxid 100% accurately with
   host_posterior >= 0.99 and linkage_class == "host_linked" — even under adversarial
   reference bias (SpA's indexed reference contains AMR while SpB's does not, yet reads carry
   AMR inside SpB!).
2. Foreign-plasmid / unlinked control: standalone short plasmid with zero flanking reads to
   any chromosome reports linkage_class == "unlinked", host_linkage_reads == 0,
   host_species_taxid == 0, host_posterior == 0.0 — even when SpA's reference genome happens
   to carry a copy of the AMR sequence.
3. Shared mobile-element control: AMR carried equally in BOTH SpA and SpB (50/50) reports
   linkage_class == "ambiguous_host", host_species_taxid == 0, host_linkage_reads > 0,
   and low single-host posterior (< 0.05) — zero false single-host attribution.
4. Strict determinism & invariance: 1t == 4t == 16t, mmap == stream (both standard and
   --query-side-decoys), FIFO non-seekable input, read-order shuffle, reverse-complement,
   and mate-swap are 100% byte-identical across ALL 4 TSVs (including all 5 new amr.tsv columns).
"""
from __future__ import annotations

import json
import os
import random
import subprocess
import threading
from pathlib import Path

import pytest

import littoral

RC = str.maketrans("ACGT", "TGCA")
FILES = ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")
EXPECTED_AMR_HEADER = (
    "gene_id\tgene_symbol\tcalled\tcoverage_frac\tmean_depth\testimated_reads\testimated_ani\tq_value\t"
    "host_species_taxid\thost_species_name\thost_linkage_reads\thost_posterior\tlinkage_class"
)


def _bin() -> str:
    env_bin = os.environ.get("LITTORAL_TEST_BIN")
    return env_bin if env_bin else str(littoral.get_binary())


def _seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _tile_pe(mol: str, depth: int, tag: str, frag_len: int = 350, read_len: int = 150) -> list[tuple[str, str, str]]:
    out = []
    span = len(mol) - frag_len
    n_frag = max(1, (span * depth) // (2 * read_len))
    for i in range(n_frag):
        start = (i * span) // n_frag
        r1 = mol[start:start + read_len]
        r2 = mol[start + frag_len - read_len:start + frag_len].translate(RC)[::-1]
        out.append((f"{tag}_{i}", r1, r2))
    return out


def _tile_lr(mol: str, depth: int, tag: str, read_len: int = 3000) -> list[tuple[str, str]]:
    out = []
    span = len(mol) - read_len
    n_reads = max(1, (span * depth) // read_len)
    for i in range(n_reads):
        start = (i * span) // n_reads
        out.append((f"{tag}_{i}", mol[start:start + read_len]))
    return out


def _write_pe(td: Path, name: str, reads: list[tuple[str, str, str]]) -> tuple[Path, Path]:
    f1, f2 = td / f"{name}_1.fq", td / f"{name}_2.fq"
    f1.write_text("".join(f"@{nm}/1\n{r1}\n+\n{'I' * len(r1)}\n" for nm, r1, _ in reads))
    f2.write_text("".join(f"@{nm}/2\n{r2}\n+\n{'I' * len(r2)}\n" for nm, _, r2 in reads))
    return f1, f2


def _write_se(td: Path, name: str, reads: list[tuple[str, str]]) -> Path:
    f1 = td / f"{name}.fq"
    f1.write_text("".join(f"@{nm}\n{r1}\n+\n{'I' * len(r1)}\n" for nm, r1 in reads))
    return f1


def _build_panel(td: Path, *, ref_a_has_amr: bool = False, qdecoy: bool = False) -> dict:
    td.mkdir(parents=True, exist_ok=True)
    sp_a_left = _seq(30_000, 101)
    sp_a_right = _seq(30_000, 102)
    sp_b_left = _seq(30_000, 201)
    sp_b_right = _seq(30_000, 202)
    amr_gene = _seq(1_050, 303)
    plasmid_left = _seq(4_000, 401)
    plasmid_right = _seq(4_000, 402)

    ref_a = (sp_a_left + amr_gene + sp_a_right) if ref_a_has_amr else (sp_a_left + sp_a_right)
    ref_b = sp_b_left + sp_b_right

    (td / "spA.fa").write_text(f">spA_chr\n{ref_a}\n")
    (td / "spB.fa").write_text(f">spB_chr\n{ref_b}\n")
    (td / "amr.fa").write_text(f">AMR001|SYN001|1|1|blaHOST-1|blaHOST-1|synthetic_beta_lactamase\n{amr_gene}\n")
    (td / "genomes.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"spA\t{td / 'spA.fa'}\t1001\t1001\t100\t10\tbacteria\t{len(ref_a)}\tSpecies Alpha\n"
        f"spB\t{td / 'spB.fa'}\t1002\t1002\t200\t20\tbacteria\t{len(ref_b)}\tSpecies Beta\n"
    )
    (td / "taxonomy.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "10\t1\tfamily\tFamAlpha\n100\t10\tgenus\tGenAlpha\n1001\t100\tspecies\tSpecies Alpha\n"
        "20\t1\tfamily\tFamBeta\n200\t20\tgenus\tGenBeta\n1002\t200\tspecies\tSpecies Beta\n"
    )
    ix = td / "panel.lit"
    cmd = [
        _bin(), "build",
        "--manifest", str(td / "genomes.tsv"),
        "--taxonomy", str(td / "taxonomy.tsv"),
        "--amr", str(td / "amr.fa"),
        "--out", str(ix),
        "--threads", "2",
    ]
    if qdecoy:
        cmd.append("--query-side-decoys")
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    return {
        "ix": ix,
        "dir": td,
        "sp_a_clean": sp_a_left + sp_a_right,
        "sp_b_clean": sp_b_left + sp_b_right,
        "sp_a_with_amr": sp_a_left + amr_gene + sp_a_right,
        "sp_b_with_amr": sp_b_left + amr_gene + sp_b_right,
        "plasmid_with_amr": plasmid_left + amr_gene + plasmid_right,
    }


def _profile(ix: Path, r1: Path, r2: Path | None, od: Path, threads: int = 2, mode: str = "mmap") -> dict[str, dict[str, str]]:
    cmd = [_bin(), "profile", "--index", str(ix), "--r1", str(r1), "--out-dir", str(od),
           "--threads", str(threads), "--index-mode", mode]
    if r2 is not None:
        cmd += ["--r2", str(r2)]
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    lines = (od / "amr.tsv").read_text().splitlines()
    assert lines[0] == EXPECTED_AMR_HEADER
    hdr = lines[0].split("\t")
    out = {}
    for ln in lines[1:]:
        cols = ln.split("\t")
        assert len(cols) == len(hdr)
        row = dict(zip(hdr, cols))
        out[row["gene_symbol"]] = row
    sm = json.loads((od / "summary.json").read_text())
    assert sm["nan_count"] == 0 and sm["inf_count"] == 0
    return out


def test_host_swap_paired_end_and_long_read(tmp_path: Path):
    """Host-swap control: moving AMR from SpA to SpB flips host_species_taxid 100% accurately."""
    panel = _build_panel(tmp_path / "idx", ref_a_has_amr=False)

    # PE: AMR in SpA (+ SpB clean)
    r_a = _tile_pe(panel["sp_a_with_amr"], 20, "a") + _tile_pe(panel["sp_b_clean"], 20, "b")
    f1a, f2a = _write_pe(tmp_path, "pe_a", r_a)
    amr_a = _profile(panel["ix"], f1a, f2a, tmp_path / "out_pe_a")
    row_a = amr_a["blaHOST-1"]
    assert row_a["called"] == "1"
    assert row_a["host_species_taxid"] == "1001"
    assert row_a["host_species_name"] == "Species Alpha"
    assert int(row_a["host_linkage_reads"]) >= 10
    assert float(row_a["host_posterior"]) >= 0.99
    assert row_a["linkage_class"] == "host_linked"

    # PE: AMR swapped into SpB (+ SpA clean)
    r_b = _tile_pe(panel["sp_a_clean"], 20, "a") + _tile_pe(panel["sp_b_with_amr"], 45, "b")
    f1b, f2b = _write_pe(tmp_path, "pe_b", r_b)
    amr_b = _profile(panel["ix"], f1b, f2b, tmp_path / "out_pe_b")
    row_b = amr_b["blaHOST-1"]
    assert row_b["called"] == "1"
    assert row_b["host_species_taxid"] == "1002"
    assert row_b["host_species_name"] == "Species Beta"
    assert int(row_b["host_linkage_reads"]) >= 10
    assert float(row_b["host_posterior"]) >= 0.99
    assert row_b["linkage_class"] == "host_linked"

    # Long reads (SE 3 kb): AMR in SpA vs swapped into SpB
    lr_a = _write_se(tmp_path, "lr_a", _tile_lr(panel["sp_a_with_amr"], 25, "a") + _tile_lr(panel["sp_b_clean"], 25, "b"))
    row_lra = _profile(panel["ix"], lr_a, None, tmp_path / "out_lr_a")["blaHOST-1"]
    assert row_lra["called"] == "1"
    assert row_lra["host_species_taxid"] == "1001"
    assert float(row_lra["host_posterior"]) >= 0.99
    assert row_lra["linkage_class"] == "host_linked"

    lr_b = _write_se(tmp_path, "lr_b", _tile_lr(panel["sp_a_clean"], 25, "a") + _tile_lr(panel["sp_b_with_amr"], 25, "b"))
    row_lrb = _profile(panel["ix"], lr_b, None, tmp_path / "out_lr_b")["blaHOST-1"]
    assert row_lrb["called"] == "1"
    assert row_lrb["host_species_taxid"] == "1002"
    assert float(row_lrb["host_posterior"]) >= 0.99
    assert row_lrb["linkage_class"] == "host_linked"


def test_adversarial_reference_bias_host_swap(tmp_path: Path):
    """Even when SpA's indexed reference contains AMR (and SpB's does not), reads carrying AMR
    inside SpB must link strictly to SpB (zero internal-AMR reference-database bias!)."""
    panel = _build_panel(tmp_path / "idx_refbias", ref_a_has_amr=True)
    reads = _tile_pe(panel["sp_a_clean"], 20, "a") + _tile_pe(panel["sp_b_with_amr"], 45, "b")
    f1, f2 = _write_pe(tmp_path, "refbias", reads)
    row = _profile(panel["ix"], f1, f2, tmp_path / "out_refbias")["blaHOST-1"]
    assert row["called"] == "1"
    assert row["host_species_taxid"] == "1002"
    assert row["host_species_name"] == "Species Beta"
    assert float(row["host_posterior"]) >= 0.99
    assert row["linkage_class"] == "host_linked"


def test_foreign_plasmid_unlinked_control(tmp_path: Path):
    """Standalone foreign plasmid with zero flanking reads to any chromosome reports unlinked
    with host_linkage_reads == 0 — even when SpA's reference genome carries the AMR gene."""
    for ref_has_amr in (False, True):
        sub = tmp_path / f"plasmid_ref{int(ref_has_amr)}"
        sub.mkdir()
        panel = _build_panel(sub / "idx", ref_a_has_amr=ref_has_amr)
        reads = (
            _tile_pe(panel["sp_a_clean"], 20, "a")
            + _tile_pe(panel["sp_b_clean"], 20, "b")
            + _tile_pe(panel["plasmid_with_amr"], 25, "p")
        )
        f1, f2 = _write_pe(sub, "plasmid", reads)
        row = _profile(panel["ix"], f1, f2, sub / "out")["blaHOST-1"]
        assert row["called"] == "1"
        assert row["linkage_class"] == "unlinked"
        assert row["host_species_taxid"] == "0"
        assert row["host_species_name"] == "-"
        assert int(row["host_linkage_reads"]) == 0
        assert float(row["host_posterior"]) == 0.0


def test_shared_mobile_element_control(tmp_path: Path):
    """AMR carried equally inside BOTH SpA and SpB reports mobile_ambiguous with zero false
    high-confidence single-host attribution."""
    panel = _build_panel(tmp_path / "idx_mob", ref_a_has_amr=False)
    reads = _tile_pe(panel["sp_a_with_amr"], 20, "a") + _tile_pe(panel["sp_b_with_amr"], 20, "b")
    f1, f2 = _write_pe(tmp_path, "mobile", reads)
    row = _profile(panel["ix"], f1, f2, tmp_path / "out_mob")["blaHOST-1"]
    assert row["called"] == "1"
    assert row["linkage_class"] == "ambiguous_host"
    assert row["host_species_taxid"] == "0"
    assert row["host_species_name"] == "-"
    assert int(row["host_linkage_reads"]) >= 20
    assert float(row["host_posterior"]) < 0.05


@pytest.mark.parametrize("qdecoy", [False, True])
def test_strict_invariance_threads_stream_fifo_shuffle_rc_mateswap(tmp_path: Path, qdecoy: bool):
    """1t == 4t == 16t, mmap == stream, FIFO, read shuffle, RC, and mate-swap are 100% byte-identical
    across all 4 TSVs (including the 5 new AMR host-linkage columns)."""
    panel = _build_panel(tmp_path / "idx", ref_a_has_amr=True, qdecoy=qdecoy)
    reads = _tile_pe(panel["sp_a_with_amr"], 20, "a") + _tile_pe(panel["sp_b_clean"], 20, "b")
    f1, f2 = _write_pe(tmp_path, "orig", reads)

    od_ref = tmp_path / "ref_1t_mmap"
    _profile(panel["ix"], f1, f2, od_ref, threads=1, mode="mmap")
    ref_bytes = {fn: (od_ref / fn).read_bytes() for fn in FILES}

    # Threads & stream parity
    for t, mode in [(4, "mmap"), (16, "mmap"), (1, "stream"), (4, "stream"), (16, "stream")]:
        od = tmp_path / f"run_{t}t_{mode}"
        _profile(panel["ix"], f1, f2, od, threads=t, mode=mode)
        for fn in FILES:
            assert (od / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch for {t}t/{mode} (qdecoy={qdecoy})"

    # Read-order shuffle
    shuf = list(reads)
    random.Random(42).shuffle(shuf)
    s1, s2 = _write_pe(tmp_path, "shuf", shuf)
    od_shuf = tmp_path / "shuf"
    _profile(panel["ix"], s1, s2, od_shuf, threads=4, mode="stream")
    for fn in FILES:
        assert (od_shuf / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch after read shuffle"

    # Mate swap (R1 <-> R2): physical reverse-complement of a paired-end FR library
    od_swap = tmp_path / "swap"
    _profile(panel["ix"], f2, f1, od_swap, threads=4, mode="mmap")
    for fn in FILES:
        assert (od_swap / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch after mate-swap"

    # Single-end long-read exact reverse-complement + stream/thread invariance
    lr_reads = _tile_lr(panel["sp_a_with_amr"], 20, "la") + _tile_lr(panel["sp_b_clean"], 20, "lb")
    lr_fwd = _write_se(tmp_path, "lr_fwd", lr_reads)
    lr_rc = _write_se(tmp_path, "lr_rc", [(nm, s.translate(RC)[::-1]) for nm, s in lr_reads])
    od_lrf = tmp_path / "lr_fwd"
    od_lrr = tmp_path / "lr_rc"
    od_lrs = tmp_path / "lr_stream"
    _profile(panel["ix"], lr_fwd, None, od_lrf, threads=1, mode="mmap")
    _profile(panel["ix"], lr_rc, None, od_lrr, threads=4, mode="mmap")
    _profile(panel["ix"], lr_fwd, None, od_lrs, threads=4, mode="stream")
    for fn in FILES:
        assert (od_lrr / fn).read_bytes() == (od_lrf / fn).read_bytes(), f"SE {fn} mismatch after RC"
        assert (od_lrs / fn).read_bytes() == (od_lrf / fn).read_bytes(), f"SE {fn} mismatch mmap vs stream"

    # Non-seekable FIFO input in stream mode
    fifo1, fifo2 = tmp_path / "in1.fifo", tmp_path / "in2.fifo"
    os.mkfifo(fifo1)
    os.mkfifo(fifo2)
    b1, b2 = f1.read_bytes(), f2.read_bytes()

    def _feed(p: Path, data: bytes) -> None:
        with open(p, "wb") as fh:
            fh.write(data)

    t1 = threading.Thread(target=_feed, args=(fifo1, b1))
    t2 = threading.Thread(target=_feed, args=(fifo2, b2))
    t1.start(); t2.start()
    od_fifo = tmp_path / "fifo_stream"
    _profile(panel["ix"], fifo1, fifo2, od_fifo, threads=4, mode="stream")
    t1.join(); t2.join()
    for fn in FILES:
        assert (od_fifo / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch on FIFO stream"


def test_cross_species_plasmid_assembly_limitation_and_uncalled_rows(tmp_path: Path):
    """Documents the assembly-contig scope of host_linked: when a plasmid carrying an AMR gene
    is indexed only as a contig of SpB's reference while carried by SpA in the sample, flank
    linkage assigns SpB (cannot distinguish plasmid vs chromosome without contig-type metadata).
    Also verifies uncalled AMR rows never report host_linked."""
    rng = random.Random(20991)
    sp_a = "".join(rng.choices("ACGT", k=180_000))
    sp_b = "".join(rng.choices("ACGT", k=180_000))
    plasmid = "".join(rng.choices("ACGT", k=12_000))
    amr = "".join(rng.choices("ACGT", k=1000))
    plas_w_amr = plasmid[:5500] + amr + plasmid[6500:]
    (tmp_path / "a.fa").write_text(f">chrA\n{sp_a}\n")
    (tmp_path / "b.fa").write_text(f">chrB\n{sp_b}\n>plasB\n{plas_w_amr}\n")
    amr_uncalled = "".join(rng.choices("ACGT", k=1000))
    (tmp_path / "amr.fa").write_text(f">blaTEST-1\n{amr}\n>blaOFF-1\n{amr_uncalled}\n")
    (tmp_path / "tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n10\t1\tfamily\tFA\n100\t10\tgenus\tGA\n"
        "1001\t100\tspecies\tSpA\n20\t1\tfamily\tFB\n200\t20\tgenus\tGB\n2001\t200\tspecies\tSpB\n"
    )
    (tmp_path / "man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"gA\t{tmp_path/'a.fa'}\t1001\t1001\t100\t10\tbacteria\t{len(sp_a)}\tSpA\n"
        f"gB\t{tmp_path/'b.fa'}\t2001\t2001\t200\t20\tbacteria\t{len(sp_b)+len(plas_w_amr)}\tSpB\n"
    )
    ix = tmp_path / "pl.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path/"man.tsv"), "--taxonomy", str(tmp_path/"tax.tsv"),
                    "--amr", str(tmp_path/"amr.fa"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    RC = str.maketrans("ACGT", "TGCA")
    def rc(s): return s.translate(RC)[::-1]
    r1s, r2s = [], []
    # SpA at high depth, SpB at moderate depth, plasmid-with-AMR carried on plas_w_amr
    for i in range(400):
        o = (i * 420) % 175_000
        r1s.append(f"@a{i}\n{sp_a[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@a{i}\n{rc(sp_a[o+200:o+350])}\n+\n{'I'*150}\n")
    for i in range(80):
        o = (i * 2100) % 175_000
        r1s.append(f"@b{i}\n{sp_b[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@b{i}\n{rc(sp_b[o+200:o+350])}\n+\n{'I'*150}\n")
    for i in range(180):
        o = 5000 + (i * 11) % 1800
        r1s.append(f"@p{i}\n{plas_w_amr[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@p{i}\n{rc(plas_w_amr[o+200:o+350])}\n+\n{'I'*150}\n")
    (tmp_path/"q1.fq").write_text("".join(r1s)); (tmp_path/"q2.fq").write_text("".join(r2s))
    od = tmp_path / "out_pl"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(tmp_path/"q1.fq"), "--r2", str(tmp_path/"q2.fq"),
                    "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    rows = {l.split("\t")[0]: l.split("\t") for l in (od / "amr.tsv").read_text().splitlines()[1:]}
    assert rows["blaTEST-1"][2] == "1" and rows["blaTEST-1"][12] == "host_linked" and rows["blaTEST-1"][8] == "2001", rows
    for gid, row in rows.items():
        if row[2] == "0":
            assert row[12] == "unlinked" and row[8] == "0", f"Uncalled allele reported host link: {row}"


def test_conserved_two_allele_mixture_blocks_cross_allele_bleed(tmp_path: Path):
    """Two homologous AMR alleles (aadA1 in minor SpA 5%, aadA2 in major SpB 95%) share a
    500 bp conserved segment. Reads landing on the shared segment hit both called alleles and
    must NOT assign SpB as the host of SpA's aadA1."""
    rng = random.Random(20992)
    shared = "".join(rng.choices("ACGT", k=500))
    a1_uniq = "".join(rng.choices("ACGT", k=500))
    a2_uniq = "".join(rng.choices("ACGT", k=500))
    a1 = a1_uniq + shared
    a2 = a2_uniq + shared
    sp_a = "".join(rng.choices("ACGT", k=120_000))
    sp_b = "".join(rng.choices("ACGT", k=120_000))
    sp_a_ins = sp_a[:60_000] + a1 + sp_a[60_000:]
    sp_b_ins = sp_b[:60_000] + a2 + sp_b[60_000:]
    (tmp_path/"a.fa").write_text(f">gA\n{sp_a_ins}\n"); (tmp_path/"b.fa").write_text(f">gB\n{sp_b_ins}\n")
    (tmp_path/"amr.fa").write_text(f">aadA1\n{a1}\n>aadA2\n{a2}\n")
    (tmp_path/"tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n10\t1\tfamily\tFA\n100\t10\tgenus\tGA\n"
        "1001\t100\tspecies\tSpA\n20\t1\tfamily\tFB\n200\t20\tgenus\tGB\n2001\t200\tspecies\tSpB\n"
    )
    (tmp_path/"man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"gA\t{tmp_path/'a.fa'}\t1001\t1001\t100\t10\tbacteria\t{len(sp_a_ins)}\tSpA\n"
        f"gB\t{tmp_path/'b.fa'}\t2001\t2001\t200\t20\tbacteria\t{len(sp_b_ins)}\tSpB\n"
    )
    ix = tmp_path / "mix.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path/"man.tsv"), "--taxonomy", str(tmp_path/"tax.tsv"),
                    "--amr", str(tmp_path/"amr.fa"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    RC = str.maketrans("ACGT", "TGCA")
    def rc(s): return s.translate(RC)[::-1]
    r1s, r2s = [], []
    # Background genome reads (SpA 5%, SpB 95%)
    for i in range(80):
        o = (i * 1400) % 115_000
        if 58_000 <= o <= 62_000: o = 1000
        r1s.append(f"@ba{i}\n{sp_a_ins[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@ba{i}\n{rc(sp_a_ins[o+200:o+350])}\n+\n{'I'*150}\n")
    for i in range(1500):
        o = (i * 73) % 115_000
        if 58_000 <= o <= 62_000: o = 1000
        r1s.append(f"@bb{i}\n{sp_b_ins[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@bb{i}\n{rc(sp_b_ins[o+200:o+350])}\n+\n{'I'*150}\n")
    # AMR + right-flank reads spanning the shared 500 bp end: SpB has 20x more reads than SpA!
    for i in range(50):
        o = 59_700 + (i * 31) % 1500
        r1s.append(f"@aa{i}\n{sp_a_ins[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@aa{i}\n{rc(sp_a_ins[o+200:o+350])}\n+\n{'I'*150}\n")
    for i in range(800):
        o = 59_700 + (i * 7) % 1500
        r1s.append(f"@ab{i}\n{sp_b_ins[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@ab{i}\n{rc(sp_b_ins[o+200:o+350])}\n+\n{'I'*150}\n")
    (tmp_path/"q1.fq").write_text("".join(r1s)); (tmp_path/"q2.fq").write_text("".join(r2s))
    od = tmp_path / "out_mix"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(tmp_path/"q1.fq"), "--r2", str(tmp_path/"q2.fq"),
                    "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    rows = {l.split("\t")[0]: l.split("\t") for l in (od / "amr.tsv").read_text().splitlines()[1:]}
    assert rows["aadA1"][2] == "1" and rows["aadA2"][2] == "1", rows
    assert rows["aadA2"][12] == "host_linked" and rows["aadA2"][8] == "2001", rows["aadA2"]
    assert rows["aadA1"][8] != "2001", f"Cross-allele bleed assigned major SpB to minor SpA's aadA1: {rows['aadA1']}"


def test_dominant_species_chimera_null_stays_unlinked(tmp_path: Path):
    """Unindexed plasmid carrying blaX in a 97:3 two-species community with 2% random
    PE library chimeras must stay unlinked (never false host_linked to the 97% dominant species)."""
    rng = random.Random(20993)
    sp_a = "".join(rng.choices("ACGT", k=300_000))
    sp_b = "".join(rng.choices("ACGT", k=300_000))
    amr  = "".join(rng.choices("ACGT", k=1000))
    plas = "".join(rng.choices("ACGT", k=2500)) + amr + "".join(rng.choices("ACGT", k=2500))
    (tmp_path/"a.fa").write_text(f">gA\n{sp_a}\n"); (tmp_path/"b.fa").write_text(f">gB\n{sp_b}\n")
    (tmp_path/"amr.fa").write_text(f">blaX\n{amr}\n")
    (tmp_path/"tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n10\t1\tfamily\tFA\n100\t10\tgenus\tGA\n"
        "1001\t100\tspecies\tSpA\n20\t1\tfamily\tFB\n200\t20\tgenus\tGB\n2001\t200\tspecies\tSpB\n"
    )
    (tmp_path/"man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"gA\t{tmp_path/'a.fa'}\t1001\t1001\t100\t10\tbacteria\t{len(sp_a)}\tSpA\n"
        f"gB\t{tmp_path/'b.fa'}\t2001\t2001\t200\t20\tbacteria\t{len(sp_b)}\tSpB\n"
    )
    ix = tmp_path / "ch.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path/"man.tsv"), "--taxonomy", str(tmp_path/"tax.tsv"),
                    "--amr", str(tmp_path/"amr.fa"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    RC = str.maketrans("ACGT", "TGCA")
    def rc(s): return s.translate(RC)[::-1]
    def draw_ends(seq, circ=False):
        n = len(seq); o = rng.randrange(n if circ else n - 350)
        frag = (seq + seq[:350])[o:o+350] if circ else seq[o:o+350]
        if rng.random() < 0.5: frag = rc(frag)
        return frag[:150], rc(frag[-150:])
    mols = [(sp_a, 19400, False), (sp_b, 600, False), (plas, 4000, True)]
    w = [m[1] for m in mols]
    r1s, r2s = [], []
    idx_r = 0
    for seq, cnt, circ in mols:
        for _ in range(cnt):
            x, y = draw_ends(seq, circ)
            if rng.random() < 0.02:
                seq2, _, circ2 = rng.choices(mols, weights=w)[0]
                _, y = draw_ends(seq2, circ2)
            r1s.append(f"@r{idx_r}\n{x}\n+\n{'I'*150}\n")
            r2s.append(f"@r{idx_r}\n{y}\n+\n{'I'*150}\n")
            idx_r += 1
    (tmp_path/"q1.fq").write_text("".join(r1s)); (tmp_path/"q2.fq").write_text("".join(r2s))
    od = tmp_path / "out_ch"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(tmp_path/"q1.fq"), "--r2", str(tmp_path/"q2.fq"),
                    "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    rows = {l.split("\t")[0]: l.split("\t") for l in (od / "amr.tsv").read_text().splitlines()[1:]}
    assert rows["blaX"][2] == "1", rows
    assert rows["blaX"][12] == "unlinked" and rows["blaX"][8] == "0", f"Chimera null false host call: {rows['blaX']}"


def test_pe_zero_chimera_conditional_binomial_blocks_false_host_link(tmp_path: Path):
    """GitHub #38: when pe_both_sp > 0 and d_pe_het > 0 (2+ called species) with pe_diff_sp == 0,
    the exact Przyborowski-Wilenski conditional binomial test must evaluate over called-species
    exposure T2 = pe_both_sp * D_pe (never plugging in gamma_chim = 0, and never inflating pe_both_sp
    from an uncalled third species hotspot)."""
    rng = random.Random(38038)
    sp_a = "".join(rng.choices("ACGT", k=180_000))
    sp_b = "".join(rng.choices("ACGT", k=180_000))
    sp_c = "".join(rng.choices("ACGT", k=180_000))  # uncalled 3rd species with a 5 kb hotspot
    amr = "".join(rng.choices("ACGT", k=1000))
    (tmp_path / "a.fa").write_text(f">chrA\n{sp_a}\n")
    (tmp_path / "b.fa").write_text(f">chrB\n{sp_b}\n")
    (tmp_path / "c.fa").write_text(f">chrC\n{sp_c}\n")
    (tmp_path / "amr.fa").write_text(f">blaCHIM-1\n{amr}\n")
    (tmp_path / "tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n"
        "10\t1\tfamily\tFA\n100\t10\tgenus\tGA\n1001\t100\tspecies\tSpA\n"
        "20\t1\tfamily\tFB\n200\t20\tgenus\tGB\n2001\t200\tspecies\tSpB\n"
        "30\t1\tfamily\tFC\n300\t30\tgenus\tGC\n3001\t300\tspecies\tSpC\n"
    )
    (tmp_path / "man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"gA\t{tmp_path/'a.fa'}\t1001\t1001\t100\t10\tbacteria\t{len(sp_a)}\tSpA\n"
        f"gB\t{tmp_path/'b.fa'}\t2001\t2001\t200\t20\tbacteria\t{len(sp_b)}\tSpB\n"
        f"gC\t{tmp_path/'c.fa'}\t3001\t3001\t300\t30\tbacteria\t{len(sp_c)}\tSpC\n"
    )
    ix = tmp_path / "idx38.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
                    "--amr", str(tmp_path / "amr.fa"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    RC = str.maketrans("ACGT", "TGCA")
    def rc(s): return s.translate(RC)[::-1]
    r1s, r2s = [], []
    # Two called species (80 pairs each => D_pe ~ 0.5, pe_diff_sp == 0)
    for i in range(80):
        o = (i * 2100) % 170_000
        r1s.append(f"@a{i}\n{sp_a[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@a{i}\n{rc(sp_a[o+200:o+350])}\n+\n{'I'*150}\n")
        r1s.append(f"@b{i}\n{sp_b[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@b{i}\n{rc(sp_b[o+200:o+350])}\n+\n{'I'*150}\n")
    # 5,000 concordant pairs piled into a 5 kb hotspot of uncalled SpC (must NOT inflate pe_both_sp!)
    for i in range(5000):
        o = 10_000 + (i * 7) % 4500
        r1s.append(f"@u{i}\n{sp_c[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@u{i}\n{rc(sp_c[o+200:o+350])}\n+\n{'I'*150}\n")
    # High-depth unlinked AMR gene (600 pairs) + 14 spurious chimeric AMR <-> SpB pairs
    for i in range(600):
        o = (i * 11) % 650
        r1s.append(f"@m{i}\n{amr[o:o+150]}\n+\n{'I'*150}\n"); r2s.append(f"@m{i}\n{rc(amr[o+180:o+330])}\n+\n{'I'*150}\n")
    for i in range(14):
        oa = 40 + (i * 53) % 750
        ob = 5000 + i * 11000
        r1s.append(f"@c{i}\n{amr[oa:oa+150]}\n+\n{'I'*150}\n"); r2s.append(f"@c{i}\n{rc(sp_b[ob:ob+150])}\n+\n{'I'*150}\n")
    (tmp_path / "q1.fq").write_text("".join(r1s))
    (tmp_path / "q2.fq").write_text("".join(r2s))
    od = tmp_path / "out38"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(tmp_path / "q1.fq"), "--r2", str(tmp_path / "q2.fq"),
                    "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    sp_rows = {l.split("\t")[0]: l.split("\t") for l in (od / "species.tsv").read_text().splitlines()[1:]}
    assert sp_rows["1001"][2] == "1" and sp_rows["2001"][2] == "1" and sp_rows["3001"][2] == "0", sp_rows
    rows = {l.split("\t")[0]: l.split("\t") for l in (od / "amr.tsv").read_text().splitlines()[1:]}
    assert rows["blaCHIM-1"][2] == "1", rows
    assert rows["blaCHIM-1"][12] == "unlinked", f"Expected unlinked under called-species conditional binomial, got {rows['blaCHIM-1']}"


def test_dominant_species_clean_pe_host_linkage_scales_with_depth(tmp_path: Path):
    """Uncapped called-species PE exposure keeps chromosomal AMR host linkage powered on clean
    zero-chimera 99:1 and 99.5:0.5 dominant-species metagenomes."""
    rng = random.Random(20261230)
    amr = "".join(rng.choices("ACGT", k=1500))
    sp_a_raw = "".join(rng.choices("ACGT", k=300_000))
    sp_a = sp_a_raw[:150_000] + amr + sp_a_raw[150_000:]
    sp_b = "".join(rng.choices("ACGT", k=300_000))
    (tmp_path / "a.fa").write_text(f">chrA\n{sp_a}\n")
    (tmp_path / "b.fa").write_text(f">chrB\n{sp_b}\n")
    (tmp_path / "amr.fa").write_text(f">blaDOM-1\n{amr}\n")
    (tmp_path / "tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n"
        "10\t1\tfamily\tFA\n100\t10\tgenus\tGA\n1001\t100\tspecies\tSpA\n"
        "20\t1\tfamily\tFB\n200\t20\tgenus\tGB\n2001\t200\tspecies\tSpB\n"
    )
    (tmp_path / "man.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"gA\t{tmp_path/'a.fa'}\t1001\t1001\t100\t10\tbacteria\t{len(sp_a)}\tSpA\n"
        f"gB\t{tmp_path/'b.fa'}\t2001\t2001\t200\t20\tbacteria\t{len(sp_b)}\tSpB\n"
    )
    ix = tmp_path / "dom.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
                    "--amr", str(tmp_path / "amr.fa"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    RC = str.maketrans("ACGT", "TGCA")
    def rc(s): return s.translate(RC)[::-1]
    for tag, n_a, n_b in (("99_1", 50_000, 500), ("995_05", 100_000, 500)):
        r1s, r2s = [], []
        for i in range(n_a):
            o = rng.randrange(len(sp_a) - 350)
            r1s.append(f"@a{i}\n{sp_a[o:o+150]}\n+\n{'I'*150}\n")
            r2s.append(f"@a{i}\n{rc(sp_a[o+200:o+350])}\n+\n{'I'*150}\n")
        for i in range(n_b):
            o = rng.randrange(sp_b.__len__() - 350)
            r1s.append(f"@b{i}\n{sp_b[o:o+150]}\n+\n{'I'*150}\n")
            r2s.append(f"@b{i}\n{rc(sp_b[o+200:o+350])}\n+\n{'I'*150}\n")
        q1 = tmp_path / f"{tag}_1.fq"
        q2 = tmp_path / f"{tag}_2.fq"
        q1.write_text("".join(r1s))
        q2.write_text("".join(r2s))
        od = tmp_path / f"out_{tag}"
        subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(q1), "--r2", str(q2),
                        "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
        rows = {l.split("\t")[0]: l.split("\t") for l in (od / "amr.tsv").read_text().splitlines()[1:]}
        assert rows["blaDOM-1"][2] == "1", rows
        assert rows["blaDOM-1"][12] == "host_linked" and rows["blaDOM-1"][8] == "1001", rows["blaDOM-1"]
        assert float(rows["blaDOM-1"][11]) > 0.999, rows["blaDOM-1"]

    # Also verify integrated prophage / short-plasmid bystander handling when a short virus (< 165 kb)
    # sharing a 3 kb prophage segment with SpBac is co-called (in both manifest genome orderings):
    # shared dense landmarks must map to UINT32_MAX (never exclusively to SpVir), keeping pe_diff_sp == 0!
    rng_p = random.Random(99991)
    prophage = "".join(rng_p.choices("ACGT", k=3000))
    vir_tail = "".join(rng_p.choices("ACGT", k=2000))
    sp_vir = prophage + vir_tail  # 5.0 kb short virus (< 9.2 kb -> 100% 1/9 bp dense landmarks)
    bac_raw = "".join(rng_p.choices("ACGT", k=250_000))
    sp_bac = bac_raw[:80_000] + prophage + bac_raw[80_000:180_000] + amr + bac_raw[180_000:]  # 254.5 kb >= 165 kb
    (tmp_path / "bac.fa").write_text(f">chrBac\n{sp_bac}\n")
    (tmp_path / "vir.fa").write_text(f">chrVir\n{sp_vir}\n")
    (tmp_path / "tax_pv.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n"
        "10\t1\tfamily\tFBac\n100\t10\tgenus\tGBac\n1001\t100\tspecies\tSpBac\n"
        "20\t1\tfamily\tFVir\n200\t20\tgenus\tGVir\n2001\t200\tspecies\tSpVir\n"
    )
    r1_pv, r2_pv = [], []
    for i in range(60_000):
        o = rng_p.randrange(len(sp_bac) - 500)
        r1_pv.append(f"@pb{i}\n{sp_bac[o:o+150]}\n+\n{'I'*150}\n")
        r2_pv.append(f"@pb{i}\n{rc(sp_bac[o+350:o+500])}\n+\n{'I'*150}\n")
    for i in range(200):
        o = rng_p.randrange(len(sp_vir) - 500)
        r1_pv.append(f"@pv{i}\n{sp_vir[o:o+150]}\n+\n{'I'*150}\n")
        r2_pv.append(f"@pv{i}\n{rc(sp_vir[o+350:o+500])}\n+\n{'I'*150}\n")
    q1_pv = tmp_path / "pv_1.fq"
    q2_pv = tmp_path / "pv_2.fq"
    q1_pv.write_text("".join(r1_pv))
    q2_pv.write_text("".join(r2_pv))
    row_bac = f"gBac\t{tmp_path/'bac.fa'}\t1001\t1001\t100\t10\tbacteria\t{len(sp_bac)}\tSpBac\n"
    row_vir = f"gVir\t{tmp_path/'vir.fa'}\t2001\t2001\t200\t20\tviral\t{len(sp_vir)}\tSpVir\n"
    for ord_tag, man_rows in (("bac_first", row_bac + row_vir), ("vir_first", row_vir + row_bac)):
        man_pv = tmp_path / f"man_{ord_tag}.tsv"
        man_pv.write_text("genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n" + man_rows)
        ix_pv = tmp_path / f"pv_{ord_tag}.lit"
        subprocess.run([bin_p, "build", "--manifest", str(man_pv), "--taxonomy", str(tmp_path / "tax_pv.tsv"),
                        "--amr", str(tmp_path / "amr.fa"), "--out", str(ix_pv), "--threads", "2"], check=True, capture_output=True)
        od_pv = tmp_path / f"out_pv_{ord_tag}"
        subprocess.run([bin_p, "profile", "--index", str(ix_pv), "--r1", str(q1_pv), "--r2", str(q2_pv),
                        "--out-dir", str(od_pv), "--threads", "2"], check=True, capture_output=True)
        sp_pv = {l.split("\t")[0]: l.split("\t") for l in (od_pv / "species.tsv").read_text().splitlines()[1:]}
        assert sp_pv["1001"][2] == "1" and sp_pv["2001"][2] == "1", (ord_tag, sp_pv)
        ar_pv = {l.split("\t")[0]: l.split("\t") for l in (od_pv / "amr.tsv").read_text().splitlines()[1:]}
        assert ar_pv["blaDOM-1"][2] == "1", ar_pv
        assert ar_pv["blaDOM-1"][12] == "host_linked" and ar_pv["blaDOM-1"][8] == "1001", (ord_tag, ar_pv["blaDOM-1"])
        assert float(ar_pv["blaDOM-1"][11]) > 0.999, (ord_tag, ar_pv["blaDOM-1"])
