"""Regression and invariance tests for within-species single-species PE chimera estimation.

When only one species is observed in paired-end reads (D_pe == 0), cross-species
pe_diff_sp is identically zero. Littoral falls back to an exact heterogeneous
Bernoulli-occupancy MLE over distinct non-adjacent same-orientation (FF/RR)
within-species bin pairs (zero new heuristic constants) while keeping multi-species
(D_pe > 0) outputs untouched.
"""
from __future__ import annotations

import csv
import os
import random
import subprocess
import threading
from pathlib import Path

import pytest

import littoral

RC = str.maketrans("ACGTacgt", "TGCAtgca")
FILES = ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")


def _bin() -> str:
    return str(littoral.get_binary())


def _rc(s: str) -> str:
    return s.translate(RC)[::-1]


def _rseq(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def _mutate(rng: random.Random, s: str, rate: float) -> str:
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    out = list(s)
    for i, ch in enumerate(out):
        if rng.random() < rate:
            out[i] = rng.choice(alts[ch])
    return "".join(out)


def _sample_pe_circular(
    rng: random.Random,
    seq: str,
    n_pairs: int,
    rl: int = 150,
    ins_mean: int = 400,
    ins_sd: int = 40,
) -> list[tuple[str, str]]:
    length = len(seq)
    dbl = seq + seq
    pairs: list[tuple[str, str]] = []
    for _ in range(n_pairs):
        ins = max(rl + 20, min(length - 10, int(rng.gauss(ins_mean, ins_sd))))
        pos = rng.randrange(length)
        frag = dbl[pos : pos + ins]
        r1, r2 = frag[:rl], _rc(frag[-rl:])
        if rng.random() < 0.5:
            r1, r2 = r2, r1
        pairs.append((r1, r2))
    return pairs


def _inject_chimeras(
    rng: random.Random, pairs: list[tuple[str, str]], rate: float
) -> list[tuple[str, str]]:
    if rate <= 0.0:
        return list(pairs)
    n = len(pairs)
    out = list(pairs)
    for i in range(n):
        if rng.random() < rate:
            j = rng.randrange(n)
            m1 = pairs[i][0] if rng.random() < 0.5 else pairs[i][1]
            m2 = pairs[j][0] if rng.random() < 0.5 else pairs[j][1]
            out[i] = (m1, m2)
    return out


def _write_fa(path: Path, recs: list[tuple[str, str]]) -> None:
    with open(path, "w") as f:
        for nm, seq in recs:
            f.write(f">{nm}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")


def _write_pe(
    td: Path, tag: str, pairs: list[tuple[str, str]], prefix: str = "r"
) -> tuple[Path, Path]:
    f1, f2 = td / f"{tag}_1.fq", td / f"{tag}_2.fq"
    with open(f1, "w") as o1, open(f2, "w") as o2:
        for i, (r1, r2) in enumerate(pairs):
            o1.write(f"@{prefix}{i}/1\n{r1}\n+\n{'I' * len(r1)}\n")
            o2.write(f"@{prefix}{i}/2\n{r2}\n+\n{'I' * len(r2)}\n")
    return f1, f2


def _build_index(
    td: Path,
    tag: str,
    genomes: list[tuple[str, int, str, list[tuple[str, str]]]],
    amr_recs: list[tuple[str, str]],
    *,
    qdecoy: bool = False,
) -> Path:
    gd = td / f"g_{tag}"
    gd.mkdir(parents=True, exist_ok=True)
    mani = td / f"genomes_{tag}.tsv"
    tax = td / f"taxonomy_{tag}.tsv"
    seen_tx: set[int] = set()
    with open(mani, "w") as mf, open(tax, "w") as tf:
        mf.write(
            "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid"
            "\tgroup\tgenome_bp\torganism_name\n"
        )
        tf.write("taxid\tparent_taxid\trank\tname\n")
        for gid, tx, spn, contigs in genomes:
            fp = gd / f"{gid}.fa"
            _write_fa(fp, contigs)
            gbp = sum(len(c) for _, c in contigs)
            mf.write(f"{gid}\t{fp}\t{tx}\t{tx}\t100\t10\tbacteria\t{gbp}\t{spn}\n")
            if tx not in seen_tx:
                seen_tx.add(tx)
                tf.write(
                    f"10\t1\tfamily\tFamA\n100\t10\tgenus\tGenA\n{tx}\t100\tspecies\t{spn}\n"
                )
    amr_fa = td / f"amr_{tag}.fa"
    _write_fa(amr_fa, amr_recs)
    ix = td / f"{tag}.lit"
    cmd = [
        _bin(),
        "build",
        "--manifest",
        str(mani),
        "--taxonomy",
        str(tax),
        "--amr",
        str(amr_fa),
        "--out",
        str(ix),
        "--threads",
        "2",
    ]
    if qdecoy:
        cmd.append("--query-side-decoys")
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    return ix


def _profile(
    ix: Path,
    r1: Path,
    r2: Path,
    od: Path,
    *,
    threads: int = 2,
    mode: str = "mmap",
) -> dict[str, dict[str, str]]:
    od.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            _bin(),
            "profile",
            "--index",
            str(ix),
            "--r1",
            str(r1),
            "--r2",
            str(r2),
            "--out-dir",
            str(od),
            "--threads",
            str(threads),
            "--index-mode",
            mode,
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    rows: dict[str, dict[str, str]] = {}
    with open(od / "amr.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rows[row["gene_symbol"]] = row
    return rows


def test_single_species_chimera_null_unlinked_and_preserves_true_chr_amr(tmp_path: Path):
    """Single-species PE chimera nulls stay unlinked at 0.5%, 2%, and 5% chimera rates
    (including exact integer counts where IEEE-754 1-(2N*(1/2N))^2 != 0), while true
    chromosomal AMR genes (1 kb and 3.5 kb) remain host_linked."""
    rng = random.Random(42)
    amr1k = _rseq(rng, 1000)
    amr3k = _rseq(rng, 3500)
    blax = _rseq(rng, 1000)
    amr_recs = [
        ("A1|S1|1|1|amr1k|amr1k|BETA", amr1k),
        ("A2|S2|1|1|amr3k|amr3k|BETA", amr3k),
        ("A3|S3|1|1|blaX|blaX|BETA", blax),
    ]
    plasmid_unidx = _rseq(rng, 2500) + blax + _rseq(rng, 2500)
    chr300 = _rseq(rng, 80000) + amr1k + _rseq(rng, 100000) + amr3k + _rseq(rng, 115500)
    ix = _build_index(tmp_path, "chr300", [("G1", 1001, "SpA", [("c1", chr300)])], amr_recs)

    for rate in (0.005, 0.02, 0.05):
        pairs = _inject_chimeras(
            rng,
            _sample_pe_circular(rng, chr300, 20000)
            + _sample_pe_circular(rng, plasmid_unidx, 4000),
            rate,
        )
        f1, f2 = _write_pe(tmp_path, f"mix_{int(rate * 1000)}", pairs)
        rows = _profile(ix, f1, f2, tmp_path / f"out_{int(rate * 1000)}", threads=4)
        assert rows["blaX"]["linkage_class"] == "unlinked"
        assert rows["blaX"]["host_species_taxid"] == "0"
        assert int(rows["blaX"]["host_linkage_reads"]) == 0
        assert float(rows["blaX"]["host_posterior"]) == 0.0
        for g in ("amr1k", "amr3k"):
            assert rows[g]["linkage_class"] == "host_linked"
            assert rows[g]["host_species_taxid"] == "1001"


def test_single_species_high_copy_plasmid_and_multi_strain_chimera_null(tmp_path: Path):
    """Within-species occupancy MLE stays calibrated under 90%-read high-copy plasmid
    coverage skew and under multi-strain single-species indexes with strain inversions."""
    rng = random.Random(107)
    blax = _rseq(rng, 1000)
    amr_recs = [("A3|S3|1|1|blaX|blaX|BETA", blax)]
    plasmid_unidx = _rseq(rng, 2500) + blax + _rseq(rng, 2500)

    # (a) 90%-read high-copy indexed plasmid + 300 kb chromosome, 2% chimeras
    chr300 = _rseq(rng, 300000)
    hc_plas = _rseq(rng, 6000)
    ix_hc = _build_index(
        tmp_path, "hc", [("G1", 1001, "SpA", [("chr", chr300), ("plas", hc_plas)])], amr_recs
    )
    p_hc = _inject_chimeras(
        rng,
        _sample_pe_circular(rng, chr300, 6000)
        + _sample_pe_circular(rng, hc_plas, 54000)
        + _sample_pe_circular(rng, plasmid_unidx, 6000),
        0.02,
    )
    f1, f2 = _write_pe(tmp_path, "hc", p_hc)
    rows_hc = _profile(ix_hc, f1, f2, tmp_path / "out_hc", threads=4)
    assert rows_hc["blaX"]["linkage_class"] == "unlinked"
    assert int(rows_hc["blaX"]["host_linkage_reads"]) == 0

    # (b) 2-strain single-species index (second strain 1.5% divergent + 100 kb inversion)
    st2 = _mutate(rng, chr300, 0.015)
    st2 = st2[:50000] + _rc(st2[50000:150000]) + st2[150000:]
    ix_ms = _build_index(
        tmp_path,
        "ms",
        [("G1", 1001, "SpA", [("c1", chr300)]), ("G2", 1001, "SpA", [("c1", st2)])],
        amr_recs,
    )
    p_ms = _inject_chimeras(
        rng,
        _sample_pe_circular(rng, chr300, 20000) + _sample_pe_circular(rng, plasmid_unidx, 4000),
        0.02,
    )
    f1m, f2m = _write_pe(tmp_path, "ms", p_ms)
    rows_ms = _profile(ix_ms, f1m, f2m, tmp_path / "out_ms", threads=4)
    assert rows_ms["blaX"]["linkage_class"] == "unlinked"
    assert int(rows_ms["blaX"]["host_linkage_reads"]) == 0


def test_single_species_saturated_small_genome_chimera_null_keeps_true_amr(tmp_path: Path):
    """When deep chimeras saturate all non-adjacent bin pairs on a small 16-bin genome,
    capping gamma by the raw FF/RR moment bound keeps embedded AMR host_linked while
    suppressing unindexed plasmid chimeras."""
    rng = random.Random(211)
    amr1k = _rseq(rng, 1000)
    blax = _rseq(rng, 1000)
    amr_recs = [
        ("A1|S1|1|1|amr1k|amr1k|BETA", amr1k),
        ("A3|S3|1|1|blaX|blaX|BETA", blax),
    ]
    tiny = _rseq(rng, 7000) + amr1k + _rseq(rng, 8000)
    plasmid_unidx = _rseq(rng, 2500) + blax + _rseq(rng, 2500)
    ix = _build_index(tmp_path, "tiny", [("G1", 1001, "SpA", [("c1", tiny)])], amr_recs)
    pairs = _inject_chimeras(
        rng,
        _sample_pe_circular(rng, tiny, 36000) + _sample_pe_circular(rng, plasmid_unidx, 4000),
        0.02,
    )
    f1, f2 = _write_pe(tmp_path, "tiny", pairs)
    rows = _profile(ix, f1, f2, tmp_path / "out_tiny", threads=4)
    assert rows["blaX"]["linkage_class"] == "unlinked"
    assert rows["amr1k"]["linkage_class"] == "host_linked"
    assert rows["amr1k"]["host_species_taxid"] == "1001"


@pytest.mark.parametrize("qdecoy", [False, True])
def test_single_species_chimera_strict_invariance(tmp_path: Path, qdecoy: bool):
    """1t == 4t == 16t, mmap == stream, FIFO, read rename, read shuffle, and mate swap
    are 100% byte-identical across all 4 TSVs on a single-species chimeric sample."""
    rng = random.Random(307)
    amr1k = _rseq(rng, 1000)
    blax = _rseq(rng, 1000)
    amr_recs = [
        ("A1|S1|1|1|amr1k|amr1k|BETA", amr1k),
        ("A3|S3|1|1|blaX|blaX|BETA", blax),
    ]
    chr200 = _rseq(rng, 95000) + amr1k + _rseq(rng, 104000)
    plasmid_unidx = _rseq(rng, 2500) + blax + _rseq(rng, 2500)
    ix = _build_index(
        tmp_path, f"inv_{int(qdecoy)}", [("G1", 1001, "SpA", [("c1", chr200)])], amr_recs, qdecoy=qdecoy
    )
    pairs = _inject_chimeras(
        rng,
        _sample_pe_circular(rng, chr200, 15000) + _sample_pe_circular(rng, plasmid_unidx, 3500),
        0.02,
    )
    f1, f2 = _write_pe(tmp_path, "orig", pairs, prefix="orig")

    od_ref = tmp_path / "ref_1t_mmap"
    rows_ref = _profile(ix, f1, f2, od_ref, threads=1, mode="mmap")
    assert rows_ref["blaX"]["linkage_class"] == "unlinked"
    assert rows_ref["amr1k"]["linkage_class"] == "host_linked"
    ref_bytes = {fn: (od_ref / fn).read_bytes() for fn in FILES}

    # Multi-thread and stream invariance
    for threads, mode in ((4, "mmap"), (16, "mmap"), (1, "stream"), (4, "stream")):
        od = tmp_path / f"t{threads}_{mode}"
        _profile(ix, f1, f2, od, threads=threads, mode=mode)
        for fn in FILES:
            assert (od / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch for {threads}t {mode}"

    # Read rename invariance
    rn1, rn2 = _write_pe(tmp_path, "rename", pairs, prefix="renamed_read_id_")
    od_rn = tmp_path / "rename"
    _profile(ix, rn1, rn2, od_rn, threads=4, mode="mmap")
    for fn in FILES:
        assert (od_rn / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch after read rename"

    # Read-order shuffle invariance
    shuf_pairs = list(pairs)
    random.Random(999).shuffle(shuf_pairs)
    sf1, sf2 = _write_pe(tmp_path, "shuf", shuf_pairs, prefix="shuf")
    od_shuf = tmp_path / "shuf"
    _profile(ix, sf1, sf2, od_shuf, threads=4, mode="mmap")
    for fn in FILES:
        assert (od_shuf / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch after read shuffle"

    # Mate swap (R1 <-> R2) invariance
    od_swap = tmp_path / "swap"
    _profile(ix, f2, f1, od_swap, threads=4, mode="mmap")
    for fn in FILES:
        assert (od_swap / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch after mate swap"

    # Non-seekable FIFO input invariance
    fifo1, fifo2 = tmp_path / "in1.fifo", tmp_path / "in2.fifo"
    os.mkfifo(fifo1)
    os.mkfifo(fifo2)
    b1, b2 = f1.read_bytes(), f2.read_bytes()
    errs: list[BaseException] = []

    def _feed(dst: Path, data: bytes) -> None:
        try:
            with open(dst, "wb") as fp:
                fp.write(data)
        except BaseException as exc:
            errs.append(exc)

    t1 = threading.Thread(target=_feed, args=(fifo1, b1), daemon=True)
    t2 = threading.Thread(target=_feed, args=(fifo2, b2), daemon=True)
    t1.start()
    t2.start()
    od_fifo = tmp_path / "fifo"
    _profile(ix, fifo1, fifo2, od_fifo, threads=4, mode="stream")
    t1.join(timeout=10)
    t2.join(timeout=10)
    assert not errs
    for fn in FILES:
        assert (od_fifo / fn).read_bytes() == ref_bytes[fn], f"{fn} mismatch for FIFO stream"


def test_clean_single_species_clinical_isolates_no_false_suppression(tmp_path: Path):
    """Clean 0%-chimera single-species isolates (circular chr, 200-contig randomly
    oriented draft, 98%-ANI divergent genome with inversions/deletions/repeats/broad inserts,
    and 90%-read inverted high-copy plasmid) retain full chromosomal AMR linkage."""
    rng = random.Random(509)
    amr1k = _rseq(rng, 1000)
    amr3k = _rseq(rng, 3500)
    amr_recs = [
        ("A1|S1|1|1|amr1k|amr1k|BETA", amr1k),
        ("A2|S2|1|1|amr3k|amr3k|BETA", amr3k),
    ]

    # (a) 200-contig randomly oriented draft assembly (1 Mb, 20x depth)
    chr1m = _rseq(rng, 300000) + amr1k + _rseq(rng, 350000) + amr3k + _rseq(rng, 345500)
    step = len(chr1m) // 200
    contigs = []
    for ci in range(200):
        seg = chr1m[ci * step : (ci + 1) * step if ci < 199 else len(chr1m)]
        if rng.random() < 0.5:
            seg = _rc(seg)
        contigs.append((f"ctg{ci}", seg))
    ix_draft = _build_index(tmp_path, "draft200", [("G1", 1001, "SpA", contigs)], amr_recs)
    f1, f2 = _write_pe(tmp_path, "draft200", _sample_pe_circular(rng, chr1m, 65000))
    rows_draft = _profile(ix_draft, f1, f2, tmp_path / "out_draft200", threads=4)
    for g in ("amr1k", "amr3k"):
        assert rows_draft[g]["linkage_class"] == "host_linked"

    # (b) 98% ANI isolate + 2 inversions + 5 deletions + 7x inverted rRNA + 10x IS + broad inserts
    rrna = _rseq(rng, 5000)
    is_el = _rseq(rng, 1200)
    parts = [_rseq(rng, 40000)]
    for k in range(7):
        blk = _mutate(rng, rrna, 0.002)
        parts.append(_rc(blk) if k % 2 == 1 else blk)
        parts.append(_rseq(rng, 50000))
    parts[3] = parts[3][:15000] + amr1k + parts[3][16000:]
    parts[6] = parts[6][:15000] + amr3k + parts[6][18500:]
    for k in range(10):
        blk = _mutate(rng, is_el, 0.002)
        parts.append(_rc(blk) if k % 2 == 1 else blk)
        parts.append(_rseq(rng, 30000))
    ref_sv = "".join(parts)
    s_sv = ref_sv[:5000] + _rc(ref_sv[5000:40000]) + ref_sv[40000:]
    s_sv = s_sv[:550000] + _rc(s_sv[550000:590000]) + s_sv[590000:]
    for off in (680000, 640000, 500000, 460000, 420000):
        s_sv = s_sv[:off] + s_sv[off + 4000 :]
    p1 = s_sv.find(amr1k)
    p3 = s_sv.find(amr3k)
    mut_s = list(_mutate(rng, s_sv, 0.02))
    mut_s[p1 : p1 + len(amr1k)] = list(amr1k)
    mut_s[p3 : p3 + len(amr3k)] = list(amr3k)
    s_sv = "".join(mut_s)
    ix_sv = _build_index(tmp_path, "sv", [("G1", 1001, "SpA", [("c1", ref_sv)])], amr_recs)
    f1s, f2s = _write_pe(
        tmp_path, "sv", _sample_pe_circular(rng, s_sv, 35000, ins_mean=500, ins_sd=300)
    )
    rows_sv = _profile(ix_sv, f1s, f2s, tmp_path / "out_sv", threads=4)
    for g in ("amr1k", "amr3k"):
        assert rows_sv[g]["linkage_class"] == "host_linked"

    # (c) 90%-read inverted high-copy indexed plasmid + 300 kb chr
    chr300 = _rseq(rng, 80000) + amr1k + _rseq(rng, 100000) + amr3k + _rseq(rng, 115500)
    hc_ref = _rseq(rng, 6000)
    hc_inv = hc_ref[:1500] + _rc(hc_ref[1500:4500]) + hc_ref[4500:]
    ix_hc = _build_index(
        tmp_path, "hc_clean", [("G1", 1001, "SpA", [("chr", chr300), ("plas", hc_ref)])], amr_recs
    )
    f1h, f2h = _write_pe(
        tmp_path,
        "hc_clean",
        _sample_pe_circular(rng, chr300, 20000) + _sample_pe_circular(rng, hc_inv, 180000),
    )
    rows_hc = _profile(ix_hc, f1h, f2h, tmp_path / "out_hc_clean", threads=4)
    for g in ("amr1k", "amr3k"):
        assert rows_hc[g]["linkage_class"] == "host_linked"
