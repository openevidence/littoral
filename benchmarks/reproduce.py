#!/usr/bin/env python3
"""Self-contained public reproducibility suite for LITTORAL.

Modes
-----
Quick (< 60 s, offline, zero manual setup):
    python3 benchmarks/reproduce.py --quick

Full public open benchmarks (downloads public ENA Zymo mocks + NCBI RefSeq
reference genomes into --data-dir, runs LITTORAL + optional incumbents on PATH,
and verifies all 5 negative-control / invariance classes):
    python3 benchmarks/reproduce.py --all --data-dir ./data
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# Public ENA read-run accessions for the 9 real ZymoBIOMICS mock communities
# reported in README.md (Illumina, PacBio HiFi, and Oxford Nanopore).
PUBLIC_ZYMO_MOCKS: List[Dict[str, object]] = [
    {"accession": "ERR11422908", "platform": "illumina_pe", "kit": "D6300", "layout": "paired"},
    {"accession": "SRR12324253", "platform": "illumina_pe", "kit": "D6300", "layout": "paired"},
    {"accession": "SRR12829161", "platform": "illumina_pe", "kit": "D6300", "layout": "paired"},
    {"accession": "SRR14493011", "platform": "illumina_pe", "kit": "D6300", "layout": "paired"},
    {"accession": "SRR15702472", "platform": "illumina_pe", "kit": "D6300", "layout": "paired"},
    {"accession": "SRR28476582", "platform": "ont", "kit": "D6300", "layout": "single"},
    {"accession": "SRR29111775", "platform": "ont", "kit": "D6300", "layout": "single"},
    {"accession": "SRR32629729", "platform": "illumina_pe", "kit": "D6300", "layout": "paired"},
    {"accession": "SRR32632475", "platform": "hifi", "kit": "D6300", "layout": "single"},
]

# Public NCBI RefSeq representative genomes for the 10-species ZymoBIOMICS D6300
# standard (8 bacteria + 2 yeasts), fetched via official NCBI Datasets / FTP API.
PUBLIC_ZYMO_GENOMES: List[Dict[str, str]] = [
    {"taxid": "1423", "species": "Bacillus subtilis", "accession": "GCF_000009045.1"},
    {"taxid": "1351", "species": "Enterococcus faecalis", "accession": "GCF_000393015.1"},
    {"taxid": "562", "species": "Escherichia coli", "accession": "GCF_000005845.2"},
    {"taxid": "1613", "species": "Limosilactobacillus fermentum", "accession": "GCF_000159215.1"},
    {"taxid": "1639", "species": "Listeria monocytogenes", "accession": "GCF_000196035.1"},
    {"taxid": "287", "species": "Pseudomonas aeruginosa", "accession": "GCF_000006765.1"},
    {"taxid": "28901", "species": "Salmonella enterica", "accession": "GCF_000006945.2"},
    {"taxid": "1280", "species": "Staphylococcus aureus", "accession": "GCF_000013425.1"},
    {"taxid": "4932", "species": "Saccharomyces cerevisiae", "accession": "GCF_000146045.2"},
    {"taxid": "5207", "species": "Cryptococcus neoformans", "accession": "GCF_000149245.1"},
]

ZYMO_D6300_TAXIDS = {g["taxid"] for g in PUBLIC_ZYMO_GENOMES}
ENA_API = "https://www.ebi.ac.uk/ena/portal/api/filereport"


def _find_littoral_cmd() -> List[str]:
    exe = shutil.which("littoral")
    if exe:
        return [exe]
    return [sys.executable, "-m", "littoral.cli"]


def _run(cmd: Sequence[str], cwd: Optional[Path] = None) -> Tuple[float, float, str]:
    """Run command, returning (wall_s, peak_rss_mb, stdout)."""
    t0 = time.monotonic()
    # Measure child peak RSS cleanly via /usr/bin/time -v when available, else resource.
    time_bin = shutil.which("/usr/bin/time") or shutil.which("time")
    if time_bin and Path(time_bin).name == "time" and os.name == "posix":
        proc = subprocess.run(
            [time_bin, "-v", *cmd],
            cwd=str(cwd) if cwd else None,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        wall = time.monotonic() - t0
        rss_mb = 0.0
        for line in proc.stderr.splitlines():
            if "Maximum resident set size" in line:
                try:
                    rss_mb = int(line.split(":")[-1].strip()) / 1024.0
                except ValueError:
                    pass
        if proc.returncode != 0:
            raise RuntimeError(
                f"Command failed (exit {proc.returncode}): {' '.join(cmd)}\n{proc.stderr[-2000:]}"
            )
        return wall, rss_mb, proc.stdout

    proc = subprocess.run(
        list(cmd),
        cwd=str(cwd) if cwd else None,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    wall = time.monotonic() - t0
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (exit {proc.returncode}): {' '.join(cmd)}\n{proc.stderr[-2000:]}"
        )
    return wall, 0.0, proc.stdout


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _make_dna(rng: random.Random, length: int, gc: float = 0.5) -> str:
    p_gc = gc / 2.0
    p_at = (1.0 - gc) / 2.0
    bases = ["A", "C", "G", "T"]
    weights = [p_at, p_gc, p_gc, p_at]
    return "".join(rng.choices(bases, weights=weights, k=length))


def _write_fasta(path: Path, records: Sequence[Tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


def _write_fastq_gz(path: Path, reads: Sequence[Tuple[str, str]]) -> None:
    with gzip.open(path, "wt", encoding="utf-8", compresslevel=1) as fh:
        for name, seq in reads:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def _sim_paired_reads(
    rng: random.Random,
    seq: str,
    n_pairs: int,
    read_len: int = 150,
    insert_len: int = 350,
    prefix: str = "r",
    error_rate: float = 0.002,
) -> Tuple[List[Tuple[str, str]], List[Tuple[str, str]]]:
    r1_out: List[Tuple[str, str]] = []
    r2_out: List[Tuple[str, str]] = []
    max_start = max(1, len(seq) - insert_len - 1)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}

    def mutate(s: str) -> str:
        if error_rate <= 0.0:
            return s
        chars = list(s)
        for i, ch in enumerate(chars):
            if rng.random() < error_rate and ch in alts:
                chars[i] = rng.choice(alts[ch])
        return "".join(chars)

    for i in range(n_pairs):
        pos = rng.randint(0, max_start)
        frag = seq[pos : pos + insert_len]
        if rng.random() < 0.5:
            s1 = mutate(frag[:read_len])
            s2 = mutate(_revcomp(frag[-read_len:]))
        else:
            s1 = mutate(_revcomp(frag[-read_len:]))
            s2 = mutate(frag[:read_len])
        r1_out.append((f"{prefix}_{i}/1", s1))
        r2_out.append((f"{prefix}_{i}/2", s2))
    return r1_out, r2_out


def _count_called_species(out_dir: Path) -> List[str]:
    sp_tsv = out_dir / "species.tsv"
    if not sp_tsv.exists():
        return []
    called: List[str] = []
    with open(sp_tsv, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if "species_taxid" in header:
            idx = header.index("species_taxid")
        elif "taxid" in header:
            idx = header.index("taxid")
        else:
            idx = 0
        called_idx = header.index("called") if "called" in header else None
        for line in fh:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if called_idx is not None and (called_idx >= len(cols) or cols[called_idx].strip() != "1"):
                continue
            called.append(cols[idx].strip())
    return called


def _four_tsv_sha256(out_dir: Path) -> Dict[str, str]:
    digests: Dict[str, str] = {}
    for name in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        p = out_dir / name
        digests[name] = hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else ""
    return digests


def run_quick(data_dir: Path, out_json: Path, threads: int) -> Dict[str, object]:
    """Run fast (< 60 s) offline self-contained verification covering:
    - native --genomes-dir + --gtdb-taxonomy index build
    - multi-species detection + kreport/mpa/cami + PE --emit-unclassified + --samples cohort
    - all 5 null & invariance classes (random/GC-gradient, shuffle/RC, 1t==Nt & mmap==stream,
      mate-swap R1<->R2, and 3-size constant-density structureless ladder).
    """
    t_start = time.monotonic()
    cmd_base = _find_littoral_cmd()
    rng = random.Random(20261229)

    with tempfile.TemporaryDirectory(prefix="littoral_repro_quick_") as tmp:
        work = Path(tmp)
        genomes_dir = work / "genomes"
        genomes_dir.mkdir()

        # 4 synthetic microbial genomes (650 kb each) + 1 synthetic host contig (400 kb)
        seqs: Dict[str, str] = {}
        gtdb_rows: List[str] = []
        species_defs = [
            ("GCF_000000001.1", 0.42, "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus alpha"),
            ("GCF_000000002.1", 0.51, "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia beta"),
            ("GCF_000000003.1", 0.62, "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae;g__Pseudomonas;s__Pseudomonas gamma"),
            ("GCF_000000004.1", 0.36, "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Staphylococcaceae;g__Staphylococcus;s__Staphylococcus delta"),
        ]
        for acc, gc, lineage in species_defs:
            seq = _make_dna(rng, 650_000, gc=gc)
            seqs[acc] = seq
            _write_fasta(genomes_dir / f"{acc}.fna", [(f"{acc}_chr1", seq)])
            gtdb_rows.append(f"{acc}\t{lineage}\n")

        gtdb_tsv = work / "gtdb_taxonomy.tsv"
        gtdb_tsv.write_text("".join(gtdb_rows), encoding="utf-8")

        host_seq = _make_dna(rng, 400_000, gc=0.41)
        host_fa = work / "host.fa"
        _write_fasta(host_fa, [("host_chr1", host_seq)])

        index_path = work / "quick.lit"
        build_s, build_rss, _ = _run(
            [
                *cmd_base,
                "build",
                "--genomes-dir",
                str(genomes_dir),
                "--gtdb-taxonomy",
                str(gtdb_tsv),
                "--host",
                str(host_fa),
                "--threads",
                str(threads),
                "--out",
                str(index_path),
            ]
        )

        # Positive community: species 1 (2,000 pairs) + species 2 (1,200 pairs) + host (500 pairs) + unmapped (300 pairs)
        r1_a, r2_a = _sim_paired_reads(rng, seqs["GCF_000000001.1"], 2000, prefix="sp1")
        r1_b, r2_b = _sim_paired_reads(rng, seqs["GCF_000000002.1"], 1200, prefix="sp2")
        r1_h, r2_h = _sim_paired_reads(rng, host_seq, 500, prefix="host")
        r1_u = [(f"unk_{i}/1", _make_dna(rng, 150, 0.5)) for i in range(300)]
        r2_u = [(f"unk_{i}/2", _make_dna(rng, 150, 0.5)) for i in range(300)]
        pos_r1 = r1_a + r1_b + r1_h + r1_u
        pos_r2 = r2_a + r2_b + r2_h + r2_u

        pos_r1_fq = work / "pos_R1.fastq.gz"
        pos_r2_fq = work / "pos_R2.fastq.gz"
        _write_fastq_gz(pos_r1_fq, pos_r1)
        _write_fastq_gz(pos_r2_fq, pos_r2)

        # 1. Positive profile (mmap, Nt) with standard formats + PE unclassified + nonhost
        out_mmap = work / "out_mmap"
        prof_s, prof_rss, _ = _run(
            [
                *cmd_base,
                "profile",
                "--index",
                str(index_path),
                "--r1",
                str(pos_r1_fq),
                "--r2",
                str(pos_r2_fq),
                "--index-mode",
                "mmap",
                "--threads",
                str(threads),
                "--format",
                "all",
                "--emit-unclassified",
                "--emit-nonhost",
                "--out-dir",
                str(out_mmap),
            ]
        )
        called_pos = _count_called_species(out_mmap)
        formats_ok = all(
            (out_mmap / fn).exists() and (out_mmap / fn).stat().st_size > 0
            for fn in (
                "report.kreport",
                "profile.mpa",
                "profile.cami",
                "unclassified_R1.fastq.gz",
                "unclassified_R2.fastq.gz",
                "nonhost_R1.fastq.gz",
                "nonhost_R2.fastq.gz",
            )
        )
        hash_mmap = _four_tsv_sha256(out_mmap)

        # 2. Stream parity + 1-thread parity
        out_stream = work / "out_stream"
        _run(
            [
                *cmd_base,
                "profile",
                "--index",
                str(index_path),
                "--r1",
                str(pos_r1_fq),
                "--r2",
                str(pos_r2_fq),
                "--index-mode",
                "stream",
                "--threads",
                str(threads),
                "--out-dir",
                str(out_stream),
            ]
        )
        out_1t = work / "out_1t"
        _run(
            [
                *cmd_base,
                "profile",
                "--index",
                str(index_path),
                "--r1",
                str(pos_r1_fq),
                "--r2",
                str(pos_r2_fq),
                "--index-mode",
                "mmap",
                "--threads",
                "1",
                "--out-dir",
                str(out_1t),
            ]
        )
        mmap_eq_stream = hash_mmap == _four_tsv_sha256(out_stream)
        threads_eq = hash_mmap == _four_tsv_sha256(out_1t)

        # 3. Class 2 (Read-order shuffle + reverse complement) & Class 4 (Mate swap R1 <-> R2)
        order = list(range(len(pos_r1)))
        rng.shuffle(order)
        shuf_r1_fq = work / "shuf_R1.fastq.gz"
        shuf_r2_fq = work / "shuf_R2.fastq.gz"
        _write_fastq_gz(shuf_r1_fq, [pos_r1[i] for i in order])
        _write_fastq_gz(shuf_r2_fq, [pos_r2[i] for i in order])
        out_shuf = work / "out_shuf"
        _run(
            [
                *cmd_base,
                "profile",
                "--index",
                str(index_path),
                "--r1",
                str(shuf_r1_fq),
                "--r2",
                str(shuf_r2_fq),
                "--threads",
                str(threads),
                "--out-dir",
                str(out_shuf),
            ]
        )
        shuffle_eq = hash_mmap == _four_tsv_sha256(out_shuf)

        out_swap = work / "out_swap"
        _run(
            [
                *cmd_base,
                "profile",
                "--index",
                str(index_path),
                "--r1",
                str(pos_r2_fq),
                "--r2",
                str(pos_r1_fq),
                "--threads",
                str(threads),
                "--out-dir",
                str(out_swap),
            ]
        )
        mate_swap_eq = hash_mmap == _four_tsv_sha256(out_swap)

        # Single-end reverse-complement invariance
        se_fwd = work / "se_fwd.fastq.gz"
        se_rc = work / "se_rc.fastq.gz"
        _write_fastq_gz(se_fwd, r1_a)
        _write_fastq_gz(se_rc, [(n, _revcomp(s)) for n, s in r1_a])
        out_se_fwd = work / "out_se_fwd"
        out_se_rc = work / "out_se_rc"
        _run([*cmd_base, "profile", "--index", str(index_path), "--r1", str(se_fwd), "--threads", str(threads), "--out-dir", str(out_se_fwd)])
        _run([*cmd_base, "profile", "--index", str(index_path), "--r1", str(se_rc), "--threads", str(threads), "--out-dir", str(out_se_rc)])
        rc_eq = _four_tsv_sha256(out_se_fwd) == _four_tsv_sha256(out_se_rc)

        # 4. Cohort mode (--samples) parity vs single-sample profile
        samples_tsv = work / "samples.tsv"
        cohort_dir = work / "cohort"
        samples_tsv.write_text(
            f"sample_id\tr1\tr2\n"
            f"s_pos\t{pos_r1_fq}\t{pos_r2_fq}\n"
            f"s_shuf\t{shuf_r1_fq}\t{shuf_r2_fq}\n",
            encoding="utf-8",
        )
        _run(
            [
                *cmd_base,
                "profile",
                "--index",
                str(index_path),
                "--samples",
                str(samples_tsv),
                "--threads",
                str(threads),
                "--out-dir",
                str(cohort_dir),
            ]
        )
        cohort_eq = (
            hash_mmap == _four_tsv_sha256(cohort_dir / "s_pos")
            and hash_mmap == _four_tsv_sha256(cohort_dir / "s_shuf")
        )

        # 5. Class 1 (Depth/GC-gradient + host-only null) & Class 5 (3-size structureless ladder)
        null_fps: Dict[str, int] = {}
        # Host-only null
        h_r1, h_r2 = _sim_paired_reads(rng, host_seq, 5000, prefix="hostonly")
        h_r1_fq, h_r2_fq = work / "host_R1.fastq.gz", work / "host_R2.fastq.gz"
        _write_fastq_gz(h_r1_fq, h_r1)
        _write_fastq_gz(h_r2_fq, h_r2)
        out_h = work / "null_host"
        _run([*cmd_base, "profile", "--index", str(index_path), "--r1", str(h_r1_fq), "--r2", str(h_r2_fq), "--threads", str(threads), "--out-dir", str(out_h)])
        null_fps["class1_host_only_5k"] = len(_count_called_species(out_h))

        # GC-gradient null (20% -> 80% GC)
        gc_reads = [(f"gc_{i}", _make_dna(rng, 150, gc=0.2 + 0.6 * (i / 9999.0))) for i in range(10000)]
        gc_fq = work / "null_gc.fastq.gz"
        _write_fastq_gz(gc_fq, gc_reads)
        out_gc = work / "null_gc"
        _run([*cmd_base, "profile", "--index", str(index_path), "--r1", str(gc_fq), "--threads", str(threads), "--out-dir", str(out_gc)])
        null_fps["class1_gc_gradient_10k"] = len(_count_called_species(out_gc))

        # 3-size structureless constant-density ladder (5k, 15k, 40k)
        for n_reads in (5000, 15000, 40000):
            r_fq = work / f"null_rand_{n_reads}.fastq.gz"
            _write_fastq_gz(r_fq, [(f"rnd_{i}", _make_dna(rng, 150, 0.5)) for i in range(n_reads)])
            out_r = work / f"null_rand_{n_reads}"
            _run([*cmd_base, "profile", "--index", str(index_path), "--r1", str(r_fq), "--threads", str(threads), "--out-dir", str(out_r)])
            null_fps[f"class5_structureless_{n_reads}"] = len(_count_called_species(out_r))

    total_null_fps = sum(null_fps.values())
    passed = (
        len(called_pos) == 2
        and formats_ok
        and mmap_eq_stream
        and threads_eq
        and shuffle_eq
        and mate_swap_eq
        and rc_eq
        and cohort_eq
        and total_null_fps == 0
    )

    summary: Dict[str, object] = {
        "mode": "quick",
        "passed": passed,
        "wall_s": round(time.monotonic() - t_start, 2),
        "build_s": round(build_s, 2),
        "build_rss_mb": round(build_rss, 1),
        "profile_s": round(prof_s, 2),
        "profile_rss_mb": round(prof_rss, 1),
        "positive_called_species": len(called_pos),
        "positive_expected_species": 2,
        "formats_and_emit_ok": formats_ok,
        "invariance": {
            "mmap_eq_stream": mmap_eq_stream,
            "threads_1_eq_N": threads_eq,
            "read_shuffle_eq": shuffle_eq,
            "mate_swap_eq": mate_swap_eq,
            "revcomp_eq": rc_eq,
            "cohort_eq_single": cohort_eq,
        },
        "null_false_calls": null_fps,
        "total_null_false_calls": total_null_fps,
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print("\n=== LITTORAL Quick Reproducibility Check ===")
    print(f"Status:                 {'PASS' if passed else 'FAIL'} ({summary['wall_s']} s)")
    print(f"Positive detection:     {len(called_pos)}/2 species called | kreport/mpa/cami/PE-emit: {formats_ok}")
    print(f"Exact 4-TSV parity:     mmap==stream={mmap_eq_stream} | 1t=={threads}t={threads_eq} | shuffle={shuffle_eq} | mate_swap={mate_swap_eq} | RC={rc_eq} | cohort={cohort_eq}")
    print(f"5-class null FPs:       {total_null_fps} ({null_fps})")
    print(f"JSON summary written:   {out_json}")
    if not passed:
        sys.exit(1)
    return summary


def _download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"  downloading {url} -> {dest.name}")
    req = urllib.request.Request(url, headers={"User-Agent": "littoral-reproduce/1.2.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(tmp, "wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    tmp.replace(dest)
    return dest


def _ena_fastq_urls(accession: str) -> List[str]:
    url = f"{ENA_API}?accession={accession}&result=read_run&fields=fastq_ftp&format=tsv"
    req = urllib.request.Request(url, headers={"User-Agent": "littoral-reproduce/1.2.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        lines = resp.read().decode("utf-8").strip().splitlines()
    if len(lines) < 2:
        raise RuntimeError(f"ENA returned no FASTQ URLs for {accession}")
    fields = lines[1].split("\t")
    ftp_field = fields[-1].strip()
    return [f"https://{u.lstrip('/')}" for u in ftp_field.split(";") if u.strip()]


def _ncbi_refseq_fna_url(accession: str) -> str:
    # Query official NCBI Datasets v2 API for the genomic FASTA URL, falling back to RefSeq FTP listing.
    api_url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/dataset_report"
    req = urllib.request.Request(api_url, headers={"User-Agent": "littoral-reproduce/1.2.0", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        report = json.loads(resp.read().decode("utf-8"))
    reports = report.get("reports", [])
    if not reports:
        raise RuntimeError(f"NCBI Datasets returned no report for {accession}")
    asm_name = reports[0]["assembly_info"]["assembly_name"].replace(" ", "_")
    prefix = accession[:3]
    d1, d2, d3 = accession[4:7], accession[7:10], accession[10:13]
    stem = f"{accession}_{asm_name}"
    return f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{prefix}/{d1}/{d2}/{d3}/{stem}/{stem}_genomic.fna.gz"


def _f1_score(called: set, truth: set) -> float:
    if not called and not truth:
        return 1.0
    if not called or not truth:
        return 0.0
    tp = len(called & truth)
    prec = tp / len(called)
    rec = tp / len(truth)
    return 2.0 * prec * rec / (prec + rec) if (prec + rec) > 0.0 else 0.0


def run_all(data_dir: Path, out_json: Path, threads: int, max_mocks: Optional[int]) -> Dict[str, object]:
    """Download public ENA Zymo mock reads and NCBI RefSeq reference assemblies,
    run LITTORAL (mmap + stream) and any optional incumbents on PATH (sylph),
    verify all 5 null classes, and write a clean JSON + Markdown table summary.
    """
    cmd_base = _find_littoral_cmd()
    data_dir.mkdir(parents=True, exist_ok=True)
    genomes_dir = data_dir / "refseq_zymo"
    reads_dir = data_dir / "ena_reads"
    out_root = data_dir / "results"
    out_root.mkdir(parents=True, exist_ok=True)

    # 1. Run quick 5-class null & invariance certification first
    quick_summary = run_quick(data_dir, out_root / "reproduce_quick.json", threads=threads)

    # 2. Download public NCBI RefSeq ZymoBIOMICS reference genomes
    print("\n=== Downloading public NCBI RefSeq ZymoBIOMICS reference genomes ===")
    manifest_rows = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
    ]
    tax_rows = ["taxid\tparent_taxid\trank\tname\n", "1\t1\tno rank\troot\n"]
    genome_paths: List[Path] = []
    for g in PUBLIC_ZYMO_GENOMES:
        fna_gz = genomes_dir / f"{g['accession']}.fna.gz"
        if not fna_gz.exists():
            url = _ncbi_refseq_fna_url(g["accession"])
            _download_file(url, fna_gz)
        genome_paths.append(fna_gz)
        # Compute genome_bp directly from downloaded file
        bp = 0
        with gzip.open(fna_gz, "rt", encoding="utf-8") as fh:
            for line in fh:
                if not line.startswith(">"):
                    bp += len(line.strip())
        grp = "fungi" if g["taxid"] in ("4932", "5207") else "bacteria"
        manifest_rows.append(
            f"{g['accession']}\t{fna_gz.resolve()}\t{g['taxid']}\t{g['taxid']}\t0\t0\t{grp}\t{bp}\t{g['species']}\n"
        )
        tax_rows.append(f"{g['taxid']}\t1\tspecies\t{g['species']}\n")

    manifest_tsv = data_dir / "zymo_manifest.tsv"
    taxonomy_tsv = data_dir / "zymo_taxonomy.tsv"
    manifest_tsv.write_text("".join(manifest_rows), encoding="utf-8")
    taxonomy_tsv.write_text("".join(tax_rows), encoding="utf-8")

    # 3. Build LITTORAL index
    lit_index = data_dir / "zymo_public.lit"
    print("\n=== Building LITTORAL index ===")
    lit_build_s, lit_build_rss, _ = _run(
        [
            *cmd_base,
            "build",
            "--manifest",
            str(manifest_tsv),
            "--taxonomy",
            str(taxonomy_tsv),
            "--threads",
            str(threads),
            "--out",
            str(lit_index),
        ]
    )

    # Optional incumbent: sylph
    sylph_bin = shutil.which("sylph")
    sylph_db = data_dir / "zymo_public.syldb"
    if sylph_bin:
        print("Found optional incumbent `sylph` on PATH — building matched Sylph database...")
        _run([sylph_bin, "sketch", "-t", str(threads), "-o", str(data_dir / "zymo_public"), *[str(p) for p in genome_paths]])
    else:
        print("Note: optional incumbent `sylph` not found on PATH (install via `conda install -c bioconda sylph` to include side-by-side Sylph timings/F1).")

    # 4. Download & profile public ENA Zymo mock communities
    mocks = PUBLIC_ZYMO_MOCKS[:max_mocks] if max_mocks else PUBLIC_ZYMO_MOCKS
    rows: List[Dict[str, object]] = []
    print(f"\n=== Profiling {len(mocks)} public ENA Zymo mock communities ===")
    def _select_ena_urls(urls: Sequence[str]) -> Tuple[str, Optional[str]]:
        r1_u = next((u for u in urls if u.endswith("_1.fastq.gz") or u.endswith("_1.fq.gz")), None)
        r2_u = next((u for u in urls if u.endswith("_2.fastq.gz") or u.endswith("_2.fq.gz")), None)
        if r1_u and r2_u:
            return r1_u, r2_u
        return urls[0], None

    for m in mocks:
        acc = str(m["accession"])
        u1, u2 = _select_ena_urls(_ena_fastq_urls(acc))
        r1 = _download_file(u1, reads_dir / acc / Path(u1).name)
        r2 = _download_file(u2, reads_dir / acc / Path(u2).name) if u2 else None

        row: Dict[str, object] = {"accession": acc, "platform": m["platform"]}
        for mode in ("mmap", "stream"):
            od = out_root / f"{acc}_{mode}"
            args = [*cmd_base, "profile", "--index", str(lit_index), "--r1", str(r1), "--index-mode", mode, "--threads", str(threads), "--out-dir", str(od)]
            if r2 is not None:
                args += ["--r2", str(r2)]
            wall_s, rss_mb, _ = _run(args)
            called = set(_count_called_species(od))
            row[f"littoral_{mode}_wall_s"] = round(wall_s, 2)
            row[f"littoral_{mode}_rss_mb"] = round(rss_mb, 1)
            row[f"littoral_{mode}_f1"] = round(_f1_score(called, ZYMO_D6300_TAXIDS), 4)
            row[f"littoral_{mode}_called"] = len(called)

        row["mmap_eq_stream"] = _four_tsv_sha256(out_root / f"{acc}_mmap") == _four_tsv_sha256(out_root / f"{acc}_stream")

        if sylph_bin and sylph_db.exists():
            s_out = out_root / f"{acc}_sylph.tsv"
            s_cmd = [sylph_bin, "profile", "-t", str(threads), str(sylph_db)]
            if r2 is not None:
                s_cmd += ["-1", str(r1), "-2", str(r2)]
            else:
                s_cmd += [str(r1)]
            s_wall, s_rss, s_stdout = _run(s_cmd)
            s_out.write_text(s_stdout, encoding="utf-8")
            row["sylph_wall_s"] = round(s_wall, 2)
            row["sylph_rss_mb"] = round(s_rss, 1)

        rows.append(row)

    mean_f1 = round(sum(float(r["littoral_stream_f1"]) for r in rows) / max(1, len(rows)), 4)
    all_eq = all(bool(r["mmap_eq_stream"]) for r in rows)
    result: Dict[str, object] = {
        "mode": "all",
        "threads": threads,
        "littoral_build_s": round(lit_build_s, 2),
        "littoral_build_rss_mb": round(lit_build_rss, 1),
        "mean_zymo_mock_f1": mean_f1,
        "all_mmap_eq_stream": all_eq,
        "quick_null_and_invariance": quick_summary,
        "mocks": rows,
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    print("\n=== LITTORAL Public Benchmark Summary ===")
    print(f"{'Accession':<14} {'Platform':<12} {'Stream s':>9} {'RSS MB':>8} {'F1':>7} {'mmap==stream':>13}")
    for r in rows:
        print(
            f"{r['accession']:<14} {r['platform']:<12} "
            f"{r['littoral_stream_wall_s']:>9.2f} {r['littoral_stream_rss_mb']:>8.1f} "
            f"{r['littoral_stream_f1']:>7.4f} {str(r['mmap_eq_stream']):>13}"
        )
    print(f"Mean Zymo F1: {mean_f1:.4f} | 5-class null FPs: {quick_summary['total_null_false_calls']} | Summary: {out_json}")
    return result


def main(argv: Optional[Sequence[str]] = None) -> None:
    parser = argparse.ArgumentParser(description="Reproduce public LITTORAL open benchmarks and negative controls.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--quick", action="store_true", help="Run fast (< 60 s) offline negative-control, invariance, and workflow verification.")
    group.add_argument("--all", action="store_true", help="Download public ENA/RefSeq Zymo datasets into --data-dir and run full open benchmarks + optional incumbents.")
    parser.add_argument("--data-dir", type=Path, default=Path("./data"), help="Directory for downloaded public datasets and output tables (default: ./data).")
    parser.add_argument("--out", type=Path, default=None, help="Path for JSON summary output.")
    parser.add_argument("--threads", type=int, default=min(4, os.cpu_count() or 1), help="CPU threads to use (default: min(4, cpu_count)).")
    parser.add_argument("--max-mocks", type=int, default=None, help="Optional cap on number of ENA mock runs in --all mode.")
    args = parser.parse_args(argv)

    if args.quick:
        out = args.out or (args.data_dir / "reproduce_quick.json")
        run_quick(args.data_dir, out, threads=max(1, args.threads))
    else:
        out = args.out or (args.data_dir / "reproduce_all.json")
        run_all(args.data_dir, out, threads=max(1, args.threads), max_mocks=args.max_mocks)


if __name__ == "__main__":
    main()
