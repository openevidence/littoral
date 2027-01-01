# LITTORAL

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

LITTORAL is a clinical metagenomics profiler that detects bacteria, viruses, eukaryotic pathogens, plasmids, co-occurring strains, and antimicrobial resistance genes from short or long sequencing reads without dataset-specific tuning.

It runs paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads through one C++ engine and one compact index file. The archive holds microbial landmarks (dense for small viruses and plasmids, sparse for large chromosomes), an exact-error-rate host filter that scales to pangenomes, and the bundled NCBI resistance-gene catalog, supporting panels of up to 16.7 million genomes on ordinary laptops or cloud workers.

![LITTORAL accuracy across species, resistance genes, strains, absent-species controls, and null tests](figures/fig1_accuracy_and_calibration.png)

*Species, strain, and antimicrobial resistance accuracy alongside absent-species and negative controls. Panels A, B, and D compare LITTORAL with other tools on shared reference databases (marker-gene tools in panel A use their own); panel H compares 1.4.1 against 1.4.0.*

## Why LITTORAL

- **Fast profiling with bounded memory:** On an 8,522-genome database with human host filtering, LITTORAL streams the index in 0.33 GiB of RAM and finishes a marine short-read sample in 11.6 seconds (1.6x faster than Sylph with 7x less memory), or runs in memory in 10.0 seconds (1.9x faster at 4.98 GiB), and completes cleanly inside a strict 1 GiB container limit.
- **Stronger species, viral, and strain accuracy:** Across open multi-platform benchmarks and nine real Zymo mock communities, LITTORAL leads Sylph on species F1 (and has lower average abundance error on both open suites), with zero false calls on null controls and no relative called in eight full-depth absent-species isolates. Short viral genomes and plasmids retain up to 1,024 landmarks so a handful of reads suffices for detection, while absent relatives are usually reported at genus or family rank rather than forced to a false species call.
- **Consensus resistance-gene profiling:** LITTORAL calls antimicrobial resistance genes directly from read alignments and links each allele to its host species when flanking sequence supports the assignment. It leads KMA on exact-allele and gene-family accuracy across clinical isolates.
- **Deterministic and calibrated:** Every output table is reproducible across thread counts, read orders, mate swaps, and streaming or memory-mapped index modes. Null controls covering random DNA, human reads, repeats, reversed reads, and amplicons produce zero false calls.
- **Fits existing pipelines:** LITTORAL reads GTDB or NCBI taxonomies and a plain folder of genomes, honors `OMP_NUM_THREADS` and `OMP_THREAD_LIMIT`, and writes Kraken-style, MetaPhlAn-style, and CAMI reports next to its own tables. One command profiles a whole cohort while reading the index only once.

## Installation

LITTORAL requires Python 3.10 or newer and installs with zero third-party Python dependencies. Precompiled binary wheels ship for Linux (`x86_64`) and macOS 15+ (`arm64`), and source installs build automatically with any C++20 compiler (GCC 10+ or Clang 12+) using the bundled `zlib-ng` reader.

```bash
pip install littoral
```

For optional translated novel-virus rescue via PARALLAX:

```bash
pip install "littoral[rescue]"
```

## Quick Start

Build one index file that combines microbial genomes, host sequences, and resistance genes, then profile your reads:

```bash
# Index a folder of genomes (.fna, .fa or .fasta, optionally gzipped) with its GTDB taxonomy
littoral build \
  --genomes-dir genomes/ \
  --gtdb-taxonomy bac120_taxonomy.tsv,ar53_taxonomy.tsv \
  --host GRCh38.fa.gz,chm13v2.0.fa.gz \
  --amr AMR_CDS.fa \
  --out clinical.lit

# Profile paired-end reads (omit --r2 for single-end, HiFi, or Nanopore reads)
littoral profile \
  --index clinical.lit \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --out-dir results/ \
  --format kreport,mpa,cami

# Profile many samples together; samples.tsv lists sample_id, r1, and optionally r2 and out_dir
littoral profile --index clinical.lit --samples samples.tsv --out-dir cohort/
```

For NCBI taxids, replace `--gtdb-taxonomy` with `--ncbi-taxonomy-dir` and a folder holding `nodes.dmp` and `names.dmp`; `--gtdb-taxonomy` generates deterministic synthetic LITTORAL taxids (up to 16 digits) rather than NCBI taxids. If you already have tables of genomes and taxa, `--manifest genomes.tsv --taxonomy taxonomy.tsv` works directly.

Each run writes `species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`, and `summary.json`. Optional flags add standard reports or per-read files:

- **`--format`** adds `report.kreport`, `profile.mpa`, and `profile.cami`, or all three with `all`. In `report.kreport`, the `Unclassified` line includes host reads alongside unmapped reads so total counts equal input reads.
- **`--emit-nonhost`** writes reads passing the host filter, and **`--emit-unclassified`** exports reads that hit no landmark of a detected genome (including reads falling between sparse 161-base landmarks on large genomes; low-complexity reads are excluded from both). Paired inputs write `_R1` and `_R2` files, and FASTA inputs write FASTA files.
- **`--emit-reads`** (or `littoral classify`) writes per-read assignments to `reads.tsv`.
- **Lanes and streams:** `--r1 L1.fq.gz,L2.fq.gz` joins multiple lanes of one sample, and `--r1 -` reads a single-end stream from standard input.
- **`--threads`** sets the worker count; when omitted, LITTORAL uses `OMP_NUM_THREADS` or all usable processors within `OMP_THREAD_LIMIT`.

You can also run profiling or compare abundance tables and `.pbx` files from Python:

```python
import littoral

summary = littoral.profile(
    index="clinical.lit",
    r1="sample_R1.fastq.gz",
    r2="sample_R2.fastq.gz",
    out_dir="results/",
    formats=["kreport", "mpa"],
)
print(summary["n_called_species"], summary["estimated_error_rate"])

cohort = littoral.profile_cohort("clinical.lit", "samples.tsv", "cohort/")
```

## Performance and Scaling

LITTORAL stores canonical 53-base landmarks, the host Bloom filter, and the resistance-gene catalog inside one checksum-verified file (5.13 GiB for 8,522 genomes plus human T2T-CHM13). You can memory-map the file for peak speed or stream it from disk in roughly 0.33 GiB of RAM with identical results, and existing Format v4 `.lit` indexes load directly without rebuilding.

![LITTORAL index size, profiling speed, streaming memory, and architecture overview](figures/fig2_systems_scaling_and_ecosystem.png)

*Index disk footprint, build resources, profiling speed and memory against Sylph on 16 CPU threads, and an overview of the single-file landmark architecture.*

Extra processors shorten runs further: on 60 threads with the index in memory, the marine sample and a deep *E. coli* isolate of 20 million read pairs take 6.2 and 6.5 seconds, and twenty small samples profiled together take under nine (7.7, 7.7, and 10.9 seconds when streamed). Extracting or classifying every read keeps a temporary table on disk, so allow at least 4 GiB of memory for large samples.

| Benchmark | LITTORAL | Best incumbent | Takeaway |
|---|---|---|---|
| Real Zymo mocks (9 communities) | 0.917 F1 | 0.853 (Sylph) | Higher species F1 across nine real communities |
| Open 8,522-genome suite | 0.779 F1 | 0.703 (Sylph) | Higher species F1 with lower abundance error |
| Open 2,506-genome suite | 0.653 F1 | 0.596 (Sylph) | Higher species F1 across short and long reads |
| Clinical resistance genes (4 isolates) | 0.987 F1 | 0.861 (KMA) | Higher exact-allele and family accuracy |
| Marine short reads (8,522 genomes, 16 threads) | 11.6 s, 0.33 GiB | 19.1 s, 2.33 GiB (Sylph) | 1.6x faster streamed with 7x less RAM |

## How It Works

During indexing, LITTORAL extracts reverse-complement-invariant open syncmers along each reference genome, keeping every syncmer on tiny viral genomes, up to 1,024 landmarks on genomes below 165 kb, and one landmark per 161 bases on larger chromosomes alongside an exact-sized host Bloom filter and the resistance-gene catalog. During profiling, asynchronous decompression threads filter host reads, intersect microbial landmarks in memory or by streaming fixed-memory bands from disk, and weigh within-species retention and flank identity against close-relative spill-over and spatial coverage uniformity. Called multi-assembly species undergo streaming diagnostic-locus strain deconvolution, while resistance-gene reads undergo consensus alignment and flanking-sequence host attribution. Derivations live in [METHOD.md](METHOD.md), and the constant audit lives in [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).

## Limitations

- **Zero tuning knobs, fixed internal constants:** LITTORAL exposes no dataset-specific tuning knobs and retains zero open heuristic cliff constants; all structural and numerical constants are audited in [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).
- **Index format compatibility:** Existing Format v4 `.lit` archives load directly with no rebuild needed; rebuild once with `littoral build` to enable dense short-genome landmarks, uncapped host filters, or panels exceeding one million genomes. Pre-1.0 archives prompt for a rebuild.
- **Unindexed relatives and trace strains:** Organisms below the species boundary are usually reported at genus or family rank rather than forced to a species call. Resolving co-occurring strains within a species requires enough depth to cover diagnostic landmarks separating those assemblies.
- **Reference-guided scope:** LITTORAL profiles reads against indexed genomes and resistance genes rather than performing de novo metagenome assembly, and its statistical controls measure sequence-matching noise rather than physical laboratory contamination.

## Documentation, History, and License

- **Reproduce:** Run `python3 benchmarks/reproduce.py --quick` for offline negative-control and invariance checks, or `python3 benchmarks/reproduce.py --all --data-dir ./data` to download public datasets and reproduce open benchmarks.
- **Release history:** See [CHANGELOG.md](CHANGELOG.md) for all prior releases and archived historical benchmark tables.
- **Citation:** Use the entry below or [CITATION.cff](CITATION.cff).
- **License:** Apache-2.0 (see [LICENSE](LICENSE)). Bundles a minimal subset of `zlib-ng` (zlib License) and a reference table derived from the NCBI AMRFinderPlus catalog (public domain).

```bibtex
@software{littoral,
  title  = {LITTORAL: Low-RAM, Zero-Tuning Clinical Metagenomics and Pathogen Detection},
  author = {Tarashansky, Alexander and {OpenEvidence}},
  year   = {2026},
  url    = {https://github.com/openevidence/littoral},
  note   = {Corresponding author: OpenEvidence}
}
```
