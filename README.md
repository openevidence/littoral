# LITTORAL

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

LITTORAL is a clinical metagenomics profiler that detects pathogens, resolves co-occurring strains, and calls antimicrobial resistance genes from short or long sequencing reads without dataset-specific tuning.

It runs paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads through one C++ engine and one compact index file. The index holds microbial landmarks, a human host filter, and the bundled NCBI resistance-gene catalog together, so you can profile large reference databases on ordinary laptops or cloud workers.

![LITTORAL accuracy across species, resistance genes, strains, absent-species controls, and null tests](figures/fig1_accuracy_and_calibration.png)

*Species, strain, and antimicrobial resistance accuracy alongside absent-species and negative controls. Each panel compares LITTORAL against standard metagenomic and resistance-gene profilers on shared reference databases.*

## Why LITTORAL

- **Fast profiling with low memory:** On an 8,522-genome database with human host filtering, LITTORAL finishes a marine short-read sample in under ten seconds and streams the index in 340 MB of memory. It runs roughly twice as fast as Sylph while using seven times less memory, and it completes cleanly inside a strict 1 GiB container limit.
- **Stronger species and strain accuracy:** Across open multi-platform benchmarks and nine real Zymo mock communities, LITTORAL beats Sylph on species detection while keeping false calls near zero. When a sample contains closely related species that are missing from the index, LITTORAL avoids false species calls and reports the match at genus or family rank instead.
- **Consensus resistance-gene profiling:** LITTORAL calls antimicrobial resistance genes directly from read alignments and links each allele to its likely host species when flanking sequence supports the assignment. It leads KMA on exact-allele and gene-family accuracy across clinical isolates and long-read communities.
- **Deterministic and calibrated:** Every output table is reproducible across thread counts, read orders, mate swaps, and streaming or memory-mapped index modes. Sixteen null controls covering random DNA, human reads, repeats, reversed reads, and amplicons produce zero false calls.

- **Fits existing pipelines:** LITTORAL reads GTDB or NCBI taxonomies and a plain folder of genomes, uses every thread your scheduler grants, and writes Kraken-style, MetaPhlAn-style, and CAMI reports next to its own tables. One command profiles a whole cohort while reading the index only once.

## Installation

LITTORAL requires Python 3.10 or newer and a C++20 compiler (GCC 10+ or Clang 12+). It installs with no third-party Python dependencies and compiles its bundled `zlib-ng` reader automatically.

```bash
pip install littoral
```

For optional translated novel-virus rescue via PARALLAX:

```bash
pip install "littoral[rescue]"
```

## Quick Start

Build one index file that combines microbial genomes, human host sequences, and resistance genes, then profile your reads:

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

For NCBI taxids, replace `--gtdb-taxonomy` with `--ncbi-taxonomy-dir` and a folder holding `nodes.dmp` and `names.dmp`. If you already have tables of genomes and taxa, `--manifest genomes.tsv --taxonomy taxonomy.tsv` still works.

Each run writes `species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`, and `summary.json`. These options add more files or change how reads are found:

- **`--format`** adds `report.kreport`, `profile.mpa`, and `profile.cami`, or all three with `all`.
- **`--emit-nonhost`** extracts the reads that passed the host filter, and **`--emit-unclassified`** those that matched no detected genome. Low-complexity reads, which cannot be checked against the host, are left out of both. Paired reads go to matching `_R1` and `_R2` files, and FASTA input gives FASTA files.
- **`--emit-reads`** (or `littoral classify`) writes the assignment of every read to `reads.tsv`.
- **Lanes and streams:** `--r1 L1.fq.gz,L2.fq.gz` joins the lanes of one sample, and `--r1 -` reads a single-end stream from standard input.
- **`--threads`** sets the thread count. Without it, LITTORAL uses `OMP_NUM_THREADS` or, if that is unset, all available processors.

You can also run profiling or compare abundance tables and `.pbx` files directly from Python:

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

LITTORAL stores canonical 53-base landmarks, the human host Bloom filter, and the resistance-gene catalog inside one checksum-verified file (5.14 GiB for 8,522 genomes plus human T2T-CHM13). You can memory-map the file for peak speed or stream it from disk in roughly 0.33 GiB of RAM with identical results.

![LITTORAL index size, profiling speed, streaming memory, and architecture overview](figures/fig2_systems_scaling_and_ecosystem.png)

*Index disk footprint, build resources, profiling speed and memory against Sylph on 16 CPU threads, and an overview of the single-file landmark architecture.*

Extra processors shorten a run further: on 60 threads the marine sample takes five seconds, a deep *E. coli* isolate of 20 million read pairs takes six, and twenty small samples profiled together take eight. Extracting or classifying every read keeps a temporary table on disk, so allow at least 4 GiB of memory for large samples.

| Benchmark | LITTORAL | Best incumbent | Takeaway |
|---|---|---|---|
| Real Zymo mocks (9 communities) | 0.913 F1 | 0.853 (Sylph) | Higher species F1; one strain per clonal species |
| Open 8,522-genome suite | 0.772 F1 | 0.703 (Sylph) | Higher species F1 with lower abundance error |
| Open 2,506-genome suite | 0.647 F1 | 0.596 (Sylph) | Higher species F1 across short and long reads |
| Clinical resistance genes (4 isolates) | 0.987 F1 | 0.861 (KMA) | Higher exact-allele and family accuracy |
| Marine short reads (8,522 genomes, 16 threads) | 9.6 s, 0.33 GiB | 19.4 s, 2.34 GiB (Sylph) | Twice as fast with seven times less RAM |

## How It Works

During indexing, LITTORAL extracts reverse-complement-invariant open syncmers along each reference genome and keeps rare 53-base landmarks spaced roughly every 161 bases alongside a human host Bloom filter and the bundled resistance-gene catalog. During profiling, asynchronous decompression threads filter human reads, intersect microbial landmarks in memory or by streaming fixed-memory bands from disk, and test each candidate genome for presence, sequence identity, and even spatial coverage across the chromosome. Species that pass presence testing undergo streaming within-locus strain deconvolution, while resistance-gene reads go through consensus alignment and flanking-sequence host attribution. Full derivations live in [METHOD.md](METHOD.md), and the complete audit of internal constants lives in [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).

## Limitations

- **One remaining empirical constant:** LITTORAL has no dataset-specific tuning knobs, and only one sensitive cross-talk constant remains in the statistical model. It is tracked openly in [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).
- **Index rebuilds from pre-1.0 files:** Legacy indexes built before the single-file Format v4 layout are rejected cleanly with a prompt to rebuild once using `littoral build`.
- **Unindexed relatives and trace strains:** Organisms below the species boundary are reported at genus or family rank rather than forced to a species call. Resolving co-occurring strains within a species requires enough depth to cover diagnostic landmarks separating those assemblies.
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
