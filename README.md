# LITTORAL

LITTORAL is a clinical metagenomics profiler that detects pathogens, resolves co-occurring strains, and calls antimicrobial resistance genes from short or long sequencing reads without dataset-specific tuning.

It runs paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads through one C++ engine and one compact index file. The index holds microbial landmarks, a human host filter, and the bundled NCBI resistance-gene catalog together, so you can profile large reference databases on ordinary laptops or cloud workers.

![LITTORAL accuracy across species, resistance genes, strains, absent-species controls, and null tests](figures/fig1_accuracy_and_calibration.png)

*Species, strain, and antimicrobial resistance accuracy alongside absent-species and negative controls. Each panel compares LITTORAL against standard metagenomic and resistance-gene profilers on shared reference databases.*

## Why LITTORAL

- **Fast profiling with low memory:** On an 8,522-genome database with human host filtering, LITTORAL finishes a marine short-read sample in under ten seconds and streams the index in 340 MB of memory. It runs roughly twice as fast as Sylph while using seven times less memory, and it completes cleanly inside a strict 1 GiB container limit.
- **Stronger species and strain accuracy:** Across open multi-platform benchmarks and nine real Zymo mock communities, LITTORAL beats Sylph on species detection while keeping false calls near zero. When a sample contains closely related species that are missing from the index, LITTORAL avoids false species calls and reports the match at genus or family rank instead.
- **Consensus resistance-gene profiling:** LITTORAL calls antimicrobial resistance genes directly from read alignments and links each allele to its likely host species when flanking sequence supports the assignment. It leads KMA on exact-allele and gene-family accuracy across clinical isolates and long-read communities.
- **Deterministic and calibrated:** Every output table is reproducible across thread counts, read orders, mate swaps, and streaming or memory-mapped index modes. Sixteen null controls covering random DNA, human reads, repeats, reversed reads, and amplicons produce zero false calls.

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
# Build a single-file index with human host filtering and resistance genes
littoral build \
  --manifest genomes.tsv \
  --taxonomy taxonomy.tsv \
  --host GRCh38.fa.gz,chm13v2.0.fa.gz \
  --amr AMR_CDS.fa \
  --out clinical.lit \
  --threads 16

# Profile paired-end reads (omit --r2 for single-end, HiFi, or Nanopore reads)
littoral profile \
  --index clinical.lit \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --out-dir results/ \
  --emit-unclassified \
  --threads 16
```

Each run writes `species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`, and `summary.json` atomically. You can also run profiling or compare abundance tables and `.pbx` files directly from Python:

```python
import littoral

summary = littoral.profile(
    index="clinical.lit",
    r1="sample_R1.fastq.gz",
    r2="sample_R2.fastq.gz",
    out_dir="results/",
    threads=16,
)
print(summary["n_called_species"], summary["estimated_error_rate"])
```

## Performance and Scaling

LITTORAL stores canonical 53-base landmarks, the human host Bloom filter, and the resistance-gene catalog inside one checksum-verified file (5.14 GiB for 8,522 genomes plus human T2T-CHM13). You can memory-map the file for peak speed or stream it from disk in roughly 0.33 GiB of RAM with identical results.

![LITTORAL index size, profiling speed, streaming memory, and architecture overview](figures/fig2_systems_scaling_and_ecosystem.png)

*Index disk footprint, build resources, profiling speed and memory against Sylph on 16 CPU threads, and an overview of the single-file landmark architecture.*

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

- **Release history:** See [CHANGELOG.md](CHANGELOG.md) for all prior releases and archived historical benchmark tables.
- **Citation:** See [CITATION.cff](CITATION.cff).
- **License:** Apache-2.0 (see [LICENSE](LICENSE)). Bundles a minimal subset of `zlib-ng` (zlib License) and a reference table derived from the NCBI AMRFinderPlus catalog (public domain).

## Citation

```bibtex
@software{tarashansky2026littoral,
  author  = {Tarashansky, Alexander and {OpenEvidence}},
  title   = {LITTORAL: Low-RAM, Zero-Tuning Clinical Metagenomics and Pathogen Detection},
  year    = {2026},
  url     = {https://github.com/openevidence/littoral},
  note    = {Corresponding author: OpenEvidence}
}
```
