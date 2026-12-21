# LITTORAL Claims, Contracts, and Non-Claims (v0.3.0)

## 1. Execution Contracts (`OnCourse` and `Exits`)
- **Zero accuracy tuning knobs:** `littoral` accepts only I/O paths, `--threads`, and optional output-emission flags (`--emit-unclassified`, `--emit-reads`). Any unrecognized accuracy/threshold flag (such as `--min-reads`, `--min-breadth`, `--ani-cutoff`, `--confidence`, or `--ont`) exits with code `2`.
- **Exit codes:** `0` = success (including empty valid input against a valid index); `2` = input/CLI/format error (missing index, incompatible `FORMAT_VERSION` [must be `2`], truncated/corrupt gzip, 0-byte `.gz` file, truncated concatenated gzip member, malformed FASTQ, quality-length mismatch, R1/R2 count mismatch, corrupt index header or body checksum, manifest with `>= 1,048,576` genomes, or any genome whose virtual length including `32,768` bp contig gaps exceeds `2.147 Gb`); `3` = safety error (refusal to follow a symlink at `--out`, the `--out-dir` leaf, any newly created intermediate subdirectory, temp files, or final output files). Pre-existing symlinked OS ancestors (such as `/tmp -> /private/tmp` on macOS) are allowed.
- **Corrupt-index integrity:** Both header (`header_checksum`, FNV-1a-64) and full body (`body_checksum`, deterministic 1 MiB chunk-striped 4-lane 64-bit hash via `pread(2)`) are verified before dereferencing any `mmap` pointer. Note: the informational JSON metadata string at offset 24+ is not covered by either checksum.
- **Atomicity and cleanup:** On exit `2` or `3`, zero partial output TSV/JSON files remain and symlink targets are untouched. On exit `0`, outputs (`species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`, `summary.json`) are each written via temp file, `fsync`, symlink check, and `rename` (renamed one file at a time, not as a multi-file atomic transaction). Optional `unclassified.fastq.gz` uses buffered `StrictGzWriter` with `fsync` on close; `--emit-reads` sanitizes tabs and newlines in read headers to spaces.
- **Exact determinism and invariances:** Verified byte-identical across all four TSVs (`species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`) for `--threads 1` vs `4` vs `8` vs `16`, GCC (`-fopenmp`) vs Clang (no OpenMP), `zlib-ng` vs standard `zlib`, paired-end read-order permutation, mate swap (`R1`/`R2`), and single-end reverse complement (with reversed qualities). Paired-end reverse complement of both mates without swapping converts inward `FR` to outward `RF` and is not expected to be invariant. Built indexes (`FORMAT_VERSION = 2`) are byte-identical across thread counts, compilers, and between v0.1.0 and v0.3.0.
- **Executable hygiene & portability:** Linux standalone builds pass explicit `-fPIE -pie` (`ET_DYN` position-independent executable, asserted in tests) and `-pthread`. Every `<omp.h>` include and `#pragma omp` is guarded with `#ifdef _OPENMP` for macOS Apple Clang builds.

## 2. Trusted Computing Base & Verification
- Standard C++20 compiler (`g++ >= 10` or `clang++ >= 12`), POSIX `mmap`/`pread`/`lstat`/`fsync`, `zlib` (or optional compile-time `zlib-ng`), and Python `>= 3.10` standard library (`dependencies = []`).
- `_backend.py` checks a source SHA-256 `.digest` before reusing a bundled or cached binary, and fails cleanly if no compiler is present.
- `littoral.reference` provides a plain executable Python twin for open syncmers, `splitmix64`, low-complexity filtering, Lander–Waterman occupancy moments, BH-FDR, and plain EM. `tests/` (44 tests across 8 files, 0 skips in CI; compiler-backed tests call `pytest.skip` outside CI only if no compiler is present) verifies `open_syncmers` differentially against C++, `StrictLineReader` reuse, PIE `ET_DYN`, concatenated gzip roundtrips, EM `em_kkt_gap` and tie symmetry, large-support `na = 600` EM, corrupt index body exit `2`, symlinked-ancestor handling, `N = 600` and `300 + 300` (92%-ANI) sister-species collapse, byte-exact PE permutations, Stevens circular-span 20-kb island rejection, present-species with absent-congener retention, and `> 2,000,000`-event deep long-read compaction.
- All v0.3.0 benchmarks, held-out runs, depth ladders, and additional public runs share one single compiled binary SHA-256 (`f35d5c1543862c76a0fff41949154d402331c0377248ad291ff2737ac60ce577`), with `0` NaN/Inf literals in all emitted outputs and `55/55 non-blind` benchmarked runs converging with certified `em_kkt_gap < 1e-8` (max `9.175e-9`).

## 3. Explicit Non-Claims and Known Limitations
- **Zero tuning knobs, not zero constants:** Fixed derived and empirical compile-time constants remain and are documented one-to-one in `METHOD.md` (including `0.40 / 0.25 / 0.10` occupancy ratios and `MAX_TOTAL_POSTINGS = 512`, retained after a systematic depth-aware `z_lw` sweep showed no single-CV `z_lw` matched both the `0.40` species-unique and `0.25` best-tier/strain floors without regressions).
- **Held-out vs. additional public sets:** Zymo D6310 (`ERR2935805`) and ATCC MSA-1003 (`SRR8359173`) were held blind at the initial v0.1.0 lock, then informed v0.1.0 and v0.3.0 ANI/reassignment revisions; they are labeled "held-out" rather than "blind." Six additional public wet-lab datasets (ATCC MSA-1002 even, Zymo alt MiSeq, HMP Mock B even, Zymo ONT 16S amplicon, 6 Gu et al. 2021 ONT body-fluid runs, and 8 new Miller et al. 2019 CSF DNA runs) were locked read-only prior to v0.3.0 benchmarking.
- **Low-depth real-isolate heterogeneity:** On subsampled disjoint depth ladders (30–100,000 pairs, 37 runs per isolate), *E. coli* K-12 is called `37/37`; excluding the verified SARS-CoV-2 carryover reads, *Salmonella enterica* (absent) triggers `4/37` and *Listeria innocua* (absent) triggers `14/37` (`0/22` at `>= 1,000` pairs (`0/17` at `>= 3,000`); unfiltered *L. innocua* including SARS-CoV-2 carryover is `32/37`).
- **Multi-block hot-spot coverage and partial genomes:** Forward-search DTP removes downward clamping bias on localized high-copy repeats (lifting *S. cerevisiae* in ATCC MSA-1003 from `0.933` to `0.965`) and recovers mid-depth hotspots, while severe scattered multi-block hotspots can still demote a 100%-identical organism to genus at low depth (5 Mb genome, `2%` of 10 kb windows carrying `50%` of reads: `0/5` at `500–2,000` reads, `5/5` from `5,000`; `5%` carrying `60%`: `0/5` at `500–2,000`, `2/5` at `5,000`, `5/5` from `10,000`). Organisms whose observed-to-expected breadth ratio falls below `0.40` fail `occ_ok` and are reported at no rank; organisms passing `occ_ok` with species-unique breadth `< 0.307` (`0.95^23`) and DTP occupancy GLRT Wilks Bonferroni `p < ALPHA_FDR / ns` ascend to genus rank.
- **Marginal ANI bounds:** `min(ani_ooa_hi, ani_jack_hi)` is the minimum of two marginal one-sided 95% upper bounds, not a joint 95% simultaneous bound.
- **Operational meaning of `q_value`:** The 1:1 reverse-decoy null models chance GC/repeat collisions, not homologous recombinant transfers or ultra-low-biomass unconfirmed clinical calls. On small databases (1–2 genomes), the finite-sample Poisson floor rises slightly above 3 reads (5–8 reads). Nominal `q <= 0.01` does not guarantee `<= 1%` real-world FDR: in Miller CSF v1, `3/156` calls had `< 3` confirming `minimap2` reads; in Miller CSF v2, `8/168` calls had `< 3` confirming reads; in Gu 2021 ONT body fluid, `1/6` (*C. acnes*, 3 reads) had `0` confirming `map-ont` reads (`id >= 0.70, blen >= 80, mq >= 5`).
- **Strain-resolution scope & collapse:** Multi-strain quantification was benchmarked on one *E. coli* pair (K-12 vs O157:H7) across 5 ratios; databases with `> 32` near-identical strains or keys exceeding 512 total postings (inside one species or across sister species, tested up to `N = 600` and `300 + 300`) preserve species-level detection. Whenever a key exceeds 512 total postings across the index, postings collapse to one representative per species; for any species where `>= 1%` of its expected single-genome key count (`rep_bp / 9` if `< 500 kb`, else `rep_bp / 18`) had `>= 2` postings collapsed on a `> 512`-posting key, the builder records `SPECIES_FLAG_CORE_COLLAPSED`, and profiling skips strain calling for that species (`strains.tsv` leaves member strains uncalled and `best_strain_id` is reported as `unresolved`).
- **Linear-counting saturation, sketch-event memory & AMR EM:** The `65,536`-bit deduplication counter saturates near `~786,000` unique fragments per genome (abundances and containment ANI do not). `sketch_events` (and deferred multi-species `sketch_events_sh` / `bin_events_sh`) are unbounded in RAM (8–16 bytes per unique event, compacted with amortized doubling from `2,000,000` events; `< 10 MB` on short-read mocks, `~1.1 GB` peak RSS at `2,000x` long-read depth across 12 genomes). Build memory scales linearly with reference size at roughly `1/64` of uncompressed postings plus the host Bloom filter (`1.04 / 1.84 / 1.90 GB` across 30 / 305 / 1,005 genomes + GRCh38 + CHM13v2.0). AMR EM (`max_iter = 200`) convergence is not separately reported in `summary.json`.
- **Suffix-only sketch masking & two-component recombinant background:** Because `FORMAT_VERSION = 2` stores 32-bit sketch suffixes without prefixes, `M_owned` masking is exact when `thresh_dom >= thresh_g` and slightly conservative when an outranking partner is much larger. Spiking 5–10% fixed-haplotype 97%-ANI *N. gonorrhoeae* into real *N. meningitidis* `DRR278079` at 5k–20k pairs can still be pulled below 0.95 by 10x-deeper recombinant tracts (recovering at 50k+2.5k, or at 4.8k+260 at 99% ANI).
- **Noisy ONT & amplicon/MAG scope:** Raw host depletion on ~12%-error ONT reads is `94.3%` (`0` host reads assigned to microbes). Whole-genome amplicon datasets (such as 16S rRNA, including `SRR8029984`) are intentionally rejected (`0` whole-genome calls). `LITTORAL` performs reference-based profiling and AMR detection, not reference-free contig binning or MAG assembly.
- **Noisy/non-WGS reference divergence:** In `ATCC MSA-1002` and `HMP Mock B`, the indexed *Schaalia odontolytica* strain (`LMG 18080`) has `94.07%` mean `minimap2` identity to the mock strain (`ATCC 17982`), below the canonical 95% ANI boundary, so it is ascended to genus *Schaalia* (just as Zymo's *B. spizizenii* is ascended to *Bacillus* when absent from the 305-genome panel).


## 4. Alignment Confirmation Definitions & Runtime Notes
- **`minimap2` confirmation definition:** Short-read clinical CSF calls are checked with `minimap2 -x sr --secondary=no` against a concatenated reference containing the first indexed assembly of each called species in that sample (`>= 3` alignments with `alignment_block_len >= 40`, `MAPQ >= 10`, `matches / block_len >= 0.90`). Long-read Gu et al. 2021 ONT calls use `minimap2 -x map-ont --secondary=no` (`>= 3` alignments with `block_len >= 80`, `MAPQ >= 5`, `matches / block_len >= 0.70`). Mock extra-species receipts align against the concatenated first assembly of the extra called species alone.
- **Peak RSS reporting:** On Linux, `summary.json["peak_rss_mb"]` reads `VmHWM` from `/proc/self/status` (immune to parent `fork()` RSS inflation), falling back to `getrusage(RUSAGE_SELF)` on non-Linux systems.
- **Gu et al. 2021 `SRR12458774` *K. pneumoniae* (`573`):** With the adaptive dyadic sketch removed in v0.3.1 (returning to the fixed 4,096-hash sketch), *K. pneumoniae* (`573`) is called at species rank again (`Gu 2021 ONT`: `5/6` confirmed).

- **Constant-selection & cohort disclosure:** `TARGET_DYAD_SKETCH_SIZE` and `DYAD_SKETCH_BUDGET` were removed in v0.3.1 (`9` open constant-cliff rows remain after adding the restored discordant `(>=2,0)` OOA weight, plus `1` accepted declared error-rate level `ALPHA_FDR = 0.01`; see `C3_CONSTANT_AUDIT.md`). Miller CSF v1, Zymo D6310, and ATCC MSA-1003 are development-informed held-out sets.
- **Single-end fixed-length signature saturation:** Fragment deduplication hashes 8-bp quantized `ref_start >> 3` and 16-bp quantized `(ref_end - ref_start) >> 4` (restored from v0.2.0 in v0.3.1). For single-end fixed-length reads, distinct signatures saturate near `genome_bp / 8` (rather than `~786,000` for variable-insert PE reads); abundance estimation (`estimate_bulk_cov_sat`) estimates coverage from raw non-deduplicated sketch counts so 16-bp signature saturation does not bias `cov`.
- **Owned-sketch masking fallback:** When outranker masking leaves `< 16` owned observed sketch keys, the 16-block containment jackknife is skipped and `estimate_ani_dual` falls back to OOA ANI alone (matching `v0.2.0`; species with `> ~40` reads still fail occupancy/FDR checks when absent).
- **Partially overlapping paired-end mates:** When mates partially overlap (e.g. insert `~220 bp` on `2x150 bp`), `mates_ov` uses the per-mate OOA branch while discordant single-mate pairs (`other_i < 0`) retain unconditioned misses, producing a conservative `-0.4` to `-0.8 pp` downward OOA shift (comparable to `v0.2.0`'s `-0.5` to `-1.0 pp`; no false-positive species inflation).

### Abundance Estimator Definitions and Edge Regimes (v0.3.0)
- **Abundance is depth times reference genome length:** A strain that lacks part of its indexed reference is counted at full reference length: a strain missing 15% of its reference reads `+2.75%` share (`1.045x` species bases), and one missing 30% reads `+17.0%` (`1.27x`), against raw sequenced bases (`v0.2.0` is within `0.5%` on those files). Against genome copies (and stated mock gDNA composition, e.g. Zymo D6310 *L. monocytogenes*: `v0.2.0` `0.851`, `v0.3.0` `0.885`, truth `0.891`), this estimate is aligned with full-genome abundance.
- **Overlapping mates in abundance:** The documented partial-overlap OOA shift propagates into abundance through `p_ooa`: on a 3%-diverged strain at 60x, share error is `+2.01%` at insert 220 bp, `+0.89%` at 150 bp, and `+0.19%` at 350 bp (versus `-3.04%`, `-4.47%`, and `-1.52%` in `v0.2.0`); 1%-diverged or identical genomes remain within `0.1%`.
- **Deep relative below the species boundary:** With a reference strain at 30x beside a 6%-diverged organism at 100x, the relative shares under a quarter of observed slots, so the upper-tail repeat trim removes `771 / 4,036` shared slots and the species reads `-29.5%` against the sum of both organisms (`-8.7%` in `v0.2.0`). At 5% divergence (`100x + 10x`), the error is `-4.5%` (`-6.4%` in `v0.2.0`).
- **Error survival when the IQM floor is active:** When `bc.cov >= mean_all / p_ooa` (so the IQM floor is active, as for Zymo D6300/D6310 *L. monocytogenes*), sequencing-error survival is not divided out, leaving that species lower than error-corrected neighbors by the k-mer error loss (roughly `11%` at `0.5%` per-base error and `2%` at `0.1%` error).
- **Single-shot blind v0.3.0 cohort:** 18 ENA-verified WGS runs across 7 suites (`blind_holdout_v030`, 21 FASTQ.gz files sealed read-only with SHA-256 checksums on 2026-12-19) were evaluated **strictly once** as a single-shot blind cohort in v0.3.0 on locked binary `f35d5c1543862c76a0fff41949154d402331c0377248ad291ff2737ac60ce577` (v0.3.1 re-evaluates this now-retired cohort on `d89bf582678f70e46820cff5f08247290f593ec9b48cb33493dd09daef707d38`; it is not a fresh blind draw) on 2026-12-20 with zero subsequent `src/` edits. Two ultra-large long-read runs (`ERR7287988` first 50,000 reads; `SRR9202034` first 30,000 reads) are read-prefix slices, disclosed as partial in `README.md` and `benchmarks/numbers.json`. On the blind run `v0.3.0` executed first against an uncached filesystem, so paired warm-cache wall times are reported from the dedicated 3-repeat `v0.2.0` vs `v0.3.0` runs on the same host rather than from the cold blind run.

## Extra-Call Placement Forensics and HiFi Abundance Diagnostics

Three extra species calls introduced between `v0.2.0` and `v0.3.0` were audited by competitive `minimap2 -x sr -c --secondary=yes -N 5` (base-level CIGAR identity; strictly winning by `>10` alignment score over competitors; `16S-23S-5S` rRNA operon windows mapped via `SRR23926897` `±2` bins):

| Call | LITTORAL (est / uniq / bins / ANI) | Competitors | Winning (`MQ>=20`) / tied `<=10` AS | 4,096-bins (exp. Poisson) | rRNA / conserved | Non-rRNA placement | Identity (`min/p10/p25/med/p75/p90/max`) | Verdict |
|---|---|---:|---:|---:|---|---|---|---|
| *S. cerevisiae* (`4932`) on HMP Mock B (`SRR172902`) | 73.8 / 63 / 30 / 1.000 | 28 (incl. *C. albicans*, all fungi) | 108 (35) / 20 tied | 51 (106.6), 17 contigs | 63/108 (58.3%) chr XII rDNA (`445–495 kb`) | 6/108 (5.6%) mito; 39/108 (36.1%) nuclear non-rDNA across 39 bins, all 16 chr, med ID 1.0000 | 0.813 / 0.954 / 0.986 / 0.987 / 1.000 / 1.000 / 1.000 (`53 >=99%`, `99 >=95%`, `9 <95%`) | Genuine trace *S. cerevisiae* contaminant with natural ~150-copy rDNA array. |
| *P. fluorescens* (`294`) on blind ATCC-1002 rep 5 (`SRR11487905`) | 26.2 / 23 / 16 / 0.968 | 35 (incl. *P. paraeruginosa*, all *Pseudomonas*) | 39 (36) / 212 tied | 24 (38.8), 0 bins `>=3` | 5/39 (12.8%) in rRNA operon windows | 34/39 (87.2%) across 20 non-rRNA bins (`0.04–6.16 Mb`) | 0.887 / 0.903 / 0.924 / 0.950 / 0.980 / 0.993 / 1.000 (`4 >=99%`, `20 >=95%`, `19 <95%`) | Borderline-identity (~95.0% med) *P. fluorescens*-group trace or close relative (non-competitive check cross-mapped *P. paraeruginosa*). |
| *P. fluorescens* (`294`) on `strain_90_10` | 15.5 / 11 / 11 / 0.938 | 26 (*Enterobacteriaceae* + *Pseudomonas*) | 30 (21) / 2 tied | 21 (29.9), 1 bin `>=3` | 0/30 (0.0%) | 30/30 (100.0%) across 21 non-rRNA bins (`0.23–6.34 Mb`) | 0.867 / 0.893 / 0.904 / 0.917 / 0.923 / 0.946 / 0.973 (`0 >=99%`, `2 >=95%`, `28 <95%`) | False species-rank call from an unindexed ~92%-ANI *Pseudomonas* relative (upper 95% ANI bound `>=0.95` at 11 unique reads; also called in `strain_95_5` by `v0.2.0`). |

### Simulated HiFi Mock Signed Per-Species Errors (`hifi_meta`)
Excluding `251,312,225` `host_9606` bases, true microbial base shares are *E. coli* (`562`) `0.70032` (`97.17 Mb`, `20.93x`) and *S. cerevisiae* (`4932`) `0.29968` (`41.58 Mb`, `3.42x`). Both versions assign identical EM read counts (`8,787.97` and `4,181.00`):

| Species | Truth (depth) | `v0.2.0` share | `v0.2.0` signed err | `v0.3.0` share | `v0.3.0` signed err | `v0.3.0` `sp_abund_scale` (`p_full`) |
|---|---:|---:|---:|---:|---:|---|
| *E. coli* (`562`) | 0.70032 (20.93x) | 0.71008 | +0.00975 (+1.39%) | 0.72042 | +0.02009 (+2.87%) | 1.0521 (0.9999; IQM floor `b_cov=81.18 Mb` vs `sk_b=77.16 Mb`) |
| *S. cerevisiae* (`4932`) | 0.29968 (3.42x) | 0.28992 | -0.00975 (-3.25%) | 0.27958 | -0.02009 (-6.70%) | 1.0000 (0.0000; raw EM `sk_b=34.87 Mb` vs `b_cov=35.80 Mb`) |

The extra `+0.01034` shift (L1 `0.01950 -> 0.04018`) stems from asymmetric saturation scaling: coverage scaling turns on for saturated *E. coli* (`20.93x`) while staying off for low-depth *S. cerevisiae* (`3.42x`).

## 5. v0.3.1 Regression Verification & Competitive Read-Placement Forensics

### 5A. Restored Mock Trace Calls (NCBI Taxids `1063` and `74426`)
Both calls are genuine trace DNA whose ANI had collapsed below 0.95 in v0.3.0 due to the dyadic sketch / dedup-key regression (checked via competitive `minimap2 -x sr -c --secondary=no` against all called + truth species):
- **Zymo alt MiSeq (`SRR11487943`) — *Cereibacter sphaeroides* (`1063`):** `119` `MQ>=10` (`109` `MQ>=20`) competitive reads across `105` distinct 1-kb bins, median identity `0.9767` (`98 >= 95%`, `25 >= 99%`). Collapsed to `0.854` in v0.3.0; called `0.979` in v0.3.1.
- **ATCC MSA-1002 even (`SRR11487914`) — *Collinsella aerofaciens* (`74426`):** `39` `MQ>=10` (`31` `MQ>=20`) competitive reads across `32` distinct 1-kb bins, median identity `0.9535` (`22 >= 95%`, `5 >= 99%`). Already called in v0.2.0 (`0.957`); collapsed to `0.785` in v0.3.0.

### 5B. `cami2_patmg_clinical` (`patmgCAMI2.tar.gz`) — All 31 Calls (Competitive `minimap2` vs. 87 Species)
`patmgCAMI2.tar.gz` is a real human-blood MiSeq metagenome (`metadata.txt`: `"Real metagenome data from blood of a human host"`; no synthetic ground-truth species list is published). `v0.2.0` calls `18`, `v0.3.0` drops to `8`, and `v0.3.1` calls `31` (`18/18` of `v0.2.0` + `8/8` of `v0.3.0` + `12` `[..1]` + `1` `[.31]`). **`31/31` are confirmed at `>= 3` `MQ>=10` competitive reads (`30/31` at `>= 3` `MQ>=20`, all 13 new calls have `66–741` `MQ>=10` reads across `36–312` 1-kb bins at `0.9500–1.0000` median identity):**

| Taxid | Species | `v0.2/v0.3/v0.3.1` | `v0.3.1` reads | ANI `v0.2 / v0.3 / v0.3.1` | `mm2` `MQ>=10` (`MQ>=20`) | 1-kb bins | Med ID |
|---|---|---|---:|---|---:|---:|---:|
| `2015348` | *Burkholderia aenigmatica* | `././Y` | `913.9` | `0.9360 / 0.8375 / 0.9449` | `355` (`151`) | `184` | `0.9796` |
| `101571` | *Burkholderia ubonensis* | `././Y` | `913.7` | `0.9320 / 0.9382 / 0.9348` | `455` (`204`) | `230` | `0.9730` |
| `553814` | *Acidovorax carolinensis* | `././Y` | `843.1` | `0.9347 / 0.8810 / 0.9386` | `509` (`247`) | `260` | `0.9730` |
| `2006980` | *Pseudomonas edaphica* | `Y/./Y` | `720.7` | `0.9794 / 0.8339 / 0.9835` | `669` (`465`) | `333` | `0.9667` |
| `3240790` | *Pseudomonas gorinensis* | `././Y` | `683.9` | `0.9934 / 0.8040 / 0.9955` | `697` (`530`) | `312` | `0.9787` |
| `2487344` | *Mycolicibacterium nivoides* | `Y/./Y` | `555.1` | `0.9386 / 0.8412 / 0.9443` | `536` (`309`) | `287` | `0.9841` |
| `76775` | *Malassezia restricta* | `././Y` | `530.0` | `1.0 / 0.8068 / 1.0` | `741` (`582`) | `305` | `1.0000` |
| `470` | *Acinetobacter baumannii* | `././Y` | `344.6` | `0.9844 / 0.8166 / 0.9877` | `429` (`310`) | `177` | `0.9756` |
| `1282` | *Staphylococcus epidermidis* | `Y/./Y` | `283.3` | `1.0 / 0.8287 / 1.0` | `453` (`380`) | `170` | `1.0000` |
| `2516559` | *Aquirufa antheringensis* | `Y/./Y` | `274.3` | `0.9440 / 0.8597 / 0.9541` | `236` (`113`) | `122` | `0.9861` |
| `185951` | *Sphingomonas aerolata* | `Y/./Y` | `233.3` | `0.9621 / 0.8110 / 0.9642` | `1545` (`905`) | `130` | `1.0000` |
| `1871111` | *Acinetobacter defluvii* | `././Y` | `232.4` | `0.9901 / 0.8073 / 0.9979` | `223` (`148`) | `87` | `1.0000` |
| `88688` | *Caulobacter segnis* | `Y/Y/Y` | `227.9` | `0.9383 / 0.9476 / 0.9424` | `152` (`68`) | `81` | `0.9767` |
| `1751095` | *Flavobacterium ammoniigenes* | `Y/Y/Y` | `192.6` | `0.9687 / 0.9800 / 0.9762` | `160` (`96`) | `73` | `0.9900` |
| `1560345` | *Sphingomonas panacis* | `./Y/Y` | `185.4` | `0.9238 / 0.9511 / 0.941` | `209` (`112`) | `104` | `0.9500` |
| `40324` | *Stenotrophomonas maltophilia* | `Y/./Y` | `179.4` | `0.9835 / 0.795 / 0.9893` | `350` (`278`) | `154` | `0.9683` |
| `70346` | *Acinetobacter variabilis* | `././Y` | `132.7` | `0.9883 / 0.9976 / 0.9917` | `130` (`98`) | `55` | `0.9843` |
| `135719` | *Sphingobium amiense* | `././Y` | `132.2` | `0.9683 / 0.9823 / 0.9767` | `90` (`50`) | `42` | `0.9800` |
| `339` | *Xanthomonas campestris* | `Y/./Y` | `127.1` | `0.9980 / 1.0 / 1.0` | `177` (`126`) | `86` | `0.9900` |
| `54005` | *Peptoniphilus harei* | `Y/Y/Y` | `111.7` | `0.9866 / 0.9959 / 0.9908` | `170` (`124`) | `70` | `0.9832` |
| `1751056` | *Flavobacterium ammonificans* | `Y/Y/Y` | `110.3` | `0.9706 / 0.9783 / 0.9783` | `88` (`54`) | `42` | `0.9950` |
| `1979527` | *Corynebacterium kefirresidentii* | `././Y` | `102.8` | `0.9998 / 0.7903 / 1.0` | `124` (`91`) | `53` | `0.9800` |
| `29430` | *Acinetobacter haemolyticus* | `Y/./Y` | `96.3` | `0.9884 / 0.9925 / 0.9867` | `104` (`70`) | `47` | `0.9700` |
| `1886786` | *Sphingobium naphthae* | `././Y` | `93.4` | `0.9532 / 0.9568 / 0.9484` | `66` (`36`) | `36` | `0.9940` |
| `821` | *Phocaeicola vulgatus* | `Y/Y/Y` | `78.3` | `0.9665 / 0.9728 / 0.9728` | `90` (`58`) | `45` | `1.0000` |
| `1309` | *Streptococcus mutans* | `Y/./Y` | `77.8` | `1.0 / 0.8198 / 1.0` | `140` (`108`) | `59` | `1.0000` |
| `1303` | *Streptococcus oralis* | `Y/./Y` | `61.0` | `0.9875 / 0.7654 / 0.9954` | `167` (`112`) | `72` | `0.9700` |
| `29388` | *Staphylococcus capitis* | `././Y` | `53.5` | `1.0 / 1.0 / 1.0` | `97` (`69`) | `41` | `1.0000` |
| `165179` | *Segatella copri* | `Y/Y/Y` | `46.1` | `0.9801 / 0.9877 / 0.9863` | `45` (`26`) | `25` | `1.0000` |
| `477666` | *Bacteroides graminisolvens* | `Y/./Y` | `29.0` | `0.9521 / 0.9589 / 0.9521` | `31` (`15`) | `15` | `0.9853` |
| `2846259` | *Rockefellervirus IME134801* | `Y/Y/Y` | `9.3` | `0.5716 / 0.9061 / 0.9061` | `6` (`2`) | `2` | `0.9583` |

### 5C. 3-Version Depth Ladders & Independent `K. pneumoniae` (`573`) Titration
- **10M HG001 titration (`titrate_10m`, independent open replay on `v0.3.1-rc2`, 4 pathogens):**
  - `10p`: `v0.2.0` `4/4` (`573` ANI `1.000`), `v0.3.0` `4/4` (`1.000`), `v0.3.1` **`4/4` (`1.00000`, `0` non-BG FP, `8.07 s`)**
  - `25p`: `v0.2.0` `4/4` (`1.000`), `v0.3.0` `4/4` (`1.000`), `v0.3.1` **`4/4` (`1.00000`, `0` non-BG FP, `6.74 s`)**
  - `100p`: `v0.2.0` `4/4` (`1.000`), `v0.3.0` **`3/4` (`0.85977`, DROPPED)**, `v0.3.1` **`4/4` (`1.00000`, `0` non-BG FP, `7.63 s`)**
- **1M HG001 index-hopping bleed (`hop_0p01pct` = 100p, `hop_0p05pct` = 500p):**
  - `100p`: `v0.2.0` `[287,573,1280]` (`573` `1.000`), `v0.3.0` **`[287,1280]` (`573` `0.85464`, DROPPED)**, `v0.3.1` **`[287,573,1280]` (`1.00000`)**
  - `500p`: `v0.2.0` `[287,573,1280]` (`0.92384`), `v0.3.0` `[287,573,1280]` (`0.92384`), `v0.3.1` **`[287,573,1280]` (`0.92384`)**

**Synthetic 30% 3'-trimmed PCR-duplicate ladder (`test_v031_regressions.py`):**

| Pairs | `v0.2.0` called (ANI) | `v0.3.0` called (ANI) | `v0.3.1` called (ANI) |
|---:|---|---|---|
| `25` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `50` | `1` (`1.00000`) | `1` (`0.90799`) | `1` (`1.00000`) |
| `75` | `1` (`1.00000`) | `1` (`0.91728`) | `1` (`1.00000`) |
| `100` | `1` (`1.00000`) | `1` (`0.93418`) | `1` (`1.00000`) |
| `150` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `200` | `1` (`1.00000`) | `1` (`0.94870`) | `1` (`1.00000`) |
| `300` | `1` (`1.00000`) | `1` (`0.97016`) | `1` (`1.00000`) |
| `500` | `1` (`1.00000`) | `1` (`0.98516`) | `1` (`1.00000`) |
| `1000` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |

**Real *E. coli* `SRR20677273` (`core305`):**

| Pairs | `v0.2.0` called (ANI) | `v0.3.0` called (ANI) | `v0.3.1` called (ANI) |
|---:|---|---|---|
| `25` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `50` | `1` (`0.99940`) | `1` (`0.99970`) | `1` (`0.99944`) |
| `100` | `1` (`0.99910`) | `1` (`0.87783`) | `1` (`0.99885`) |
| `150` | `1` (`0.99925`) | `0` (`0.89727`) | `1` (`0.99906`) |
| `200` | `1` (`0.99922`) | `1` (`0.92130`) | `1` (`0.99903`) |
| `300` | `1` (`0.99929`) | `1` (`0.95054`) | `1` (`0.99911`) |
| `500` | `1` (`0.99898`) | `1` (`0.93542`) | `1` (`0.99885`) |
| `1000` | `1` (`0.96604`) | `1` (`0.95014`) | `1` (`0.96604`) |

**Real *K. pneumoniae* `SRR6985677` (`bb_clinical_2500`):**

| Pairs | `v0.2.0` called (ANI) | `v0.3.0` called (ANI) | `v0.3.1` called (ANI) |
|---:|---|---|---|
| `10` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `25` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `50` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `100` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `200` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `300` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `500` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |
| `1000` | `1` (`1.00000`) | `1` (`1.00000`) | `1` (`1.00000`) |

**Real *K. pneumoniae* `SRR12707110` (`core305`):**

| Pairs | `v0.2.0` called (ANI) | `v0.3.0` called (ANI) | `v0.3.1` called (ANI) |
|---:|---|---|---|
| `10` | `0` (`1.00000`) | `0` (`1.00000`) | `0` (`1.00000`) |
| `25` | `0` (`1.00000`) | `0` (`1.00000`) | `0` (`1.00000`) |
| `50` | `0` (`0.99928`) | `0` (`0.99959`) | `0` (`0.99927`) |
| `100` | `0` (`1.00000`) | `0` (`0.88023`) | `0` (`1.00000`) |
| `200` | `0` (`1.00000`) | `0` (`0.88870`) | `0` (`1.00000`) |
| `300` | `0` (`0.89361`) | `0` (`0.90575`) | `0` (`0.89361`) |
| `500` | `0` (`0.88235`) | `0` (`0.89499`) | `0` (`0.88235`) |
| `1000` | `0` (`0.88081`) | `0` (`0.88840`) | `0` (`0.88081`) |

### 5D. Mapped Structureless Chimeric Null, R6 Boundary Probe, and Reference-FASTA RC
- **Mapped structureless null — subset (`core305[:40]`, first 40 manifest rows)** (30-bp pieces stitched into 2x150 PE, exercising chaining, EM, dedup, and sketch):

| Pairs | Microbial reads | `v0.2.0` (sp / gen / fam) | `v0.3.0` (sp / gen / fam) | `v0.3.1` (sp / gen / fam) |
|---:|---:|---|---|---|
| `10000` | `2,685` | `0 / 0 / 22` | `0 / 6 / 22` | `0 / 0 / 22` |
| `100000` | `27,281` | `0 / 0 / 2` | `0 / 0 / 22` | `0 / 0 / 22` |
| `1000000` | `273,439` | `0 / 0 / 0` | `0 / 0 / 22` | `0 / 0 / 22` |

- **Mapped structureless null — all `305/305` `core305` genomes** (30-bp pieces stitched into 2x150 PE, seed 4242, `0` species at every size; genus/family counts rise when all 305 genomes are sampled):

| Pairs | Microbial reads | `v0.2.0` (sp / gen / fam) | `v0.3.0` (sp / gen / fam) | `v0.3.1` (sp / gen / fam) |
|---:|---:|---|---|---|
| `10000` | `4,718` | `0 / 35 / 96` | `0 / 38 / 98` | `0 / 37 / 98` |
| `100000` | `47,270` | `0 / 0 / 104` | `0 / 1 / 137` | `0 / 0 / 129` |
| `1000000` | `474,502` | `0 / 0 / 0` | `0 / 0 / 89` | `0 / 0 / 31` |

- **R6 6-seed exact-boundary probe** (seeds 19–24, 1.5 Mb genome, 12,000 PE150 pairs, 0.5% error): at true ANI `0.950`, `v0.2.0` calls `0/6` (mean `0.94857`), `v0.3.0` calls `6/6` (mean `0.95134`), `v0.3.1` calls `0/6` (mean `0.94695`); at true ANI `0.960`, all three call `6/6` (`0.96111` / `0.96091` / `0.95881`).
- **Full reference-FASTA reverse complement (`dev30` 30 genomes + 9,866 AMR CDS, `v0.3.1`):** Zymo D6300 (`ERR2984773`): `0/9` species differ (`max |Δ seq| = 6.94e-5`, `max |Δ ANI| = 1.00e-5`), `2/140` AMR calls differ (`140` fwd vs. `138` RC). `SRR12707110`: `0/1` species differ, `0/57` AMR calls differ. SE read RC (`SRR172902`, `6.56M` reads on `v0.3.0`) is byte-identical across all 4 TSVs.

### 5E. v0.3.2 Updates — `R2a`, `E3`, Strong–Markov OOA, Canonical Build, and Chimeric-Null Control
- **Supported-rank rule (`R2a`) & Strong–Markov OOA:** Verified across the 3,024-run uniform grid (`fp_le94 = 1/1,512` vs. v0.3.1 `135/1,512` in `e1_rule_summary.json`; `c_95 = 2/252`; `PE150` `12/12` at `a >= 0.98` from 10 pairs and `a = 0.96` from 100 pairs) and both real-ONT mutated-reference arms (`real_ont_kpneumoniae` `0/30` FP vs. v0.3.1 `15/30`, `4/10` TP at `1.00`; `real_ont_paeruginosa` `0/30` FP vs. v0.3.1 `13/30`, `10/10` TP). Zero called species report `estimated_ani < 0.95`.
- **Host OOA variance (`O(1/N)` Cochran sandwich), fast-path-only accumulation, & `Z_99` gate:** Pre-release review identified an `O(1)` per-read dispersion term `(rss - rss_bin) / see` inside an earlier `v0.3.2` candidate's `var_theta_host` that inflated host SE 24–28x (dropping `Gu 2021 ONT` to `0/0` and shrinking `zymo_d6300_ont_gridion`'s host-vs-`theta_ub` gap to `1.93 sigma`, losing both 1639 and 96241 under `Z_99`). Removing `var_between_p` (relying on `O(1/N)` Cochran sandwich `var_sand` + Wilson floor; Alu/LINE repeat-bloom heterogeneity is handled at `O(1/N)` rather than an `O(1)` floor), accumulating `accum_host_ooa` on fast-path host reads only (excluding slow-path host reads passing `hh >= m_req` that fail `frac >= host_min_frac`; `accum_host_ooa` already skips `hh < m_req`), and retaining `Z_99 = 2.3263479` (hardcoded normal quantile matching `Phi^{-1}(1 - 0.01)`) raises `zymo_d6300_ont_gridion`'s rejection gap to `+20.5 sigma` (`11/0/0`, `F1 = 1.0000`), restores `Gu 2021 ONT` to `3/3` confirmed primary pathogens (`6/6` host retained, SE `0.002–0.006`), and retains `host` on `25/27` real human-host samples (`6/6` Gu ONT, `8/8` CSF v1, `4/4` `clin_spike_*`, `7/8` CSF v3; `patmg` and `csf_v3_SRR8581019` exceed `theta_ub` at `> 2.33 sigma` and fall back to `quality_unverified`) and `21/21` synthetic `with_host` `ident100` cells. *(Fast-path-only bias on truth-known 2 kb uniform-error reads, 4,000 host reads: `0.000` at `<= 6%` error, `-0.001` at `10%` [`0.0990` vs. `0.1000`], and `-0.014` conservative downward bias at `13%` [`0.1160` vs. `0.1298`], with `0` call changes in 48 synthetic cells; an exact fast-path-truncated `m_req(n)` derivation is queued for v0.4.0. Restoring slow-path accumulation drops `Gu 2021 ONT` from `3/3` to `0/3` because `th_h` exceeds `th_ub` past `Z_99`. Two host-source retention rows are omitted from `bench_v032.json` because v0.3.1 lacks `error_rate_source`.)*
- **`F3-dual` (`th_g + ANI_Z_95 * sqrt(v_jack + v_ooa) < 0`) bias check (paired with v0.3.1):** `const_Q10 @ eps = 0` (`n = 6`): v0.3.1 `MAE = 0.100000` -> v0.3.2 `MAE = 0.000000` (`max = 0.000000`, `12/12` TP); `div93` (`n = 42`): v0.3.1 `8` FP -> v0.3.2 `0` FP (`PE150: 0, SE75: 0, ONT_2kb: 0`). On `cami2_patmg_clinical`, `F3-dual` shifts calls `8 -> 10` (`+1303` *S. oralis* `same_species_ge095`, `+2006980` `other_species_wins`).
- **Paired quality-swap invariance (`quality_swap_invariance_v032.json`, up to 200k reads/file, v0.3.1 on a v0.3.1-built `core305.lit`):** Across 10 real mocks x 5 variants (`orig/Q40/Q20/Q10/fasta`), v0.3.1 flips `26` species calls vs. v0.3.2 `0`. Across 8 CSF v1 runs x 3 variants (`orig/Q40/Q10`), v0.3.1 flips `73` calls vs. v0.3.2 `0` (`99 -> 0` total on exact final binary `4780fe0c...`).
- **Paired competitive 8,821-genome clinical confirmation (`e2_competitive_csf_8500_v031_vs_v032.json`, v0.3.1 on v0.3.1-built `core305.lit` + `bb_clinical_2500`, up to 400 emitted reads/call, `minimap2 -x sr -c -N 20 -p 0.85`, `blen >= 40`, `0` undetermined):**
  - *Tie-margin rule (`AS1 - AS2 >= 10` between top-2 distinct species, `>= 3` decisive reads, deterministic tie-break `(AS, n_match, taxid)`):* CSF v1: v0.3.1 `96/156` (`61.5%`, `59` other-wins, `1` `< 0.95`) -> v0.3.2 `79/91` (`86.8%`, `12` other-wins, `0` `< 0.95`; `-80%`). CSF v3: v0.3.1 `42/61` (`68.9%`, `18` other-wins, `1` `< 0.95`) -> v0.3.2 `38/43` (`88.4%`, `5` other-wins, `0` `< 0.95`; `-72%`). `cami2_patmg_clinical`: v0.3.1 `20/31` (`64.5%`, `11` other-wins) -> v0.3.2 `8/10` (`80.0%`, `2` other-wins, `0` `< 0.95`; `-82%`). Lost confirmed calls: `37/158` (`18/96` CSF v1, `6/42` CSF v3, `13/20` `patmg`) vs. `4` gained (`1 + 2 + 1`).
  - *Strict-primary rule (no tie margin; includes reads tying equally well across species; `other_species_wins` iff `other > same`):* CSF v1: `85/156` (`54.5%`) -> `70/91` (`76.9%`); CSF v3: `37/61` (`60.7%`) -> `34/43` (`79.1%`); `patmg`: `17/31` (`54.8%`) -> `8/10` (`80.0%`). Lost confirmed calls: `31/139` (`16/85`, `5/37`, `10/17`) vs. `4` gained (`1 + 2 + 1`).
  - *Notable lost/ascended confirmed calls:* Varicella-zoster virus (`3050294`) in CSF v3 `SRR8580949` (`66/66` unique-best reads at identity `1.0`) drops out because higher estimated ANI (`0.99296 -> 0.99710`) increases expected effective bins (`105 -> 116`), shifting `obs/exp` from `0.1017` to `0.0990 < MIN_UNIFORMITY_RAW = 0.10` (`MIN_UNIFORMITY_RAW` is promoted to open: `+2/-0` at `0.05`, `+0/-8` at `0.20` across 22 clinical runs). HIV-1 in `SRR8580949` (`14,099` reads, `381/381` unique-best) ascends to genus rank (point ANI `0.953`, lower-bound species gate not met). On `v0.3.2`, reported `estimated_ani` on *refused* (`called = 0`) borderline relatives can be slightly higher than v0.3.1 when `eps_hat` absorbs unindexed divergence, with no false species call; and `F1` reduces to `ani_lo_call >= c && ani_jack_hi >= c` in the jackknife branch.
- **Real *K. pneumoniae* `SRR12707110` ladder (coordinate-sorted FASTQ):** Raw `SRR12707110` (`1,473,923` pairs) is coordinate-sorted, so the v0.3.1 head-of-file slice above (`10–1,000` pairs) covered only 4–7 of 4,096 bins. Striding uniformly across all `1,473,923` pairs, v0.3.2 calls *K. pneumoniae* (573) at `8/8` depths (`10..1,000` pairs) with calibrated ANI `0.99602–0.99902` (v0.3.1 clamped to `1.00000`).
- **Task B mosaic/conserved-block limit:** On genomes where 31% of bins are conserved at `0.95` local identity (realized genome-wide containment `~0.903 < 0.95`), independent breadth and local identity gates can both pass at low-to-moderate depth because `eff_b = B * ANI_ooa^23` scales expected breadth to `30.7%`, until depth enables `ani_jack` rejection.
- **Mapped structureless 30-bp chimeric null (paired on exact same draws & v0.3.1-built `core305.lit`, `seed = 4242`, `all305` `> 10 kb` pool = `269` genomes):** `first40` (`10k/100k/1M`): v0.3.1 `0/0/0` sp (`1/0/0` gen, `22/22/22` fam) -> v0.3.2 `0/0/17` sp (`0/1/22` gen, `7/17/22` fam); `all305`: v0.3.1 `0/0/0` sp (`40/0/0` gen, `80/105/23` fam) -> v0.3.2 `0/17/66` sp (`2/62/124` gen, `8/82/118` fam). Removing the `ani_jack_lo` rescue alone lowers `all305` `100k` from `17` to `5`. `Q40` vs. `Q8` control (`10k` identical pairs, v0.3.1 on v0.3.1-built index): on `smallest15`, v0.3.1 calls `0` (`Q40`) and `11` (`Q8`) vs. v0.3.2 `11` (`Q40`) and `11` (`Q8`); on `first40`, v0.3.1 calls `0` (`Q40`) and `36` (`Q8`) vs. v0.3.2 `0` (`Q40`) and `0` (`Q8`). Genuine structureless nulls (`random_dna_150bp` `1k–250k`, `hg002_ilmn` `1k–500k`, `trap_null_50k`, `null_random_100k`) remain `0/0/0/0`. A derived chimera filter is queued for v0.3.3/v0.4.0.

### 5F. v0.4.0 Updates — Certified EM Solver, Read-Once Streaming, and Calibration
- **EM Convergence & Speed (`track1_c1` integrated, binary `36e5f1f4...`):** Open `bb_eval` (`19` datasets): `0/19` non-converged (was `4/19`), total wall `1,424.0 s -> 528.8 s` (`2.69x` faster), `mean_amr_plus_family_f1 = 0.8862` (exact match), `mean_mock_f1_reconciled = 0.7500` (vs. `0.7521`; `-0.0021` from calling *E. coli*'s integrated prophage `Peduovirus P24E6b` `2844222` on `zymo_d6331_hifi` after chimera filtering removes host–prophage junction reads). `TOL_NATS = 1e-3` nats yields `0/0/0/0` flips at `5e-4 / 2e-3` on the C3 corpus, and passes all three `2^27` shared-row dilution instances within `TV <= 3.9e-6`. Also eliminates catastrophic floating-point cancellation near tight nats certificates via exact `gs - H*(y - x0)` residuals and shift-invariant `gd = sum (long double)(gs - 1.0) * (y - x0)` (fixing a `1.0 * O(1e-16)` simplex-normalization stall at `kkt = 3.3e-10` on `strmgCAMI2_sample_0`, converging at iter 21 on `bb_refseq_8500` to `em_kkt_gap = 7.0388e-14`, `em_nats_gap = 7.443e-07` (`106.5 s` mmap / `132.6 s` stream)).
- **Read-Once Streaming (`C2-stream`, `FORMAT_VERSION = 2` unchanged, `index_io.hpp` `build_index` untouched):** Join-only (`4,096`-key standalone test harness, `enospc_and_as256_receipt.json`) under `256 MiB` `RLIMIT_AS` passes on `core305` (`17.9 MiB`), `bb_clinical_2500` (`17.9 MiB`), and `bb_refseq_8500` (`48.78 GB` -> `17.0 MiB`, `read_bytes == body_bytes == advised`). `232/232` static bit-flips refused, `5/5` `shim.c` 2nd-read column-boundary probes read-once (`flip_on=1` `rc=2`, `flip_on=2` `rc=0`), `prefix[2^22] == n_keys` verified (on open in `mmap`, end of directory pass in `stream`; `stream` mode rejects reads with syncmer positions `>= 2^24`), forced-spill `EFBIG` test harness (`stripe_ram_budget = 1024`, `RLIMIT_FSIZE = 16384`, `SIGXFSZ = SIG_IGN`, proxy for `ENOSPC`) returns `rc = 2` with `0` leftover temp or output files. Streaming spills temporary query/anchor batches into unlinked files (`6.2–24.0 GB (`D6300`: `24.0 GB`)` for 8.8M–20M PE reads on `bb_refseq_8500`); `POSIX_FADV_DONTNEED` is issued on the source FD (`cgroup memory.peak` is logged when exposed by the kernel). Format v2's ~200-byte `[16..hdr_off)` metadata JSON + alignment padding checksum gap remains deferred to Format v3 to preserve backward compatibility with existing `.lit` indexes.
- **Chimera Filter (`fd2 > 0 && fd2 >= cd2`) & Clinical Recall:** `mapped_structureless` (`first40` & `all305` `>10 kb`, `269` genomes, `10k/100k/1M`): **`0/0/0` species on both `Q40` and `Q8`** (was `0/0/17` and `0/17/66`; `all305` 1M microbial reads drop `426,999 -> 814`). On `bb_refseq_8500` 8,821-genome paired competitive confirmation (`AS1 - AS2 >= 10`, `blen >= 40`, `>= 3` decisive reads): CSF v1 `79/91 (86.8%) -> 81/93 (87.1%)` (`12 -> 12` other-wins), CSF v3 `38/43 (88.4%) -> 39/44 (88.6%)` (`5 -> 5` other-wins; VZV `3050294` recovered at `ANI = 0.99744`, `log10 BF = 19.336`, `q = 3.07e-19`), `patmg` `8/10 (80.0%) -> 10/14 (71.4%)` (`+2` confirmed, `+2` other-wins from retaining human host). Strict-primary: CSF v1 `70/91 -> 73/93`, CSF v3 `34/43 -> 36/44`, `patmg` `8/10 -> 10/14`. Extreme 100%-junction 4 kb HGT reads at 10% error (0% non-junction reads) drop `2 -> 0` species called (5/6 lower-error/mixed HGT controls remain `2/2` with `93–99%` reads kept).
- **Host OOA Stopping Time & Pooling:** 2 kb uniform-error host bias (`4,000` reads x 3 seeds): `0%: 0.0000`, `2%: +0.00002`, `4%: -0.00001`, `6%: -0.00001`, `8%: +0.00016`, `10%: 0.00000` (was `-0.00076`), `13%: +0.00082` (was `-0.01423`). `27/27` real human-host samples retain `host` (up from `25/27`); `Gu ONT` `3/3`, `CSF v2` `113/113`, `GridION` `11/0/0`, `const_Q10 @ eps=0` `MAE = 0.000000`, `div93` `0/42` FP, `atcc_msa1003` recovers `1660` (`F1 = 0.93023`, `20/3/0`).
