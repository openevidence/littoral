# LITTORAL

**Zero-tuning clinical metagenomics profiler with read-once low-RAM streaming, certified EM, pathogen detection, strain resolution, and AMR profiling.**

LITTORAL profiles paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads in one unified C++20/Python core. It pairs canonical open-syncmer indexing and built-in human host depletion with collinear chaining, certified active-set/matrix-free EM, 1:1 decoy FDR, and dual ANI estimation.

## What's new in 0.14.0 (vs. 0.13.0)

- **Consensus-first nucleotide and protein AMR readout (`resist.hpp`):** Replaces the legacy k-mer seed-survival AMR pipeline (-800 net lines in `profiler.hpp`, retiring 4 open AMR constants and 7 flat legacy constants) with palindromic open-syncmer window recruitment (k = 15, s = 11, 256 bp windows with multi-window collinear linking for noisy long reads), canonical window deduplication (exact 1x vs. Nx PCR-duplication invariance and O(unique windows) high-copy plasmid scaling), Gumbel extreme-value consensus readout, continuous terminal truncation weighting, frame-0 protein translation, and official NCBI AMRFinderPlus 2024-07-22.1 family/allele naming (Public Domain, bundled in compressed binary form via fast `.incbin` assembly). Open-AMR CDC/FDA F1 jumps from 0.8718 to 0.9969 exact (+12.51 pp vs. 0.13.0, +13.56 pp ahead of KMA, 0 false negatives across all 4 isolates) and from 0.9084 to 0.9969 family (+8.85 pp vs. 0.13.0, +9.81 pp ahead of KMA). On an independent 48-isolate 12-species validation cohort, macro F1 reaches 0.9393 exact and 0.9536 family with 309/335 (92.24%) short-gene (<= 650 bp) recall, while CAMI II PacBio CLR long-read AMR recovery rises from 56 to 121 unique genes (116/121 confirmed by paired Illumina short reads) and 20k-read low-depth CDC/FDA isolates hold 0.4963 exact / 0.5181 family F1.
- **Faster 8,522-genome profiling and lower 1.57–1.58 GiB streaming RAM:** Parallelizes per-genome sketch-event accumulation and post-EM ANI/jackknife loops, deletes `sh_raw_sk` hash-table overhead, and bounds glibc malloc arena retention in streaming mode (`mallopt(M_ARENA_MAX, 4)` when `MALLOC_ARENA_MAX` is unset). On the 48.8 GB 8,522-genome marine short-read benchmark (16 threads), mmap runtime drops 1.08x further (36.7 s to 34.1 s, -180 MB RSS), streaming peak RSS drops -164 MB from 1.73 GiB down to 1.57 GiB (and runs 1.08x faster at 1.58 GiB under a hard 2.0 GiB container memory cap), and long-read streaming speeds up 1.04x (25.9 s to 24.8 s).
- **Retires `c_tilt = 5.0` open cliff to protect diverged conspecific recall and abundance L1:** Removes the uncalibrated 5x spatial OOA tilt multiplier (`spatial_ooa_jensen_dlogp`, `OoaSpatialMap`) after observing it depress genuine high-abundance diverged conspecific subspecies on 2,506-genome databases (such as *Fusobacterium nucleatum* in CAMI II airways), while retaining Benjamini-Hochberg occupancy FDR (`sp_occ_q_bh`) and bringing open sensitivity constants from 26 to 25 across 88 audited constants (net -1 vs. 0.13.0, -3 vs. 0.12.0).
- **Honest tradeoffs:** Retiring `c_tilt = 5.0` returns Open-LSO sister false positives from 0/8 to 0.12.0's 2/8 (*K. variicola* -> *K. pneumoniae* and *S. mitis* -> *S. parapneumoniae*, total calls 6 to 8, titration 8/14 to 14/14) and shifts Open-2500 mean F1 by -0.09 pp (0.6189 to 0.6179; +2.23 pp ahead of Sylph) and Open-2500 L1 by +0.0014 (0.7248 to 0.7262). Running full consensus-first AMR readout across 232 AMR genes in the 408-strain `bb2500` `cami2_strain_sr_s0` mixture adds +6.96 s (24.36 s to 31.32 s) and +38.9 MB mmap RSS, while `bb8500` `strain_lr_s0` stream RSS rises +53.3 MB (to 1.31 GiB) as long-read AMR recovery more than doubles (56 to 121 unique genes).

### Summary of 0.14.0 vs. 0.13.0 improvements

| Benchmark suite | 0.13.0 | 0.14.0 | Delta |
|---|---:|---:|---:|
| Real vetted Zymo/D6331 mocks (n = 9, mean F1) | 0.9097 | 0.9097 | 0.00 pp (+5.69 pp vs. Sylph) |
| Open-2500 community benchmark (n = 16, mean F1) | 0.6189 | 0.6179 | -0.09 pp (+2.23 pp vs. Sylph) |
| Open-8500 community benchmark (n = 12, mean F1) | 0.7683 | 0.7683 | 0.00 pp (+6.52 pp vs. Sylph) |
| Open-2500 abundance error (n = 16, mean L1, lower better) | 0.7248 | 0.7262 | +0.0014 |
| Open-8500 abundance error (n = 12, mean L1, lower better) | 0.6646 | 0.6646 | 0.0000 |
| Open-AMR CDC/FDA isolates (n = 4, exact F1) | 0.8718 | 0.9969 | +12.51 pp (+13.56 pp vs. KMA) |
| Open-AMR CDC/FDA isolates (n = 4, family F1) | 0.9084 | 0.9969 | +8.85 pp (+9.81 pp vs. KMA) |
| Independent 48-isolate 12-species AMR (exact / family F1) | — | 0.9393 / 0.9536 | +15.10 / +10.85 pp vs. 0.12.0; 92.24% <= 650 bp |
| CAMI II PacBio CLR long-read AMR calls (unique genes) | 56 | 121 | +65 unique genes (116/121 in paired Illumina) |
| Open-LSO sister false positives (total calls) | 0/8 (6) | 2/8 (8) | +2 sister FPs (retiring c_tilt = 5.0 cliff) |
| Clinical pathogen spike-ins (1M & 10M host, 10 & 25 pairs) | 16/16 | 16/16 | 0 non-background FPs |
| Low-abundance co-infection controls (down to 5e-5) | 12/12 | 12/12 | 0 false rejections |
| 8,522-genome marine SR runtime (16t, mmap / stream) | 36.7 s / 41.4 s | 34.1 s / 41.4 s | 1.08x mmap; stream peak RSS 1.73 to 1.57 GiB |

All 63 benchmark tasks pass with 0 failed runs, 0 non-converged EM runs, 0 NaN/Inf values, and 0 low-ANI (< 0.90) calls. All 5 null classes pass with 0 algorithmic false calls (0 species and 0 AMR false calls across random DNA, human HG001, amplicon, homopolymer, and reversed-read controls) and byte-identical shuffle, mate-swap, ONT reverse-complement, thread, and streaming-vs-mmap invariance.

<details>
<summary>Earlier release notes (0.13.0 vs. 0.12.0)</summary>

## What's new in 0.13.0 (vs. 0.12.0)

- **Pure-CPU Projected Active-Set EM and parallel read-once streaming:** Solves equivalence-class abundance via exact column orbits, active-set BFGS, and secant-envelope Cholesky with zero external linear-algebra dependencies, paired with prefix-partitioned parallel streaming Pass 2 (supporting both stored-decoy and query-side-decoy indexes). On the 48.8 GB 8,522-genome marine short-read benchmark (16 threads), wall time drops 1.38x in mmap mode (54.6 s to 39.6 s) and 1.61x in streaming mode (89.2 s to 55.5 s), with 100% byte-identical outputs across mmap, streaming, and thread counts.
- **Zero sister false positives on absent-species isolates:** Physical-coordinate 1 kb spatial out-of-anchor locus ANOVA with duplication-invariant variance scaling and a survivor-bias sign guard (c_tilt = 5.0) eliminates all sister-species false positives on Open-LSO (2/8 down to 0/8; total calls 8 to 6; depth titration 14/14 down to 8/14) while preserving PacBio CLR recall on Zymo D6310 (0.7500).
- **Library-scaled AMR cross-talk rejection and DB-size-invariant occupancy FDR:** Evaluates deduplicated AMR molecule counts against library-scaled index-hopping background (AMR_XTALK_SHARE = 0.05), lifting Open-AMR CDC/FDA F1 to 0.8718 exact and 0.9084 family (+1.05 pp exact and +0.96 pp family ahead of KMA). Replacing Bonferroni occupancy scaling with Benjamini-Hochberg FDR over active candidates restores ATCC MSA-1003 HiFi to 0.9744 (tying Sylph) and lifts Open-2500 to 0.6189 (+2.32 pp ahead of Sylph) while retiring 4 open sensitivity constants (26 open of 83 audited, net -2).
- **Memory and honest tradeoffs:** Storing sparse-to-dense 1 kb spatial OOA summaries and parallel streaming buffers adds +2.97 s and +117 MB (+0.76%) mmap RSS on bb2500 strain_sr_s0, +200 MB (+0.42%) mmap RSS on 8,522-genome marine_sr_s0, and +86.7 MB streaming RSS on 8,522-genome marine_sr_s0 (1.72 GiB peak; ERR11422908 adds +26.9 MB and strain_lr_s0 +2.4 MB while running 1.07x and 1.32x faster). Open-8500 mean F1 is essentially unchanged (-0.004 pp, 0.7683 to 0.7683; +6.52 pp ahead of Sylph) while both Open-2500 and Open-8500 abundance L1 improve.

### Summary of 0.13.0 vs. 0.12.0 improvements

| Benchmark suite | 0.12.0 | 0.13.0 | Delta |
|---|---:|---:|---:|
| Real vetted Zymo/D6331 mocks (n = 9, mean F1) | 0.9097 | 0.9097 | 0.00 pp (+5.69 pp vs. Sylph) |
| Open-2500 community benchmark (n = 16, mean F1) | 0.6164 | 0.6189 | +0.24 pp (+2.32 pp vs. Sylph) |
| Open-8500 community benchmark (n = 12, mean F1) | 0.7683 | 0.7683 | 0.00 pp (+6.52 pp vs. Sylph) |
| Open-2500 abundance error (n = 16, mean L1, lower better) | 0.7267 | 0.7248 | -0.0019 |
| Open-8500 abundance error (n = 12, mean L1, lower better) | 0.6663 | 0.6646 | -0.0018 |
| Open-AMR CDC/FDA isolates (n = 4, exact F1) | 0.8576 | 0.8718 | +1.42 pp (+1.05 pp vs. KMA) |
| Open-AMR CDC/FDA isolates (n = 4, family F1) | 0.8936 | 0.9084 | +1.48 pp (+0.96 pp vs. KMA) |
| Open-LSO sister false positives (total calls) | 2/8 (8) | 0/8 (6) | -2 sister FPs (-2 total calls) |
| Clinical pathogen spike-ins (1M & 10M host, 10 & 25 pairs) | 16/16 | 16/16 | 0 non-background FPs |
| Low-abundance co-infection controls (down to 5e-5) | 12/12 | 12/12 | 0 false rejections |
| 8,522-genome marine short-read runtime (16t, mmap / stream) | 54.6 s / 89.2 s | 39.6 s / 55.5 s | 1.38x / 1.61x faster |

All 63 benchmark tasks pass with 0 failed runs, 0 non-converged EM runs, 0 NaN/Inf values, and 0 low-ANI (< 0.90) calls. All 5 null classes pass with 0 algorithmic false calls and byte-identical shuffle, mate-swap, ONT reverse-complement, thread, and streaming-vs-mmap invariance.

</details>

<details>
<summary>Earlier release notes (0.12.0 vs. 0.11.0)</summary>

## What's new in 0.12.0 (vs. 0.11.0)

- **Outlier calibration, unpruned equivalence classes & host-Bloom guard:** Rescales outlier TAU2_0 to 1 / d_act (tracked open; lifting ERR11422908 and SRR12829161), retires MAX_FRAG_CANDS + BLEED_QD_CUTOFF (lifting SRR15702472 to 1.0000), and guards host error calibration, reaching 0.9097 on 9-Zymo mocks (+5.69 pp vs. Sylph, 5W/3T/2L).
- **Exact truncated-Poisson IQM, aligned-span bases & spike-cleaned mass floor:** Inverts exact truncated-Poisson IQM (within 0.35% across 0.75x to 60x and 0.2% across 1.5x to 30x under Poisson coverage) and combines aligned-span bases with a clean_frac mass floor, cutting Open-2500 (PacBio L1 0.7098 to 0.6151) and Open-8500 L1.
- **Renewal error-bleed thinning & 4 genuinely retired open cliffs:** Attenuates noisy long-read bleed via interior (K - 1)/2-mer renewal thinning (lifting Open-8500 to 0.7683, +6.52 pp vs. Sylph; cami2_strain_lr_s0 0.4516 to 0.5000) and genuinely retires 4 open constants (28 open of 80 audited).
- **Memory, timing & honest tradeoffs:** Retiring MAX_FRAG_CANDS adds +117.0 MB (+0.76%) mmap RSS and +1.65 s on strain_sr_s0; retiring C08_INDEL_PCT adds +1 FP on atcc_msa1003_hifi (Open-2500 -0.15 pp, 0.6180 to 0.6164); streaming times overlap 0.11.0 (full tradeoff details in CHANGELOG.md).

### Summary of 0.12.0 vs. 0.11.0 improvements

| Benchmark suite | 0.11.0 | 0.12.0 | Delta |
|---|---:|---:|---:|
| Real vetted Zymo/D6331 mocks (n = 9, mean F1) | 0.8939 | 0.9097 | +1.58 pp (+5.69 pp vs. Sylph) |
| Open-2500 community benchmark (n = 16, mean F1) | 0.6180 | 0.6164 | -0.15 pp (+2.08 pp vs. Sylph) |
| Open-8500 community benchmark (n = 12, mean F1) | 0.7659 | 0.7683 | +0.24 pp (+6.52 pp vs. Sylph) |
| Open-2500 abundance error (n = 16, mean L1, lower better) | 0.7336 | 0.7267 | -0.0069 |
| Open-8500 abundance error (n = 12, mean L1, lower better) | 0.6683 | 0.6663 | -0.0020 |
| Open-AMR CDC/FDA isolates (n = 4, exact F1) | 0.8576 | 0.8576 | 0.00 pp (within 0.38 pp of KMA) |
| Open-AMR CDC/FDA isolates (n = 4, family F1) | 0.8936 | 0.8936 | 0.00 pp (within 0.52 pp of KMA) |
| Open-LSO sister false positives (total calls) | 2/8 (9) | 2/8 (8) | 0 sister FPs (-1 total call) |
| Clinical pathogen spike-ins (1M & 10M host, 10 & 25 pairs) | 16/16 | 16/16 | 0 non-background FPs |
| Low-abundance co-infection & extreme-GC controls (down to 5e-5) | 20/20 | 20/20 | 0 false rejections |

All 63 benchmark tasks pass with 0 failed runs, 0 non-converged EM runs, 0 NaN/Inf values, and 0 low-ANI (< 0.90) calls.

</details>

<details>
<summary>Earlier release notes (0.11.0 vs. 0.10.0)</summary>

## What's new in 0.11.0 (vs. 0.10.0)

- **Microbial cross-talk null with global 16 KB HyperLogLog (`5e-6 * N_mol`):** Models index-hopping from distinct coarse-binned microbial signatures (excluding host reads; duplicate-invariant `N_mol` count) with separate sibling-bleed and cross-talk nulls, lifting 9-mock F1 0.8562 to 0.8939 (+4.11 pp vs. Sylph; 4W/4T/2L across 10 mocks).
- **Lander-Waterman locus-bleed ceiling, shared-bin attribution, & cross-talk null:** Combined, these lift Open-2500 F1 0.6062 to 0.6180 (+2.23 pp vs. Sylph; L1 0.7346 to 0.7336), lift Open-8500 F1 0.7591 to 0.7659 (+6.29 pp vs. Sylph; `cami2_strain_sr_s0` 0.5714 to 0.6286), and cut Open-LSO calls 11 to 9.
- **Chromosomal-calibrated PE AMR bridging & SRA-lite Q=30 outlier filter:** Adds fixed O(na) mean-SE PE AMR bridging (holding Open-AMR 0.8576/0.8936 while lifting short-read/diverged recall), retires the 0.5%/256-fragment anchor step with outlier-filter `--alpha` monotonicity on (0, 0.5), logs `lof_filtered_taxids`, lowers peak RSS (-10.8 to -14.2 MB), and runs at 1.02x–1.03x wall time.
- **Honest tradeoffs:** Coarse signature binning levels off per genome (~8 pairs at 200k, ~14 at 1M, ~20 at 4M, ~25 at 10M single-species PE; 3 reads at N_mol = 40 clinical spikes); PE AMR bridging raises short-gene (<= 650 bp) internal-deletion calls and minority outlier caveats remain (`CHANGELOG.md`, `METHOD.md`).

### Summary of 0.11.0 vs. 0.10.0 improvements

| Benchmark suite | 0.10.0 | 0.11.0 | Delta |
|---|---:|---:|---:|
| Real vetted Zymo/D6331 mocks (n = 9, mean F1) | 0.8562 | 0.8939 | +3.77 pp (+4.11 pp vs. Sylph) |
| Open-2500 community benchmark (n = 16, mean F1) | 0.6062 | 0.6180 | +1.18 pp (+2.23 pp vs. Sylph) |
| Open-8500 community benchmark (n = 12, mean F1) | 0.7591 | 0.7659 | +0.68 pp (+6.29 pp vs. Sylph) |
| Open-2500 abundance error (n = 16, mean L1, lower better) | 0.7346 | 0.7336 | -0.0010 |
| Open-8500 abundance error (n = 12, mean L1, lower better) | 0.6682 | 0.6683 | +0.0002 |
| Open-AMR CDC/FDA isolates (n = 4, exact F1) | 0.8576 | 0.8576 | 0.00 pp (within 0.38 pp of KMA) |
| Open-AMR CDC/FDA isolates (n = 4, family F1) | 0.8936 | 0.8936 | 0.00 pp (within 0.52 pp of KMA) |
| Open-LSO sister false positives (total calls) | 2/8 (11) | 2/8 (9) | -2 total calls |
| Clinical pathogen spike-ins (1M & 10M host, 10 & 25 pairs) | 16/16 | 16/16 | 0 non-background FPs |
| Low-abundance co-infection & extreme-GC controls (down to 5e-5) | 20/20 | 20/20 | 0 false rejections |

All 63 benchmark tasks pass with 0 failed runs, 0 non-converged EM runs, 0 NaN/Inf values, and 0 low-ANI (< 0.90) calls. All 5 null classes pass with 0 algorithmic false calls and byte-identical shuffle, mate-swap, ONT RC, and thread invariance (178/178 pytest).

</details>

<details>
<summary>Earlier release notes (0.10.0 vs. 0.9.0)</summary>

## What's new in 0.10.0 (vs. 0.9.0)

- **Seed-free coherent paired-end outlier rejection:** Filters cross-library index-hopping via a hierarchical Student-t Bayes factor on insert-size and base-quality profiles, lifting 9-mock mean F1 from 0.8222 to 0.8562 (+3.39 pp vs. 0.9.0, +0.34 pp vs. Sylph; 3 mocks up, 6 unchanged) with 20/20 co-infection controls intact.
- **Unbridged, +-1 k-mer clamped AMR mate projection:** Clamps mate footprints to +-1 k-mer (23 bp) without bridging insert gaps, lifting real CDC/FDA Open-AMR exact F1 from 0.8487 to 0.8576 (+0.89 pp) and family F1 from 0.8842 to 0.8936 (+0.94 pp), plus simulated CAMI II long-read calls from 15 to 56.
- **AMR tradeoffs on simulated NCBI genes (10x):** Paired-end 50% internal-deletion FPs drop (97.3% to 0.7%, narrowing to 87%–91% at 66%) and 3x 13%-error long-read recall rises (60 to 186/300). Partial/truncated calls rise (60%–66%: 0%–20% to 8%–53%), SE/LR internal-deletion calls rise (60%–66%: 0.3%–27% to 24%–88%), and recall drops at 6%–8% divergence and 75 bp 1x (see `CHANGELOG.md`).
- **Clean-bin sibling occupancy & error estimation:** Requires at least 4 unmasked genome bins outside outranking siblings and keeps outranked relatives out of the microbial error pool, lifting Open-2500 to 0.6062 (+0.76 pp), Open-8500 to 0.7591 (+0.75 pp), and Open-LSO total calls from 12 to 11.
- **Outlier-filter limits & `--alpha` direction:** Anchor protection requires both >= 0.5% of all reads assigned to any species and >= 256 distinct species-unique PE fragments; species below 256 remain eligible below 1 / M share (M = called species). Lowering `--alpha` raises ln(M / alpha) and keeps more borderline species; see `METHOD.md` and `C3_CONSTANT_AUDIT.md`.

### Summary of 0.10.0 vs. 0.9.0 improvements

| Benchmark suite | 0.9.0 | 0.10.0 | Delta |
|---|---:|---:|---:|
| Real vetted Zymo/D6331 mocks (n = 9, mean F1) | 0.8222 | 0.8562 | +3.39 pp (+0.34 pp vs. Sylph) |
| Open-2500 community benchmark (n = 16, mean F1) | 0.5986 | 0.6062 | +0.76 pp (+1.05 pp vs. Sylph) |
| Open-8500 community benchmark (n = 12, mean F1) | 0.7517 | 0.7591 | +0.75 pp (+5.61 pp vs. Sylph) |
| Open-AMR CDC/FDA isolates (n = 4, exact F1) | 0.8487 | 0.8576 | +0.89 pp (within 0.38 pp of KMA) |
| Open-AMR CDC/FDA isolates (n = 4, family F1) | 0.8842 | 0.8936 | +0.94 pp (within 0.52 pp of KMA) |
| Open-LSO sister false positives (total calls) | 2/8 (12) | 2/8 (11) | -1 total call |
| Clinical pathogen spike-ins (1M & 10M host, 10 & 25 pairs) | 16/16 | 16/16 | 0 non-background FPs |
| Low-abundance co-infection & extreme-GC controls (down to 5e-5) | 20/20 | 20/20 | 0 false rejections |

All 63 benchmark tasks pass with 0 failed runs, 0 non-converged EM runs, 0 NaN/Inf values, and 0 low-ANI (< 0.90) calls. All 5 null classes pass with 0 algorithmic false calls and byte-identical shuffle, mate-swap, ONT RC, and thread invariance.


</details>

<details>
<summary>Earlier release notes (0.9.0 vs. 0.8.0)</summary>

## What's new in 0.9.0 (vs. 0.8.0)

- **Single-pass host-linked AMR attribution:** Links called AMR alleles to reference host species via flanking k-mers and PE mates using matched-population chimera background (`0/15` false links on 97:3 chimera nulls), adding 5 columns to `amr.tsv` (**101/116** [87.1%] overall, **101/111** [91.0%] non-trace >=5x, 0 wrong on 4 near-pure isolates).
- **Query-side decoy symmetry & Format-v2 dispatch:** Restores symmetric intragenomic repeat exclusion on `--query-side-decoys` indexes (**0/21** stored-decoy + **0/1** 8,522-genome `--query-side-decoys` rRNA leaks on the release binary; 2/2 mutant-kills) and adds explicit Format-v2 radix-gather specialization (C++ unit test failing on parent).
- **Exact ultra-long OOA variance (PR #20 follow-up):** Half-up `y4`, uncapped `nd`, and exact `var_bin = p*(1-p)*e2nd/(se*se)` (**159/159** pytest; `bb_eval` **0.8127** / **0.8877** in 375.0 s; CAMI II `marine_sr_s0` drops 2 FPs (224 to 222, 171 TP unchanged); 1 borderline `CSF v2` call 112 to 111/111 confirmed).
- **Promoted 0.8.0 Sealed Slot 3/8 & refreshed master plates:** Sealed 2,506 F1 rises 0.5226 to **0.5379** (+5.01 pp vs. Sylph, CI spans 0; 8,522: 0.5743 to 0.5683), open 2,506 reaches **0.5986** (level with Sylph 0.5956), and 48.8 GB slowdown vs. Sylph drops to **1.73x–2.89x** `mmap` (**1.93x–3.21x** `stream`) with 64 vendored `zng_*` symbols on bare Debian 12 slim.

</details>

## Highlights

- **Zero dataset-specific tuning:** Only I/O paths, thread count, `--index-mode`, opt-in `--query-side-decoys` (build), optional outputs, and declared statistical levels (`--alpha`, `--alpha-rank`, opt-in `--min-raw-uniformity` default 0) are exposed; unknown flags exit 2.
- **Drop-in Format v2 compatibility:** Reuses all v0.3.2 canonical `.lit` indexes (including 48.8 GB `bb_refseq_8500`) without rebuilding; 100% SHA-256 build invariance verified up to 2,506 genomes (15.01 GB Format v3).
- **Competitive clinical precision (8,821 genomes, `AS1 - AS2 >= 10`, `blen >= 40`):** CSF v1 holds 82/95 (86.3%, 13 other-wins), CSF v3 holds 41/47 (87.2%, 6 other-wins), and `patmg` holds 10/14 (100% identical to 0.8.0 across CSF v1, CSF v3, and patmg).
- **Mock accuracy and abundance:** ATCC MSA-1003 is 0.905 (19/3/1); Zymo D6310 Illumina L1 is 0.037 (Sylph: 0.044); ATCC MSA-1002 even is 0.974 (19/0/1, 0 FPs); Zymo D6300 1,005-gen is 1.000 (10/0/0, L1 0.105).
- **Adversarial streaming integrity:** 156/156 Format v3 header/padding + 232/232 Format v2 static bit-flips refused, 5/5 column-boundary `shim.c` probes verified read-once, `prefix[2^b] == n_keys` enforced on open in `mmap` and at end of directory pass in `stream`, forced-spill `EFBIG` harness exits 2 with 0 leftover files, and `mmap == stream` is byte-identical across all tested runs.
- **Strict determinism:** Zero RNG. All four TSVs are byte-identical across threads (1, 4, 16), GCC and Clang (0 FMA via `-ffp-contract=off`), `mmap` and `stream`, 10 read shuffles, full 8.79M-pair mate swaps, and SE reverse complements.
- **Optional novel-virus rescue:** Hands unclassified reads to PARALLAX (`littoral rescue`), recovering 6,633/9,914 reads across 5 held-out viruses (100% family purity; recorded in 0.2.0).

![Accuracy, retired-blind validation, and calibration](figures/fig1_accuracy_and_calibration.png)

*Figure 1: LITTORAL v0.9.0 master plate — open benchmarks (Kraken2 at confidence 0.1), promoted 0.8.0 Sealed Slot 3/8 accuracy & AMR exact-allele resolution, single-pass host-linked AMR attribution (101/111 non-trace >=5x, 0 wrong on pure isolates), and 5-class null calibration — rendered directly from `benchmarks/numbers.json`.*

## Installation

Requires Python 3.10+ and a C++20 compiler (GCC 10+ or Clang 12+). Ships minimal vendored `zlib-ng 2.3.3` built automatically with zero CMake or system `libz-ng-dev` needed (prefers system `libz-ng` if installed; set `LITTORAL_NO_ZLIB_NG=1` for system `-lz`). Zero third-party Python runtime dependencies are required.

```bash
pip install littoral
```

For optional translated novel-virus rescue via PARALLAX:

```bash
pip install "littoral[rescue]"
```

Linux builds pass `-fPIE -pie` (`ET_DYN`) and `-ffp-contract=off` (zero FMA). Every OpenMP directive is guarded with `#ifdef _OPENMP` for Apple Clang on macOS. Rebuild pre-0.3.2 `.lit` indexes with `littoral build` to materialize canonical contig ordering (pre-0.3.2 indexes remain readable with a warning).

## Quick Start

```bash
# Build a compact canonical index with human host depletion and AMR genes
littoral build \
  --manifest genomes.tsv \
  --taxonomy taxonomy.tsv \
  --host GRCh38.fa.gz,chm13v2.0.fa.gz \
  --amr AMR_CDS.fa \
  --out clinical.lit \
  --threads 16

# Profile paired-end reads (use --r1 only for SE, HiFi, or ONT)
littoral profile \
  --index clinical.lit \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --out-dir results/ \
  --index-mode auto \
  --emit-unclassified \
  --threads 16
# Optional flags: --index-mode auto|mmap|stream, --alpha 0.01, --alpha-rank 0.05
```

Each run writes `species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`, and the output summary JSON atomically (`species.tsv` columns 0–15 are pinned by contract). Output paths refuse symlinks (exit 3); corrupt indexes, duplicate genome IDs, or format overflows exit 2.

```python
import littoral

summary = littoral.profile(
    index="clinical.lit",
    r1="sample_R1.fastq.gz",
    r2="sample_R2.fastq.gz",
    out_dir="results/",
    threads=16,
)
print(summary["n_called_species"], summary["estimated_error_rate"], summary["error_rate_source"])
```

## Method Overview

1. **Canonical indexing and open syncmers:** Target and AMR contigs are normalized to A/C/G/T/N, oriented to `min(seq, revcomp(seq))`, and sorted before extracting canonical open syncmers (k = 23, s = 15, t = 4, w = 9). Host FASTAs stream into the canonical Bloom filter (RC/order invariant).
2. **Host masking and 1:1 decoys:** A cache-line-blocked host Bloom filter (up to 512 MiB) masks host syncmers using 4 MiB overlapping chunks. Every target contig emits a GC-matched reversed decoy.
3. **Collinear chaining and exact EM:** Bounded-bandwidth integer DP chains anchors with `ref_start`/`ref_end` dedup and 1-seed inline OOA traceback (`sketch_pool` keeps `>= 2`-seed chains). Union-Find active-set Cholesky SQP + flop-cost matrix-free PCG targets KKT gap 1e-8 and `N * log1p(gap) < 1e-3` nats (0/19 open eval non-converged).
4. **Unified quality-free error rate:** Fast-path host OOA survival (`O(1/N)` sandwich variance) and microbial containment-vs-OOA gaps combine in log-survival space (Bonferroni `inv_norm_sf` host-vs-`theta_ub`, Cochran–Birge SE). Jensen-corrected Phred survival runs only when neither is identifiable (`quality_unverified`).
5. **Dual ANI and supported-rank calling:** Combines exact 50/50 Strong–Markov OOA survival (projected onto `[ani_jack_lo, ani_jack_hi]` when jackknife disagrees) with fixed 4,096-hash 16-block DTP jackknife containment. A rank (0.95 species, 0.86 genus, 0.78 family) is called only when lower bound, point estimate, and upper bound all clear its cutoff, plus the DTP occupancy GLRT at species rank.

See `METHOD.md` for equations, `CLAIM.md` for contracts and edge regimes, and `C3_CONSTANT_AUDIT.md` for the full 83-constant C3 perturbation audit and 0.5x/2x sweep.

## Benchmarks

### v0.10.0 vs. v0.9.0 Open Benchmarks & Multi-Platform Real Mocks

Evaluated on identical unmodified `.lit` indexes (`bb_clinical_2500` 2,506 genomes, `bb_refseq_8500` 8,522 genomes, and `bb_clinical_lso` 2,498 genomes) with 0 failed runs, 0 non-converged EM runs, 0 NaN/Inf values, and 0 low-ANI (< 0.90) calls.

| Benchmark Suite | v0.10.0 | v0.9.0 | Best Incumbent | Notes |
|---|---:|---:|---:|---|
| Real multi-platform mocks (9 Zymo / D6331) | **0.8562** | 0.8222 | 0.8528 (Sylph) | +3.39 pp vs. 0.9.0; +0.34 pp vs. Sylph (MiSeq +18.46 pp, HiSeq +8.28 pp) |
| Open 2,506-genome suite (n = 16) | **0.6062** | 0.5986 | 0.5957 (Sylph) | +0.76 pp vs. 0.9.0; +1.05 pp vs. Sylph; +26.80 pp vs. Kraken2 |
| Open 8,522-genome suite (n = 12) | **0.7591** | 0.7517 | 0.7030 (Sylph) | +0.75 pp vs. 0.9.0; +5.61 pp vs. Sylph |
| Open AMR exact-allele F1 (4 CDC/FDA) | **0.8576** | 0.8487 | 0.8614 (KMA) | +0.89 pp vs. 0.9.0; *S. aureus* 0.9091 vs. KMA 0.8889 |
| Open AMR family F1 (4 CDC/FDA) | **0.8936** | 0.8842 | 0.8989 (KMA) | +0.94 pp vs. 0.9.0 |
| Open LSO sister calls (8 isolates) | **2/8 (11)** | 2/8 (12) | — | -1 total call; 0 low-ANI (< 0.90) calls |
| Clinical spike-in recall (1M–10M, 10–25 pairs) | **16/16 (0 FP)** | 16/16 (0 FP) | — | 4/4 at every depth |
| Same-library co-infection down to 5e-5 | **20/20** | 20/20 | — | 12/12 standard + 8/8 extreme GC (67% vs. 33% GC) |
| 5-class null & invariance suite | **0 FP / exact** | 0 FP / exact | — | Byte-exact shuffle, mate-swap, ONT RC, thread count, `mmap == stream` |

Paired 5-repeat alternating runtime and peak RSS (1 warm-up dropped, `VmHWM`, 8 threads, shipped builds): on 48.8 GB `bb_refseq_8500` `stream`, `cami2_strain_lr_s0` runs in **31.4 s / 1,235 MB** (1.01x vs. v0.9.0 31.2 s / 1,236 MB) and MiSeq mock `ERR11422908` runs in **129.6 s / 1,237 MB** (1.16x vs. v0.9.0 112.0 s / 1,222 MB; F1 0.6154 to 0.8000).

On 15.3 GB `bb_clinical_2500` `mmap`, `cami2_strain_sr_s0` runs in **32.9 s / 15,304 MB** (1.16x vs. v0.9.0 28.2 s / 15,255 MB; F1 0.4375 to 0.4667).


### 8,522-Genome Streaming & Convergence (`bb_refseq_8500`, 48.8 GB, 16 threads)

Same-container paired x86_64 runs on unmodified `bb_refseq_8500/littoral.lit` (48.8 GB, 16-core 128 GiB, matched `st_dev`; both v0.8.0 and v0.9.0 use vendored `zlib-ng`). Every `v0.9.0 stream` run is 100% byte-identical (`cmp -s`, all 4 TSVs) to `v0.9.0 mmap` with `em_converged = True` (0/7 in 0.3.2).

| Dataset (48.8 GB index, 16t) | v0.8.0 stream (RSS / spill / wall) | v0.9.0 stream (RSS / spill / wall) | Spill cut |
|---|---|---|---:|
| Zymo D6300 (8.79M PE) | 1.36 GiB / 0.532 GB / 83.6 s | 1.35 GiB / 0.532 GB / 80.2 s | 1.0x |
| CAMI II marine SR s0 | 1.53 GiB / 2.250 GB / 86.0 s | 1.51 GiB / 2.250 GB / 89.7 s | 1.0x |
| CAMI II marine SR s1 | 1.70 GiB / 2.343 GB / 91.8 s | 1.72 GiB / 2.343 GB / 91.3 s | 1.0x |
| CAMI II marine LR s0 | 1.28 GiB / 2.552 GB / 73.1 s | 1.29 GiB / 2.552 GB / 65.4 s | 1.0x |
| CAMI II strain SR s0 | 1.38 GiB / 1.378 GB / 74.0 s | 1.49 GiB / 1.378 GB / 68.2 s | 1.0x |
| CAMI II strain SR s1 | 1.27 GiB / 1.298 GB / 82.3 s | 1.32 GiB / 1.298 GB / 86.3 s | 1.0x |
| CAMI II strain LR s0 | 1.26 GiB / 1.056 GB / 28.0 s | 1.26 GiB / 1.056 GB / 30.9 s | 1.0x |

### Independent Open Eval Pack (v0.9.0 vs. v0.8.0, 16 CPU threads)

Single-run 16-thread evaluations on `bb_clinical_2500` (2,506 genomes, 15.3 GB) and `bb_clinical_lso` (2,498 genomes, 15.2 GB) using `run_eval.py --mode full` (19 datasets + nulls; both v0.8.0 and v0.9.0 use vendored `zlib-ng` on identical canonical v0.3.2 `.lit` indexes).

| Open Eval Dataset (16 threads) | v0.9.0 Metric | v0.8.0 Metric | v0.9.0 Wall (s) | v0.9.0 RSS (MB) | Notes |
|---|---|---|---|---|---|
| Mean mock F1 (7 mocks) | 0.8127 | 0.8127 | 375.0 | 15491.0 | v0.8.0 wall 493.1 s |
| Mean AMR+ family F1 (4 CDC/FDA) | 0.8877 | 0.8877 | — | — | Exact: 0.765–0.938 (KMA 0.899 fam / 0.861 exact) |
| ATCC MSA-1003 HiFi (bb2500) | 0.8000 | 0.8000 | 101.7 | 15491.0 | 14/1/6 |
| Zymo D6331 Illumina (bb2500) | 0.8000 | 0.8000 | 29.6 | 15287.7 | 12/1/5 |
| Zymo D6331 HiFi (bb2500) | 0.8387 | 0.8387 | 123.5 | 15411.6 | 13/1/4 (+prophage 2844222) |
| Zymo D6300 ONT (bb2500) | 1.0000 | 1.0000 | 4.3 | 14920.4 | 11/0/0 (L1 0.315) |
| Zymo D6310 PacBio (bb2500) | 0.7500 | 0.7500 | 3.2 | 14943.2 | 6/0/4 (L1 0.712; beats Sourmash 0.706) |
| LSO same-genus sister FPs (8) | 2 | 2 | — | — | *K. var.* -> 573; *S. mitis* -> 2993430 |
| LSO low-ANI (< 0.90) calls (8) | 0 | 0 | — | — | Zero across all runs |
| `titrate_10m_100p` (of 4) | 4 | 4 | — | — | *K. pn.* ANI 0.988 |
| `hop_0p01pct` (100p bleed, of 3) | 3 | 3 | — | — | *K. pn.* ANI 0.988 |
| `hop_0p05pct` (500p bleed, of 3) | 3 | 3 | — | — | *K. pn.* ANI 0.990 |
| `cami2_patmg_clinical` called | 14 | 14 | — | — | 10/14 confirmed as that species |

- **Nulls in open eval:** Random 100k PE is 0/1, ITS2 amplicon is 0/1, mate-swap is byte-identical. Random PE150 on `core305` gives 0 species, 0 genera, 0 families, and 0 AMR at 1k–250k pairs.
- **Chimeric 30-bp null (`core305`, 10k/100k/1M pairs):** Q40 first-40: 0/0/0 sp., 0/3/10 gen., 2/17/22 fam.; all-305: 0/0/0 sp., 0/0/5 gen., 0/0/33 fam. Q8 first-40: 0/0/0 sp., 0/10/21 gen., 2/19/22 fam.; all-305: 0/0/0 sp., 0/1/5 gen., 0/1/33 fam. (`all305` 1M reads 426,999 to 814).

### Reads Needed for a Species Call (v0.9.0 Supported-Rank Rule)

Minimum reads or pairs needed for a species call in at least 9 of 12 runs (75%; 6 seeds x 2 genomes: *E. coli* and 18.9 Mb *C. neoformans*, uniform divergence, 0 host reads, true qualities; PE150/SE75 at 0.5% error, ONT 2 kb at 10% error). Overall uniform size at true identity 0.94 or below: 1/1,512 (2/252 at exact 0.95).

| True Identity | PE150 (pairs) | SE75 (reads) | ONT 2 kb (10% err, 0 host) |
|---|---|---|---|
| 0.94 (null) | 0/84 | 1/84 | 0/84 |
| 0.96 | 100 (12/12) | 3,000 (11/12) | >10,000 (0/12) |
| 0.97 | 10 (9/12) | 1,000 (12/12) | >10,000 (0/12) |
| 0.98 | 10 (12/12) | 100 (9/12) | >10,000 (7/12) |
| 0.99 | 10 (12/12) | 30 (11/12) | 10,000 (11/12) |
| 1.00 | 10 (12/12) | 30 (12/12) | 10,000 (12/12) |

Without host reads or genome-level depth (`>= 3,000` reads), 10% unverified ONT error cannot be separated from a 90%-ANI relative, so `quality_unverified` widens the lower bound honestly and keeps real-ONT mutated-reference false calls at 0/30.

### Independent Sealed Evaluation (0.8.0 Baseline, Slot 3/8, Aggregate-Only)

Measured on published `littoral==0.8.0` (slot 3/8, `PASS_NO_STRIKE`, bare Debian 12 slim with 64 statically linked vendored `zng_*` symbols; 0.9.0 sealed evaluation deferred — saving all 6 fresh gen_2 slots for 0.10.0/1.0.0; zero dataset identifiers; `tie_tol = 0.01`):

- **Matched-DB taxonomy:** 2,506-gen DB (n = 10): **0.5379** (+0.0153 vs. 0.6.0) vs. Sylph 0.4878 (**4W/5T/1L**, +0.0501) and Kraken2 c = 0.1 0.3657 (**7W/1T/2L**, +0.1722). Open 2,506 (n = 16): **0.5986** (above Sylph 0.5956). 8,522-gen DB (n = 7): **0.5683** vs. Sylph 0.5025 (**4W/1T/2L**, +0.0658). Cross-DB (n = 5): 0.5794 vs. MetaPhlAn4 0.7338 and mOTUs3 0.6681.
- **Large-DB speed & `KeySpool` `stream` (48.8 GB, n = 10):** **10/10** byte-identical to `mmap`; `stream` peak RSS **1.20–2.11 GiB** (vs. 45.74–48.99 GiB `mmap`). Cross-host slowdown vs. Sylph dropped from 2.39x–8.03x (`mmap`) / 3.10x–8.65x (`stream`) in 0.6.0 to **1.73x–2.89x** (`mmap`) / **1.93x–3.21x** (`stream`); open AB/BA runs **1.06x–1.44x** of Sylph `mmap`.
- **Sealed AMR & strain mixture:** Exact-allele F1 (n = 4) **0.7324 vs. KMA 0.6705** (**4W/0T/0L**, +0.0619, 95% CI excludes 0); family F1 **0.7894** vs. KMA 0.7973 (0W/3T/1L, CI spans 0). Imbalanced 2-strain mixture (n = 1): within-species F1 **1.0000** and L1 **0.1131** (3.5x lower than Sylph 0.4000).
- **Controls & convergence:** **36/36** primary + **10/10** `stream` converged (0 cap hits, 0 NaN/Inf, **0** low-ANI <0.90), 5/5 nulls PASS (0/7 Class 5 on 48.8 GB), 99.9% spike **2/2 hits / 0 non-bg FP** (8.42 s vs. 12.40 s in 0.6.0), and targeted-gene rejection **2/3** on 2,506 & **2/3** on 8,522.
---

Paired warm-cache 16-thread Linux runs (vendored `zlib-ng` `143ab22724db2c12...`; `-lz` `a16643c3a521e7cc...`; local system `libz-ng` `487b5a6837d587ef...`; `st_dev = 19`, mmap probe 2.0 MB). LITTORAL includes GRCh38 + T2T-CHM13v2.0 (6.22 Gb); Sylph is microbe-only. Every value comes from `benchmarks/numbers.json`.

### Retired v0.3.0 Blind Cohort (Re-Evaluated in v0.9.0)

These 18 ENA WGS runs were evaluated once as a single-shot blind cohort in v0.3.0; v0.9.0 re-evaluates the now-retired cohort on canonical `.lit` indexes (not a fresh blind draw).

| Retired Cohort (305-gen DB, 16t) | v0.9.0 F1 / Confirmed | v0.9.0 Total / Calls | v0.9.0 L1 | v0.8.0 | v0.2.0 | Sylph (no host) |
|---|---|---|---|---|---|---|
| Miller 2019 CSF v3 (8 runs) | 41 | 47 | — | 41/47 | 53/53† | 21 |
| Langelier 2018 resp. TA.311 (1 run) | — | 4 | — | 4 | 5/5† | 2 |
| Gu 2021 Illumina body fluid (5 runs) | — | 3 | — | 3 | 7/9† | 0 |
| ATCC MSA-1003 HiFi (SRR9202034, 30k)*‡ | 0.947 | 18/0/2 | 0.102 | 0.947 (0.102) | 0.900 (0.101) | 0.824 |
| ATCC MSA-1002 rep 5 (`SRR11487905`, PE)‡ | 0.927 | 19/2/1 | 0.204 | 0.927 (0.204) | 0.905 (0.211) | 0.974 |
| Zymo rep 3 (`SRR11487944`, PE) | 0.857 | 9/2/1 | 0.291 | 0.857 (0.291) | 0.857 (0.289) | 0.947 |
| Zymo HMW R10.4 (`ERR7287988`, 50k)* | 0.857 | 6/0/2 | 0.706 | 0.857 (0.706) | 0.800 (0.702) | 0.933 |

- **Competitive clinical confirmation (CSF v3):** Against 8,821 genomes (`AS1 - AS2 >= 10`, `blen >= 40`, `>= 3` decisive reads), 41/47 CSF v3 calls are confirmed (median identity >= 0.95; 6 other species wins, 0 diverged < 0.95, 0 undetermined). `†`Earlier non-competitive >= 3 aligned reads counted relatives as confirmed.
- **Retired mocks (vs. 0.8.0):** ATCC MSA-1003 HiFi 30k holds 0.947 (0.3.1: 0.900); rep 5 holds **0.927** (19/2/1, identical to 0.8.0); Zymo rep 3 holds 0.857; Zymo HMW R10.4 holds 0.857 (6/0/2, 0 FPs). `*`Prefix slices; `‡`copy-weighted taxonomic L1.

### Core and Prior Held-Out Mock Benchmarks

Interleaved 3-repeat paired warm-cache medians at 16 threads (matched `st_dev = 19`; Sylph column retained from prior 32-core host as reference `*`).

| Mock Benchmark (16 CPU threads) | v0.9.0 F1 | v0.9.0 L1 | v0.9.0 RSS (MB) | v0.9.0 Wall (s) | v0.8.0 Wall (s) | Sylph Wall (s)* |
|---|---|---|---|---|---|---|
| Zymo D6300 305-gen (8.79M PE, 9/0/1) | 0.947 | 0.273 | 1895.8 | 8.51 | 8.48 | 10.52 |
| Zymo D6300 1,005-gen (+*B. spiz.*, 10/0/0) | 1.000 | 0.105 | 5620.0 | 12.28 | 12.15 | — |
| Zymo D6310 staggered (47.8M PE, 7/0/3) | 0.824 | 0.037 | 1889.0 | 25.07 | 25.66 | 33.50 |
| ATCC MSA-1003 (5.0M PE, 19/3/1)† | 0.905 | 0.404 | 1833.1 | 4.13 | 4.01 | 6.31 |
| ATCC MSA-1002 even (20 sp., 19/0/1) | 0.974 | — | 1757.2 | 2.31 | 2.33 | 2.06 |
| Zymo alt MiSeq 305-gen (10 sp., 9/1/1) | 0.900 | 0.287 | 1749.2 | 1.63 | 1.59 | 1.43 |
| Zymo alt MiSeq 1,005-gen (10/1/0) | 0.952 | 0.181 | 5417.3 | 2.24 | 2.3 | — |
| HMP Mock B even SE (20 bact., 19/4/1) | 0.884 | — | 1737.5 | 3.76 | 3.69 | 4.79 |
| ONT mock metagenome (5/2/0) | 0.833 | 0.054 | 2055.4 | 4.38 | 4.39 | 3.58 |
| PacBio HiFi mock metagenome (2/0/0) | 1.000 | 0.040 | 1915.1 | 2.28 | 2.3 | 1.37 |

- **Zymo D6300 and D6310:** D6300 hits 10/0/0 on 1,005 genomes (L1 0.105 vs. 0.3.1 0.110). D6310 hits 7/0/3 with L1 0.037 (down from 0.3.1 0.044; Sylph 0.044). Zymo alt 1,005-gen rises from 0.870 to 0.952 (10/1/0, only PhiX extra).
- **ATCC MSA-1003 (`†`copy-number truth):** Copy-weighted taxonomic L1 is 0.0524 (vs. 0.3.1 0.0527); since v0.8.0 Gamma-digamma debiasing drops *S. odontolytica* (1660) on `core305` (19/3/1, F1 0.905 vs. 0.7.0 0.930; `bb2500` `atcc_msa1003_hifi` 0.778 to **0.800** [14/1/6], unchanged in 0.9.0).
- **Long-read mocks:** ONT L1 is 0.054 (0/5 FN; Sylph 0.400). HiFi L1 is 0.040 (2/0/0; Sylph 0.002).

### Ultra-Low-Abundance Clinical Spike-In Ladder (1M HG002 Pairs)

Equal pairs of real *S. pneumoniae*, *N. meningitidis*, and HSV-1 spiked into 1M real HG002 human pairs (16 CPU threads, warm cache, 3-repeat medians).

| Spike Level (pairs / pathogen) | v0.9.0 TP | v0.9.0 FP | v0.9.0 RSS (MB) | v0.9.0 Wall (s) | Sylph TP/FP | Kraken2 c=0.1 TP/FP |
|---|---|---|---|---|---|---|
| Spike 10 pairs (0.001%) | 3 | 0 | 1427.4 | 1.59 | 0/0 | 3/0 |
| Spike 25 pairs (0.0025%) | 3 | 0 | 1621.3 | 1.58 | 0/0 | 3/1 |
| Spike 100 pairs (0.01%) | 3 | 0 | 1698.9 | 1.58 | 1/0 | 3/2 |
| Spike 1000 pairs (0.1%) | 3 | 0 | 1704.0 | 1.57 | 3/0 | 3/5 |

On the 1,005-genome index, the 25-pair spike runs in 1.64 s warm cache (0.8.0 median 1.62 s) and 3473.4 MB RSS (3/3 TP, 0 FP).

### Null Controls, Depth Ladders, Prior Clinical Sets, Strains, and AMR

- **Host and adversarial nulls:** 0 algorithmic false species on all 9 controls (HG002 ILMN 99.995%, HiFi 100.0%, ONT 94.3%; HG008 96.5% with 1 confirmed *C. acnes*; random 50k; 10 kb island; ILMN/ONT 16S; 5 novel viruses).
- **Amplicon and rising-depth nulls:** Zymo ONT 16S (`SRR8029984`) gives 0 calls in 1.99 s. The 8-point rising-depth null (HG002 1k–500k, random DNA 1k–250k) gives 0 false species, 0 false genera, and 0 false AMR.
- **Sample-composition and PCR-dup host null:** Disjoint *K. pneumoniae* + *P. aeruginosa* 5k-pair union yields exact set equality (0 added, 0 lost); 100k Q40 noise pairs and 500k HG001 pairs leave `eps` undiluted; 10x PCR-duplicated host (500x10 vs. 5,000) shifts `eps_host` by 0.00011 (0.00148 vs. 0.00159).
- **Depth ladders (30–100k pairs, 37 runs each):** *E. coli* K-12 is 37/37. Absent *Salmonella* is 0/37 (0/22 at 1,000+); absent *L. innocua* is 2/37 (0/22 at 1,000+, 0/17 at 3,000+; unfiltered 20/37), down from 17/37 in 0.3.1.
- **Prior clinical cohorts (vs. 0.3.2 / 0.3.1):** CSF v1: 82/95 competitively confirmed (0.3.2: 79/91; 0.3.1: 96/156; non-comp. 95/95). CSF v2: 111/111 (0.3.2: 112/112; 0.3.1: 160/168). Gu ONT: 3/3 (0.3.2: 3/3; 0.3.1: 5/6).
- **AMR and PARALLAX rescue:** `SRR12707110` yields 48 AMR loci incl. *bla*KPC-3 in 1.64 s (0.8.0 median 1.61 s; KMA 52 in 5.07 s). Uniform full-file `SRR12707110` ladder (10–1,000 pairs) calls *K. pneumoniae* at 8/8 depths (ANI 0.996–0.999). PARALLAX rescue: 6,633/9,914 viral reads (0.2.0).

![Systems scaling, speedup, and ecosystem benchmarks](figures/fig2_systems_scaling_and_ecosystem.png)

*Figure 2: LITTORAL v0.9.0 run time against v0.4.0 and v0.8.0 on the 48.8 GB index, v0.8.0 run time relative to Sylph, streaming memory, reproducibility checks, and workflow — rendered directly from `benchmarks/numbers.json`.*

### Reference Build Scaling (16 CPU Threads)

Interleaved 3-repeat paired warm-cache builds on 16-core, 64 GiB RAM Linux containers comparing v0.8.0 vs. v0.9.0 (both Format v3); median shown. Incumbent rows (`*`) come from an earlier 32-core host.

| Reference Build (+GRCh38 + CHM13v2.0 = 6.22 Gb) | Build Wall (s) | Build RSS (MB) | Index (MB) |
|---|---|---|---|
| LITTORAL v0.9.0 — C. neoformans (18.9 Mb, no host) | 0.95 | 125.2 | — |
| LITTORAL v0.8.0 — *C. neoformans* (18.9 Mb, no host) | 1.00 | 122.4 | — |
| LITTORAL v0.9.0 — 30 gen. + AMR | 12.21 | 972.6 | 709.1 |
| LITTORAL v0.9.0 — 305 gen. + AMR | 26.04 | 1858.0 | 1687.2 |
| LITTORAL v0.9.0 — 1,005 gen. + AMR (9.87 Gb) | 87.42 | 1935.0 | 5506.5 |
| LITTORAL v0.8.0 — 30 gen. + AMR | 12.51 | 976.1 | 709.1 |
| LITTORAL v0.8.0 — 305 gen. + AMR | 26.42 | 1862.8 | 1687.2 |
| LITTORAL v0.8.0 — 1,005 gen. + AMR (9.87 Gb) | 90.42 | 1945.8 | 5506.5 |
| Kraken2* — 305 gen. (+host) | 1121.1 | 7353.5 | 6128.3 |
| Kraken2* — 1,005 gen. (+host) | 2029.6 | 11842.8 | 11032.9 |
| Sylph* — 1,005 gen. (no host) | 2.1 | 565.3 | 142.0 |
| Metabuli* — 305 gen. (no host) | 106.6 | 68096.9 | 4113.9 |

## Limitations

- **Zero dataset-specific tuning, not zero constants:** 25 open sensitivity targets remain across 88 audited constants (`C3_CONSTANT_AUDIT.md`, 5 open cliffs genuinely retired in 0.14.0 [`C_TILT_MULT`, `AMR_XTALK_SHARE`, `AMR_MIN_COV_FRAC`, `AMR_MIN_ANI`, and the `+-1 K_MER` AMR projection clamp] plus 7 flat legacy AMR constants, with 4 open constants in `resist.hpp` tracked openly alongside `CHAIN_MAX_GAP`, `C14_HOST_FAST_LOGP`, `LOF_LOO_MIN_LBF`, `TARGET_CAP`, `TAU2_0`, `RENEWAL_THIN_FACTOR`, and `HOST_GUARD_MARGIN`).
- **Minority short-fragment outlier filtering:** Continuous anchor weighting evaluates all minority species (< 50% assigned reads and < 50% anchor weight) smoothly. Genuine minority species with 20%–30% shorter fragments than dominant anchors (e.g. degraded DNA or cell-free plasma) can be filtered and are always logged in `summary.json` (`lof_filtered_taxids`).
- **Microbial cross-talk floor (5e-6 * N_mol):** Counts distinct coarse-binned (species, 8 bp start, 16 bp span) signatures, so single-species floors level off (~8 pairs at 200k, ~14 at 1M, ~20 at 4M, ~25 at 10M PE; 50 foreign pairs in 10M still called; 3 reads at N_mol = 40 clinical spikes).
- **Format v3 & per-genome build RAM:** `FORMAT_VERSION = 3` uses a 64-bit adaptive prefix directory (up to 16.78M genomes, 47-bit overflow, 32-bit read `pos`; v2 indexes remain readable). `build` holds one genome's contigs in RAM at a time to canonicalize and sort (18.9 Mb genome: 122.4 to 125.2 MB).
- **Mosaic / conserved-block relatives:** A genome sharing 31% of bins at 0.95 local identity (true containment ~0.903) can pass independent breadth and local identity gates at low-to-moderate depth because expected breadth scales by 0.95^23 = 0.307, until depth enables `ani_jack` rejection.
- **Unverified quality at low depth:** Without host reads or sufficient depth (`>= 1` jackknife genome), error rate falls back to `quality_unverified` and widens the lower bound back to zero error (limiting low-depth ONT sensitivity; see reads-needed table above).
- **Pre-0.3.2 indexes:** Indexes built before 0.3.2 remain readable (emitting a stderr warning and `index_canonical_contigs: false`) but stay contig-order and strand dependent until rebuilt.
- **Streaming spill & downstream heap:** `stream` mode uses 0.532–2.552 GB unlinked temp spill on 48.8 GB indexes and 1.25–1.58 GiB peak RSS (1.57 GiB paired / 1.58 GiB under a hard 2.0 GiB cgroup cap on 8,522-genome marine short reads); Format v3 `stream` supports full 32-bit read positions (past 16.77 Mb) (see Known issues).
- **Cross-species collapse and saturation:** Keys shared by >512 postings collapse to one representative per species. `unique_reads` saturates near 786,432 fragments per genome. Reverse-decoy q-values are not real-world FDRs. No MAG binning.

<details>
<summary>Fixed calling thresholds and internal edge-case behaviors</summary>

- **Species / strain presence floors:** `MIN_LOG10_BF = 3.0`, `MIN_UNIQUE_READS = 3`, `MIN_OBS_BINS = 3` (and `>= 3` non-repeat bins), `MIN_UNIFORMITY_UNIQ = 0.40`, `MIN_UNIFORMITY_BEST = 0.25`, `PE_MAX_INSERT = 2500`, `LCA_GENUS_MAJORITY = 0.75`.
- **Index sampling & posting caps:** Dense sampling (`FRAC_DENSE = 1.0`) for genomes `< 500 kb` (`SMALL_GENOME_BP = 500000`) vs. `FRAC_BASE = 0.5` otherwise; `MAX_OCC_PER_GENOME = 8`, `MAX_TOTAL_POSTINGS = 512`, `MAX_SPECIES_PER_KEY = 256`.
- **Read pre-filters & host depletion:** Low-complexity filter drops reads with length `< 16`, `< 50%` valid bases, `< 10` trimers, single-base fraction `> 0.85`, or Simpson index `> 0.14`; host Bloom filter (up to 512 MiB) uses fast-path exact stopping-time OOA (`host_gate_m`) plus host LLR / binomial fallback gates.
- **AMR consensus readout (`resist.hpp`):** Open-syncmer tiling (`K = 15`, `S = 11`, `WIN = 256`), `+1 / -4` alignment (`MISMATCH = 5`, `MIN_SCORE = 32`), Gumbel per-base significance (`ALPHA = 0.05`), continuous terminal truncation weighting (`own >= missing + proven_absent_tail`), and frame-0 protein translation using NCBI AMRFinderPlus `2024-07-22.1` per-family identity cutoffs (`DEFAULT_MIN_IDENT = 0.90` fallback).
- **Internal bounds & fallbacks:** Uncollapsed called species fall back to calling `best_g` if no strain clears BH-FDR; OOA trials cap at 4,096 per fragment; unverified-quality error defaults to 0.5% when neither host nor jackknife error is identifiable.

</details>

## License

Apache-2.0. See `LICENSE` and `CITATION.cff`. Bundles a minimal subset of `zlib-ng 2.3.3` (zlib License) and a compressed binary reference table derived from the NCBI Reference Gene Catalog / AMRFinderPlus database `2024-07-22.1` (U.S. Government Work, Public Domain under 17 U.S.C. § 105).
