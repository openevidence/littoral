# LITTORAL

**Zero-tuning clinical metagenomics profiler with single-file Format v4 landmark indexing, 340 MB (0.33 GiB) streaming, pathogen detection, strain deconvolution, consensus AMR profiling, and PBX v1 ingestion.**

LITTORAL profiles paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads in one unified C++20/Python core. It combines canonical open-syncmer 53-bp landmarks, built-in human host depletion, statistical presence and spatial uniformity testing, within-locus biallelic multi-strain deconvolution with self-stopping SQUAREM EM, and consensus-first nucleotide/protein AMR profiling.

## What's new in 1.1.0 (vs. 1.0.1)

- **Lossless Format v4 streaming engine (`2.11x` faster & `7.04x` less RAM than Sylph warm-cached; `346.7 MB` under a hard `1.00 GiB` cgroup):** Adds two-alphabet parallel DEFLATE with cooperative `InputTeam`, half-resident host Bloom with exact `CountCertificate`, 64-genome banded `WindowLog` + `ReductionTile`, paged external `IntegerPages` for `--emit-reads`, and runtime-dispatched AVX-512/BMI2 open-syncmer scanning — 100% backward-compatible with existing `.lit` indexes, with exact 4-TSV `mmap == stream` byte-parity on Spot and 6-file `mmap == stream` SHA-256 parity verified across `g++`/`clang++` and `1t`/`4t`. On `8,522` genomes + `CHM13` (`16.65M` marine pairs, `4.99 Gbp`, matched 16-vCPU warm-cached ABBA): **`9.21 s` mmap (`2.11x` faster than Sylph `19.45 s`)** and **`9.58 s` stream @ `340.1 MB` (`2.03x` faster & `7.04x` less RAM than Sylph `2,395.1 MB`, and `1.70x` faster than `1.0.1` warm-cached `15.71 s`)**; reading cold from a 128 GB balanced disk is I/O-bound at `52.8 s` vs. `52.9 s` (`1.00x`, Sylph not timed cold). Under a hard **`1.00 GiB`** container cap (where page-cache eviction slows reads to `91.1 s`), streaming completes cleanly with `0` OOMs at `346.7 MB` process RSS (`auto == stream = True`); and 6-file `--emit-reads --emit-unclassified` RAM drops **`22.01x`** (`7,743.1 MB -> 351.8 MB`, `305.6 s -> 237.1 s`).
- **First-principles statistical calibration (`6 -> 1` open sensitivity constants) & long-read accuracy record:** Adds stick-length long-read spatial renewal (`zymo_d6310_pacbio` F1 **`0.7500 -> 0.8235`**, L1 **`0.4934 -> 0.4595`**; **new all-time `Open-2500` record F1 `0.6467`**, `+0.46 pp` vs. `1.0.1` & `+0.16 pp` vs. `1.0.0`, L1 `0.7324`), copy-first clade representative selection, and retires 5 of the 6 remaining open constants (`MISMATCH -> MIS_PEN/SUB_STEP/W_SYNC`, `MIN_SCORE ->` partition-invariant Karlin-Altschul extreme-value threshold with monotone 2-stage pre-filter & bounded sparse histogram, `DEFAULT_MIN_IDENT ->` Jukes-Cantor 61-codon `species_codon_aa_identity()`, and `MIN_LOG10_BF` + `MIN_UNIQUE_READS ->` Przyborowski-Wilenski Two-Poisson FWER + normalized `O(1)`-RAM `H1`/`H2` AMR host linkage with off-host rejection for asymmetric shared plasmids; **PacBio CLR long-read AMR `115 -> 116`**, `Open-AMR 0.9874` [`+12.60 / +8.85 pp` ahead of KMA], same-library co-infection `11/12`, reduced-depth absent-species titration `0/14`, `Open-LSO 0/8` sister [`7` total], clinical spikes `16/16`, `0/16` taxonomic & `0/8` AMR nulls). Only **`1`** open sensitivity constant remains (`RHO_XTALK = 5e-6`, tracked honestly in `C3_CONSTANT_AUDIT.md`).
- **Zero-dependency PBX v1 (`.pbx`) ingestion (`littoral.load_pbx`, `diversity`, `compare`):** Ingests local and HTTP(S) Range `.pbx` abundance matrices alongside `species.tsv` in Python and CLI (`littoral diversity` / `littoral compare`) with zero new mandatory dependencies (`pyproject.toml` `dependencies = []`), adhering to the PBX v1 reader contract (strips all 7 held-back legacy blocks and `rheon` metadata, strict `uint32`/`int32` OOB & HTTP EOF `PbxError` guards, fractional EM & `NaN` preservation, name-based feature alignment, `cell_mask` support; `119/119` pytest on GCC & Clang, `54/54` ASan+UBSan+LSan).

### Summary of 1.1.0 vs. 1.0.1 improvements

| Benchmark / Systems Metric | 1.0.1 | **1.1.0** | Delta |
|---|---:|---:|---:|
| 8,522-genome marine SR warm-cached wall time (16t, mmap / stream) | 15.02 s / 15.72 s | **9.21 s / 9.58 s** | **-38.7% / -39.0%** (`2.11x` / `2.03x` faster than Sylph `19.45 s`; cold disk `52.9 s -> 52.8 s`) |
| 8,522-genome marine SR stream RSS (vs. Sylph `2,395 MB`) | 1,033.0 MB | **340.1 MB** | **`3.04x`↓** (`7.04x` less RAM than Sylph) |
| Hard container cap (`1.00 GiB` / `2.00 GiB` cgroup RSS) | — / 1,036.5 MB | **346.7 MB / 348.7 MB** | Runs under **`1.00 GiB`** cap (`91.1 s`, `0` OOMs, `auto == stream`) |
| 6-file `--emit-reads --emit-unclassified` RSS (`16.65M` pairs) | 7,743.1 MB | **351.8 MB** | **`22.01x`↓ RAM** & **`68.6 s` faster** (`305.6 s -> 237.1 s`) |
| Open-2500 community benchmark (`n = 16`, mean F1 / L1) | 0.6421 / 0.7345 | **0.6467 / 0.7324** | **`+0.46 pp`** (**new record**; `zymo_d6310_pacbio 0.750 -> 0.824`, L1 `0.493 -> 0.460`) |
| Open-8500 (`n = 12`) & 9 Vetted Mocks mean F1 | 0.7724 / 0.9131 | **0.7724 / 0.9131** | Exact parity (`Open-8500` L1 `0.6629`, co-infection `11/12`) |
| CAMI II PacBio CLR long-read AMR (`unique genes`) | 115 | **116** | **`+1`** gene under derived Karlin-Altschul |
| Open-AMR CDC/FDA isolates (`n = 4`, exact / family F1) | 0.9914 / 0.9914 | **0.9874 / 0.9874** | `-0.40 pp` (`mecR1` on `SRR6985724`; `+12.60 / +8.85 pp` vs. KMA) |
| Audited open sensitivity constants (`C3_CONSTANT_AUDIT.md`) | 6 | **1** | **`-5` retired (`-83.3%`; `-95.8%` vs. `0.14.1`)** |

## What's new in 1.0.1 (vs. 1.0.0)

- **Per-species active-donor cross-talk ceiling & clinical small-panel recall:** Caps species interference at the minimum of observed wing disagreement and the per-species active-donor per-landmark cross-talk rate (`RHO_XTALK * sum_{s != sp} m_eff_s / max(n_j, n_s)`, where `rate_xtalk` itself is invariant to both absent viral/eukaryotic genomes and redundant conspecific strain count) and simplifies `spatial_loss` to its 3 independent statistics. On a 56-species RefSeq clinical panel with `20,000` pairs of an abundant unindexed background bacterium, `10`-pair rare-pathogen recall rises from `1/8` to **`8/8`** (`10–20` pairs combined across 1- and 3-background mixes double from **`13/32` to `26/32`**), same-library co-infection recall lifts from **`9/12` to `11/12`** (`5/6` even at `35–70` pairs), `Open-8500` abundance L1 reaches a new low **`0.6629`**, and open community F1 stays closely aligned (`Open-8500 0.7724` [`-0.13 pp`], `Open-2500 0.6421` [`-0.30 pp`, L1 `0.7345`], `9` Vetted Mocks `0.9131` [`-0.02 pp`]; `0/8` LSO sister FPs [`7` total non-sister calls], `0/14` reduced-depth absent-species titration FPs, `16/16` clinical spikes, `0/16` taxonomic and `0/8` AMR nulls).
- **AMR consensus, paralog & host-linkage hardening:** Combines gene-wide pooled Poisson background calibration (`poisson_sf(n, rho_pool * d_j) <= alpha_rank / (3*L)`) with Gumbel extreme-value `Bar` and full-gene Pass-2 calibration across `settle`/`read_out`/`judge`, protects co-present alleles (including `50/50` 1-SNP variants at partial tip coverage) via the exact contradicted-missing-segment balance (`r.own >= absent_cov`), restricts AMR host attribution strictly to species-informative (`n_tied == 1`) links while preserving `ambiguous_host` for plasmids shared identically across called species even under library PE chimeras, scales per-gene cross-talk to `max(tot_called_bp, mean_ref_bp)` plus AMR windows (`Open-AMR 0.9914` [`+1` trace `pcoR` carryover on `SRR6799406`], `115` PacBio CLR AMR genes), and enforces BH-adjusted `called = (q_value <= alpha)` with exact positive `poisson_sf` and order-invariant `amr.tsv` `q_value` (Fixes #34; `97/97` pytest on GCC & Clang, `44/44` ASan+UBSan, `1036.5 MB` streaming RSS under hard `2.00 GiB` cgroup).
- **Honest constant-sensitivity disclosure:** Total open sensitivity constants remain **`6`** (unchanged from `1.0.0`), with `RHO_XTALK = 5e-6` now shared by the species cross-talk ceiling (`9-Mock` `0.9098 / 0.9131 / 0.9177` and `cami2_marine_sr_s0` `0.7458 / 0.7473 / 0.7473` at `0.5× / 1× / 2×`; `0` open constants in strain deconvolution).

### Summary of 1.0.1 vs. 1.0.0 improvements & honest trades

| Benchmark suite | 1.0.0 | 1.0.1 | Delta |
|---|---:|---:|---:|
| 56-species RefSeq abundant-background low-depth (10-20p, hits / 32) | 13/32 | **26/32** | +13 hits (2.0x recall; 10p 1-bg 1/8 to 8/8) |
| Co-infection titration (`SRR12829161`, hits / 12) | 9/12 | **11/12** | +2 hits (6/6 at 210-700p, 5/6 at 35-70p) |
| Open-8500 abundance error (12/12 weighted L1, lower better) | 0.6630 | **0.6629** | -0.0001 (new low) |
| Real vetted Zymo/D6331 mocks (n = 9, mean F1) | 0.9133 | **0.9131** | -0.02 pp (+6.03 pp vs. Sylph) |
| Open-8500 community benchmark (n = 12, mean F1) | 0.7737 | **0.7724** | -0.13 pp (+6.94 pp vs. Sylph) |
| Open-2500 community benchmark (n = 16, mean F1 / L1) | 0.6450 / 0.7216 | **0.6421 / 0.7345** | -0.30 pp / +0.0129 (+4.65 pp vs. Sylph) |
| Open-AMR CDC/FDA isolates (n = 4, exact / family F1) | 0.9969 / 0.9969 | **0.9914 / 0.9914** | -0.56 pp (+1 trace pcoR on SRR6799406; +13.00 / +9.25 pp vs. KMA) |
| Open-LSO sister false positives (total calls) | 0/8 (6) | **0/8 (7)** | 0 sister FPs (+1 trace non-sister call) |
| Audited open sensitivity constants | 6 | **6** | Unchanged (1 shared with species cross-talk ceiling; 0 in strain deconvolution) |

## What's new in 1.0.0 (vs. 0.14.1)

- **Single-file Format v4 landmark engine (-9,861 net native lines [21,665 to 11,804], 24 to 6 open sensitivity constants):** Replaces the legacy Format v2/v3 chaining and posting-list engine with a self-contained single-file Format v4 landmark archive (`23`-bp open syncmer + `2 x 15`-bp flanking extensions). On 8,522 RefSeq genomes plus the 3.1 Gb T2T-CHM13 human host, index size drops 8.8x from 45.4 GiB (48.8 GB) to 5.141 GiB (5.52 GB) (2,506 genomes + CHM13 drops 7.4x from 14.429 GiB to 1.946 GiB with 3.61x faster build (295 to 82 s) at 2.00x less peak RAM (3.08 to 1.54 GiB)). Legacy pre-1.0 Format v1/v2/v3 `.lit` files are rejected cleanly with exit code 2 and an actionable rebuild message (`littoral build` in 1.0.0).
- **Faster than Sylph 1.1.0 in BOTH mmap and streaming modes at less than half the RAM (matched 16-thread CPU):** Using async vendored `zlib-ng 2.3.3` with exact hardware thread budgeting, LITTORAL 1.0.0 profiles the 8,522-genome + CHM13 marine short-read metagenome in 14.88 s median in mmap mode (1.27x faster than Sylph 1.1.0 at 18.97 s on the exact same 16-vCPU VM) and 15.64 s median in streaming mode at 1.01 GiB peak RSS (1.21x faster than Sylph 1.1.0 at 2.32x less RAM than Sylph's 2.34 GiB; on the 2,506-genome index on the exact same 16-vCPU VM, 1.0.0 runs 4.80x faster than 0.14.1 at 8.25x less mmap RAM [6.58 s vs. 31.63 s]). Under a hard Linux kernel 2.00 GiB container memory cap (`memory.max = 2147483648`), streaming completes cleanly at 1.00 GiB peak RSS (1,022.3 MB) with 0 OOM kills and byte-identical 4-TSV parity.
- **Stronger accuracy, abundance, and absent-species LSO calibration:** LITTORAL 1.0.0 matches or improves on published 0.14.1 across all three open F1 suites and abundance L1 while substantially outperforming Sylph (+0.049 to +0.071 F1): Open-8500 mean F1 rises +0.55 pp from 0.7683 to 0.7737 (+7.07 pp ahead of Sylph 0.7030), Open-2500 mean F1 rises +2.71 pp from 0.6179 to 0.6450 (+4.94 pp ahead of Sylph 0.5956), mean abundance error is slightly lower than both 0.14.1 and Sylph on both suites (exact 16/16 Open-2500 L1 0.7216 vs. 0.7262 in 0.14.1 and 0.730 in Sylph; exact 12/12 Open-8500 L1 0.6630 vs. 0.6646 in 0.14.1 and 0.688 in Sylph, with paired 95% CIs spanning zero), 9 real vetted Zymo/D6331 mocks reach 0.9133 (+0.37 pp vs. published 0.14.1 at 0.9097 and +6.05 pp ahead of Sylph 0.8528; a rebuilt 8,522-genome 0.14 run scored 0.921 within dataset-level noise [-0.044..+0.028]), and Open-LSO sister false positives drop from 2/8 to 0/8 (6 total calls; exact 2x7 reduced-depth absent-species titration drops from 14/14 to 0/14) while cleanly ascending novel relatives to genus and family rank with C0-continuous clade excess attribution.
- **Hardened O(1)-RAM intra-species strain deconvolution:** Runs a landmark-bounded post-inference streaming sweep strictly over called multi-assembly species (0 bytes overhead on nulls or single-assembly panels), combining a unified 53-bp center-plus-wing sequencing-error null, within-locus biallelic co-occupancy (eliminating 50/50 phylogenetic splitting on unindexed clonal isolates), and active-invariant collapsed self-stopping SQUAREM EM. All 7 single-strain Zymo mocks and single-species clonal isolates (nist_rm8376, SRR6985724; plus ERR11422908 8/8, SRR12324253 11/11, SRR15702472 11/11, SRR29111775 11/11, and all 16/16 clinical spike-ins) resolve to exact 1 strain per species, while multi-strain communities (CAMI II Strain) retain genuine co-occurring strains.
- **Global min-hash PE chimera invariance & AMR continuity:** Uses a deterministic global bottom-4096 symmetric min-hash merge for paired-end chimera background estimation, preserving 100% 4-TSV SHA-256 invariance across read shuffle, mate swap, thread count, ONT reverse complement, lossless gzip recompression, and 1x/5x/15x PCR duplication while keeping Open-AMR at 0.9969 exact and 0.9969 family F1.

### Summary of 1.0.0 vs. 0.14.1 improvements

| Benchmark suite | 0.14.1 | 1.0.0 | Delta |
|---|---:|---:|---:|
| Real vetted Zymo/D6331 mocks (n = 9, mean F1) | 0.9097 | **0.9133** | +0.37 pp (+6.05 pp vs. Sylph) |
| Open-2500 community benchmark (n = 16, mean F1) | 0.6179 | **0.6450** | +2.71 pp (+4.94 pp vs. Sylph) |
| Open-8500 community benchmark (n = 12, mean F1) | 0.7683 | **0.7737** | +0.55 pp (+7.07 pp vs. Sylph) |
| Open-2500 abundance error (16/16 weighted L1, lower better) | 0.7262 | **0.7216** | -0.0046 (slightly lower than 0.14.1 and Sylph 0.730, CI spans 0) |
| Open-8500 abundance error (12/12 weighted L1, lower better) | 0.6646 | **0.6630** | -0.0016 (slightly lower than 0.14.1 and Sylph 0.688, CI spans 0) |
| Open-AMR CDC/FDA isolates (n = 4, exact / family F1) | 0.9969 / 0.9969 | **0.9969 / 0.9969** | 0.00 pp (+13.56 / +9.81 pp vs. KMA) |
| Open-LSO sister false positives (total calls) | 2/8 (8) | **0/8 (6)** | -2 sister FPs (-2 total calls; 7/7 novel ascents) |
| Clinical pathogen spike-ins (1M & 10M host, 10 & 25 pairs) | 16/16 | **16/16** | 0 non-background FPs; exact 1 strain/species |
| 8,522-genome + CHM13 index size (single `.lit` file) | 45.4 GiB (48.8 GB) | **5.141 GiB (5.52 GB)** | 8.8x smaller on disk |
| 8,522-genome marine SR wall time (16t, mmap / stream) | 34.2 s / 41.6 s | **14.9 s / 15.6 s** | 2.3x / 2.7x faster (1.27x / 1.21x faster than Sylph 19.0 s; 1.01 GiB stream RSS) |
| Audited open sensitivity constants | 24 | **6** | -18 retired (-75%; 0 open in species/strain core) |

<details>
<summary>Earlier release notes (0.14.1 vs. 0.14.0)</summary>

## What's new in 0.14.1 (vs. 0.14.0)

- **Unified `--alpha-rank` control for AMR consensus readout (25 -> 24 open constants):** Removes the hardcoded `rx::ALPHA = 0.05` constant in `resist.hpp` and wires the declared CLI `--alpha-rank` level (default 0.05) explicitly across all five `Bar::bar(...)` extreme-value consensus gates and the Wilson `z2` divergence test. At the default `--alpha-rank 0.05`, all species, strain, taxonomy, and AMR outputs are 100% call- and byte-identical to 0.14.0.
- **Explicit clinical safety metadata for legacy AMR indexes (`summary.json`):** Adds machine-readable `amr_status` (`ok`, `no_amr_in_index`, or `skipped_legacy_unmatched`) and JSON-escaped `amr_warning` to `summary.json`, ensuring downstream clinical pipelines can never confuse a skipped pre-0.14.0 custom-catalog AMR run with a negative resistance finding.
- **Refreshed benchmark documentation:** Promotes current open, multi-platform mock, and independent 48-isolate AMR / KMA / short-gene truncation benchmarks to the top of the Benchmarks section.

</details>

<details>
<summary>Earlier release notes (0.14.0 vs. 0.13.0)</summary>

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

</details>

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
- **Independent blind 0.8.0 validation & refreshed master plates:** Sealed 2,506 F1 rises 0.5226 to **0.5379** (+5.01 pp vs. Sylph, CI spans 0; 8,522: 0.5743 to 0.5683), open 2,506 reaches **0.5986** (level with Sylph 0.5956), and 48.8 GB slowdown vs. Sylph drops to **1.73x–2.89x** `mmap` (**1.93x–3.21x** `stream`) with 64 vendored `zng_*` symbols on bare Debian 12 slim.

</details>

## Highlights

- **Zero dataset-specific tuning:** Only I/O paths, thread count, `--index-mode`, optional outputs, and declared statistical levels (`--alpha`, `--alpha-rank`) are exposed (`--query-side-decoys` is accepted as a legacy no-op because Format v4 embeds compact 8-byte reverse controls unconditionally); unknown flags exit 2.
- **Compact single-file Format v4 index:** Stores microbial 53-bp landmarks, 3.1 Gb human host Bloom filter, and NCBI AMR catalog in one checksum-verified `.lit` file (5.141 GiB [5.52 GB] for 8,522 genomes + CHM13, 8.8x smaller than 45.4 GiB [48.8 GB] Format v3; 1.946 GiB for 2,506 genomes + CHM13, 7.4x smaller). Pre-1.0 Format v1/v2/v3 indexes exit 2 cleanly with a rebuild message.
- **Competitive clinical precision (8,821 genomes, `AS1 - AS2 >= 10`, `blen >= 40`):** CSF v1 holds 82/95 (86.3%, 13 other-wins), CSF v3 holds 41/47 (87.2%, 6 other-wins), and `patmg` holds 10/14 (100% identical to 0.8.0 across CSF v1, CSF v3, and patmg).
- **Mock accuracy and abundance:** ATCC MSA-1003 is 0.905 (19/3/1); Zymo D6310 Illumina L1 is 0.037 (Sylph: 0.044); ATCC MSA-1002 even is 0.974 (19/0/1, 0 FPs); Zymo D6300 1,005-gen is 1.000 (10/0/0, L1 0.105).
- **Adversarial streaming integrity:** Corrupt, truncated, and legacy Format v1/v2/v3 `.lit` files exit 2 cleanly with zero `SIGABRT` via `fast_body_checksum_fd` and per-bucket `d.hash` verification; streaming runs at 340.1 MB (0.33 GiB) peak RSS — and 346.7 MB even under a hard Linux kernel 1.00 GiB container memory cap (`0` OOM kills) — with 100% 4-TSV `mmap == stream == auto` byte-parity and 6-file `mmap == stream` SHA-256 parity across compilers and thread counts.
- **Strict determinism:** Zero RNG. All four TSVs are byte-identical across threads (1, 4, 16), GCC and Clang (0 FMA via `-ffp-contract=off`), `mmap` and `stream`, 10 read shuffles, full 8.79M-pair mate swaps, and SE reverse complements.
- **Optional novel-virus rescue:** Hands unclassified reads to PARALLAX (`littoral rescue`), recovering 6,633/9,914 reads across 5 held-out viruses (100% family purity; recorded in 0.2.0).

![LITTORAL 1.1.0 accuracy, resistance genes, absent-species calibration, and null controls](figures/fig1_accuracy_and_calibration.png)

*Figure 1: LITTORAL 1.1.0 accuracy. A, Mean F1 for species, or for families in the three human CAMI II samples of each open set; intervals are paired bootstraps over samples. LITTORAL 1.0.0 scored 0.774, 0.645 and 0.913. These sets were used during development. With their own databases, mOTUs3 (0.837) and MetaPhlAn4 (0.808) beat LITTORAL (0.779) on the 8 Open-8500 samples they ran. The 95% interval of each abundance difference includes zero. B, The 48 isolates were run with 0.14.0; resistance-gene calling has changed since. Short genes: 650 bases or less; lines are 95% intervals. Same names: KMA hits renamed to NCBI gene names. C, Hollow marks appear where that build called as many species. A close relative is a species of the same genus; 1.1.0 also made 7 calls of other species across the 8 isolates. The 14 runs are two isolates at seven depths. At 10,000 pairs, an early 1.0.0 build called a relative of K. variicola; that depth has not been run again. D, Resistance genes (gene) were tested on the 2,506-genome index only. The 10M-pair human sample contains E. coli reads, and E. coli was called there. E. coli was added to 262k to 700k pairs of the other species; LITTORAL itself had assigned those reads to species. In simulated samples with a 56-species index, 1.1.0 found 85 of 96 added pathogens, with 3 false calls.*

## Installation

Requires Python 3.10+ and a C++20 compiler (GCC 10+ or Clang 12+). Ships minimal vendored `zlib-ng 2.3.3` built automatically with zero CMake or system `libz-ng-dev` needed (prefers system `libz-ng` if installed; set `LITTORAL_NO_ZLIB_NG=1` for system `-lz`). Zero third-party Python runtime dependencies are required.

```bash
pip install littoral
```

For optional translated novel-virus rescue via PARALLAX:

```bash
pip install "littoral[rescue]"
```

Linux builds pass `-fPIE -pie` (`ET_DYN`) and `-ffp-contract=off` (zero FMA). Every OpenMP directive is guarded with `#ifdef _OPENMP` for Apple Clang on macOS. LITTORAL 1.0.0 uses single-file Format v4 `.lit` archives; rebuild pre-1.0 `.lit` indexes once with `littoral build` (pre-1.0 indexes exit 2 with a clear rebuild message).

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

1. **Canonical single-file Format v4 landmark indexing:** Reference and AMR contigs are normalized to A/C/G/T/N, canonically oriented (`min(seq, revcomp(seq))`), and sorted before extracting canonical open syncmers (k = 23, s = 15, t = 4, w = 9). Rare 50-bit landmark centers (spacing 7 x 23 = 161 bp) are stored with 2 x 15-bp flanking extensions (53 bp total) in 234,465 prefix buckets alongside an embedded cache-line-blocked human host Bloom filter and `LITAMR01` AMR catalog.
2. **Read-once host depletion and streaming landmark intersection:** Async vendored `zlib-ng 2.3.3` readers feed OpenMP worker tiles that filter host reads via exact binomial/LLR survival and spill 16-byte query words into 916 prefix pages. Pass 2 intersects query pages against `.lit` buckets either via `mmap` or 64-genome banded `WindowLog` + `ReductionTile` `pread` streaming (`340.1 MB` [0.33 GiB] RSS, verified at `346.7 MB` even under a hard `1.00 GiB` cgroup cap).
3. **Statistical presence, spatial uniformity, and rank ascent:** Per-genome evidence combines Beta-Binomial presence testing (BH-FDR at `--alpha`), pure Negative-Binomial capture-recapture retention (`retention()`), a Poisson occupancy profile-LRT negative dominance bound (`occ_profile_lrt`), a monotone `min(kl_post, lrt)` positive upper bound (`occ_pos_profile_lrt`) applied to genus and family rank ascent (leaving species-rank positive retention evidence uncapped to preserve 10-pair clinical spikes), log-space uniform-prior occupancy posterior mean (`occ_posterior_mean`), Jukes-Cantor wing identity, Kuiper spatial uniformity, and leave-one-species-out cross-interference. Novel relatives below 95% ANI ascend cleanly to genus (>= 86% ANI) or family (>= 78% ANI) rank with C0-continuous clade excess attribution.
4. **O(1)-RAM intra-species strain deconvolution:** For called multi-assembly species only (0 bytes overhead on nulls), a landmark-bounded streaming sweep selects secondary strains using a unified 53-bp center-plus-wing sequencing-error null and within-locus biallelic co-occupancy, then apportions abundances via active-invariant collapsed self-stopping SQUAREM EM.
5. **Consensus-first AMR readout & host linkage:** Palindromic syncmer windows (`resist.hpp`), canonical window deduplication, Gumbel extreme-value consensus gating (`--alpha-rank`), frame-0 protein translation against bundled NCBI AMRFinderPlus 2024-07-22.1, and bottom-4096 min-hash chimera-calibrated flanking host attribution.

See `METHOD.md` for full equations and `C3_CONSTANT_AUDIT.md` for the AST-complete constant perturbation audit (1 open sensitivity constant remaining: `RHO_XTALK = 5e-6`, down from 6 in `1.0.1` and 24 in `0.14.1`; 0 in strain deconvolution).

## Benchmarks

*Note: The public benchmark suites below (`Open-2500`, `Open-8500`, 9 vetted mocks, `Open-LSO`, `Open-AMR`, and titration/null controls) were used iteratively during development.*

### Current Open Benchmarks & Multi-Platform Real Mocks (v1.1.0 vs. v1.0.1 & Incumbents)

Evaluated end-to-end on matched 16-vCPU Linux CPU instances using genuine Format v4 `.lit` indexes with embedded 3.1 Gb T2T-CHM13 human host depletion (`bb_clinical_2500` 2,506 genomes + 8,342 NCBI AMR, 1.967 GiB; `bb_refseq_8500` 8,522 genomes + CHM13, 5.141 GiB; `bb_clinical_lso` 2,498 genomes + CHM13) with 0 failed runs, 0 non-converged EM runs, and 0 NaN/Inf values.

| Benchmark Suite | LITTORAL 1.1.0 | Prior (1.0.1) | Best Incumbent | Notes |
|---|---:|---:|---:|---|
| Real multi-platform mocks (9 Zymo / D6331) | **0.9131** | 0.9131 | 0.8528 (Sylph) | Exact parity vs. 1.0.1; +6.03 pp ahead of Sylph; exact 1 strain/sp on clonal mocks |
| Open 2,506-genome suite (n = 16) | **0.6467** | 0.6421 | 0.5956 (Sylph) | +0.46 pp vs. 1.0.1 (new all-time record; zymo_d6310_pacbio 0.750 -> 0.824); +5.10 pp ahead of Sylph; 16/16 L1 0.7324 |
| Open 8,522-genome suite (n = 12) | **0.7724** | 0.7724 | 0.7030 (Sylph) | Exact parity vs. 1.0.1; +6.94 pp ahead of Sylph; 12/12 L1 0.6629 (lower than Sylph 0.688) |
| 56-species RefSeq abundant-background (10-20p) | **26/32** | 26/32 | — | 2.0x low-depth recall vs. 1.0.0 (13/32); 85/96 across full 56-species suite with 3 false calls |
| Open AMR exact-allele F1 (4 CDC/FDA) | **0.9874** | 0.9914 | 0.8614 (KMA) | +12.60 pp ahead of KMA under derived Karlin-Altschul + 61-codon identity (-1 mecR1 on SRR6985724) |
| Open AMR family F1 (4 CDC/FDA) | **0.9874** | 0.9914 | 0.8989 (KMA) | +8.85 pp ahead of KMA (same single mecR1 call on SRR6985724) |
| CAMI II PacBio CLR long-read AMR (unique genes) | **116** | 115 | — | +1 unique CLR AMR gene under derived Karlin-Altschul threshold |
| Open LSO sister calls (8 isolates) | **0/8 (7)** | 0/8 (7) | — | 0 sister species FPs; 7/7 novel isolates cleanly ascend to genus/family |
| Clinical spike-in recall (1M–10M, 10–25 pairs) | **16/16 (0 FP)** | 16/16 (0 FP) | — | 4/4 at every depth; exact 1 strain/species |
| Same-library co-infection (262k–700k + 35–700 pairs) | **11/12** | 11/12 | — | 6/6 across 210–700 pairs; 5/6 across 35–70 pairs |
| 5-class null & invariance suite | **0 FP / exact** | 0 FP / exact | — | 0 species/strain/genus/family FPs (16/16) & 0 AMR FPs (8/8 on 2,506+AMR); byte-exact shuffle, mate-swap, ONT RC, 1x/5x/15x PCR-dup, `mmap == stream` |
| 8,522-genome marine SR (16t, mmap / stream) | **9.21 s / 9.58 s** | 15.02 s / 15.72 s | 19.45 s (Sylph) | Same-VM warm-cached vs. Sylph: **2.11x mmap & 2.03x stream faster**, **340.1 MB stream RSS (7.04x less RAM; 346.7 MB / 91.1 s under hard 1.00 GiB cap; cold disk 52.8 s)** |

### Independent 48-Isolate 12-Species AMR Panel & Short-Gene / Truncation Performance

Evaluated against NCBI AMRFinderPlus assembly ground truth across 48 clinical isolates spanning 12 bacterial species (same NCBI AMRFinderPlus 2024-07-22.1 catalog). On the 4-isolate CDC/FDA Open-AMR panel above, LITTORAL 0.13.0 scored 0.8718 exact / 0.9084 family (+1.42 / +1.48 pp over 0.12.0 via trace cross-talk gating); on the 48-isolate panel, 0.14.0/0.14.1's consensus-first readout (`resist.hpp`) is compared directly against KMA (both standard recipe and KMA mapped to identical official NCBI `fam.tab` names) and the legacy k-mer AMR baseline (0.12.0):

| AMR Method (48 isolates, 12 species) | Exact Macro F1 | Family Macro F1 | Short-Gene Recall (<= 650 bp) | Notes |
|---|---:|---:|---:|---|
| **LITTORAL 0.14.0 / 0.14.1** (`resist.hpp`) | **0.9393** | **0.9536** | **309/335 (92.24%)** | 11.96 s mean wall (stream); 1x == 5x PCR-dup invariant |
| KMA (same official NCBI `fam.tab` names) | 0.8647 | 0.9086 | 275/335 (82.09%) | +7.46 pp pure method gain for LITTORAL above naming |
| KMA (standard locked recipe) | 0.7855 | 0.8372 | — | +15.38 pp exact / +11.64 pp family for LITTORAL |
| LITTORAL 0.12.0 (legacy k-mer AMR) | 0.7883 | 0.8451 | 277/335 (82.69%) | +15.10 pp exact / +10.85 pp family for LITTORAL |

- **Short-gene and structural truncation behavior:** Continuous terminal truncation weighting (`own >= missing + proven_absent_tail`, zero coverage step cliffs) cleanly rejects 5'- and 3'-flanked truncated pseudogenes (60% and 62.5% remaining ORF) and 40%-to-60% flanked truncations while preserving full-length genes carrying minor 2%–5% terminal cassette variation and lifting <= 650 bp short-gene recall by +9.55 pp over 0.12.0 and +10.15 pp over same-names KMA. Unflanked partial fragments lacking chimeric overhang remain a physical edge case governed by the 50% covered-length balance.
- **Low-depth short reads (20k-read trimmed CDC/FDA, n = 4):** 0.4963 exact / 0.5181 family F1 (parity with legacy 0.13.0 at 1x–2.5x depth while emitting official family-level symbols whenever consensus depth is < 2x).

<details>
<summary>Historical open benchmark tables (v0.10.0 vs. v0.9.0 and v0.9.0 vs. v0.8.0)</summary>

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

</details>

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

Measured on published `littoral==0.8.0` (independent blind validation, passed with zero regressions on bare Debian 12 slim with 64 statically linked vendored `zng_*` symbols; 0.9.0 blind evaluation deferred until 1.0.0; zero dataset identifiers; `tie_tol = 0.01`):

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

![LITTORAL 1.1.0 index size, warm/cold profiling speed, streaming and 1 GiB cgroup memory, and engine simplification](figures/fig2_systems_scaling_and_ecosystem.png)

*Figure 2: LITTORAL 1.1.0 size, speed and memory. A, All indexes include the human genome; the index format has not changed since 1.0.0. Builds: 16 threads, both releases on one machine, one run each. B, Marine sample: 16.65 million read pairs. The first two blocks are five runs each on one machine; the third is three runs on another machine of the same type. Files cached means the index and reads were already in the computer's file cache, as in every run not marked otherwise. Reading them from disk took 53 s in both releases; Sylph was not timed that way. C, Memory is the peak resident size of the process. The limited run and those with per-read files are single runs, so their times are approximate. Under the 1 GiB limit little room is left for cached files, and the run took 91 s instead of 9.6 s. Per-read files: a label for every read pair, plus the unclassified reads. In memory, the whole index is mapped, and LITTORAL uses more than Sylph. D, Constants are counted in the project's own audit. Halving or doubling the last sensitive one moves mean F1 on the vetted mocks from 0.913 to 0.910 or 0.918. Line counts leave out the bundled zlib-ng library. Version 1.1.0 can also read and compare abundance tables in the .pbx format.*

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

- **Zero dataset-specific tuning, not zero constants:** Only **1** open sensitivity constant remains (`RHO_XTALK = 5e-6`, down from `6` in `1.0.1` and `24` in `0.14.1`, `-95.8%`; `0` in strain deconvolution), tracked honestly in `C3_CONSTANT_AUDIT.md` alongside two non-tuning reference/discrete guards in `resist.hpp` (`0.9` curated NCBI AMRFinderPlus complete/partial HMM boundary and `3` minimum placement groups for low-depth 1x ref-only calls).
- **Format v4 rebuild required for pre-1.0 indexes:** `LITTORAL 1.0.0` retires legacy Format v1/v2/v3 `.lit` archives (`-9,861` net native LOC: `21,665 -> 11,804`) in favor of the 8.8x-smaller single-file Format v4 landmark archive (`5.141 GiB` [5.52 GB] vs. `45.4 GiB` [48.8 GB] for 8,522 genomes + 3.1 Gb CHM13). Passing a pre-1.0 `.lit` index exits cleanly with code 2 and instructions to rebuild once with `littoral build`.
- **Per-genome build memory & external sharding:** `littoral build` canonicalizes one genome at a time and externally sorts landmarks across 64 unlinked shards (`1.54 GiB` peak build RAM for 2,506 genomes + CHM13; `1.69 GiB` for 8,522 genomes + CHM13).
- **Streaming spill & container memory:** On 8,522 genomes + CHM13 (`5.141 GiB` index), `stream` mode uses `340.1 MB` (`0.33 GiB`) peak RSS (`346.7 MB` verified under a hard `1.00 GiB` Linux cgroup cap with `0` OOM kills; `91.1 s` under `1 GiB` page-cache eviction vs. `9.58 s` warm-cached) and spills compact query pages to unlinked temporary files during Pass 1.
- **Unindexed close relatives & strain resolution limits:** Novel organisms below 95% ANI ascend cleanly to genus (>= 86% ANI) or family (>= 78% ANI) rank in `taxonomy.tsv` with C0-continuous clade excess attribution rather than forcing false species calls. Intra-species strain deconvolution resolves co-occurring indexed strains down to ~1%–2% relative abundance and 99.92% ANI when sequencing depth covers diagnostic 53-bp landmarks; closely related unindexed strains with < 1x diagnostic coverage collapse to the closest indexed representative.
- **AMR truncation edge cases:** Consensus-first AMR readout rejects flanked truncated pseudogenes via continuous terminal truncation weighting (`own >= missing + proven_absent_tail`) while preserving full-length alleles with minor terminal variation; unflanked partial fragments without chimeric overhang remain governed by the 50% covered-length balance.
- **Scope:** Reverse-control q-values calibrate statistical sequence-matching null hypotheses rather than external lab contamination; LITTORAL performs reference-guided profiling, strain deconvolution, and AMR calling rather than de novo MAG assembly/binning.

## License

Apache-2.0. See `LICENSE` and `CITATION.cff`. Bundles a minimal subset of `zlib-ng 2.3.3` (zlib License) and a compressed binary reference table derived from the NCBI Reference Gene Catalog / AMRFinderPlus database `2024-07-22.1` (U.S. Government Work, Public Domain under 17 U.S.C. § 105).
