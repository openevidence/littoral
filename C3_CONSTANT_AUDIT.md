# LITTORAL v1.3.0 Constant-Sensitivity Audit (`src/littoral/_native/`)

This audit inventories every compile-time `constexpr` and algorithmic numeric literal remaining across all `21` native source files (`16,415` total lines: `20` C++20 `.hpp/.cpp` files = `16,372` LOC + `embed_amr.py` = `43` LOC) in `src/littoral/_native/` (through `v1.3.0`).

Every non-infrastructure constant is classified via AST inspection and live `0.5x / 2.0x` empirical perturbation sweeps on real 16-vCPU cloud metagenomic benchmarks (`DB_8522 + CHM13`, `DB_2506 + 8,342 NCBI AMR`, `Open-AMR`, `9` vetted Zymo/D6331 mocks, `cami2_marine_sr_s0`, `ctrl:hg001_100k`, `ctrl:rand_2m`):

- **`DERIVED`:** Fixed by DNA alphabet (`|Sigma| = 4`), RFC 1951 DEFLATE / bit-width packing, exact statistical/asymptotic theory (Karlin-Altschul extreme-value alignment, Jukes-Cantor 61-codon amino-acid conservation, Przyborowski-Wilenski Two-Poisson conditional binomial FWER, Negative-Binomial single-vs-multi-host marginal posterior, Kuiper Brownian bridge, Stirling/Bernoulli Beta-Binomial tail, HyperLogLog), or user CLI defaults (`--alpha`, `--alpha-rank`, biological species/genus/family ANI definitions).
- **`INFRA/TILE`:** Memory/buffer/shard/chunk/tile sizing, SIMD register width, or binary format layout that does not alter statistical calls.
- **`HARMLESS_FLAT`:** Empirically flat (`0` call diffs on real communities and `0` null FPs) across `0.5x` and `2.0x` perturbation, or an external curated reference boundary (`NCBI AMRFinderPlus`).
- **`OPEN_CLIFF`:** Sensitive heuristic/algorithmic threshold tracked openly until replaced by a genuinely data-driven derivation.

`v1.2.0` adds no constant that can alter a call: `landmark_model.hpp`, `landmark_tail.hpp`, `stats.hpp` and `resist.hpp` are byte-identical to `v1.1.0`, and the three result tables are byte-identical on every open and null dataset. Its new literals are listed in section 5.

## Summary Scoreboard (`v0.14.1` -> `v1.3.0`)

| Metric | `v0.14.1` | `v1.0.1` | `v1.1.0` / `v1.2.0` | **`v1.3.0`** |
|---|---:|---:|---:|---:|
| Total native C++20 LOC (`src/littoral/_native/*.{hpp,cpp}`) | `21,665` | `11,883` | `13,465` / `15,454` | **`16,372`** (`20` C++20 files + `43` LOC `embed_amr.py` = `16,415`) |
| **Open sensitivity targets (`OPEN_CLIFF`)** | 24 | 6 | 1 | **`0`** (`-24` vs. `0.14.1`, `-100%`) |
| Open cliffs in species/strain engine (`landmark*.hpp` + `stats.hpp`) | 21 | 1 shared | 1 shared | **`0`** (`RHO_XTALK` retired by 1-error syncmer survival law) |
| Open cliffs in AMR & host linkage (`resist.hpp` + `profiler.hpp` + `types.hpp`) | 3 | 6 | 1 shared | **`0`** (`RHO_XTALK` retired by empirical decoy rate `r_bg_decoy`) |

## 1. Remaining Open Sensitivity Targets (`0` Total — `RHO_XTALK` Retired in `v1.3.0`)

| # | Former Symbol | Replacement in `v1.3.0` | Status |
|---|---|---|---|
| — | `RHO_XTALK = 5e-6` | Species interference uses 1-substitution 23-mer survival `quality^(K_MER - 1) * (1 - quality) / (3 * footprint)` (`landmark_model.hpp`, where `/ 3` is the matching non-reference nucleotide, `/ footprint = 1/161` normalizes landmark counts to per-bp exposure, and noiseless `quality == 1.0` yields `rho_derived == 0` while reverse-control and `leak_evidence` bounds remain active); AMR readout uses empirical per-bp decoy background `r_bg_decoy` (`profiler.hpp`, `resist.hpp`). | **RETIRED (`DERIVED` / empirical decoy)** |

## 2. Five Open Sensitivity Targets Retired in `v1.1.0` (`6 -> 1`)

1. **`MISMATCH = 5` (`resist.hpp`) -> DERIVED `MIS_PEN = 4`, `SUB_STEP = 5`, `W_SYNC = 5`:** Unique minimum integer mismatch penalty `m* = floor(FAMILY_ANI_CUTOFF / (1 - FAMILY_ANI_CUTOFF)) + 1 = 4` guaranteeing strictly negative ungapped Karlin-Altschul drift `E_theta[s] = theta - m*(1 - theta) < 0` for all non-homologous sequences below `FAMILY_ANI_CUTOFF = 0.78`; `SUB_STEP = 1 + MIS_PEN = 5` is the exact 1-substitution score step; `W_SYNC = K - S + 1 = 5` is the exact open-syncmer window stride.
2. **`MIN_SCORE = 32` (`resist.hpp`) -> DERIVED `karlin_altschul_min_score(total_bp, query_unique_bp, alpha_fdr)`:** Exact Newton root `lambda* = 1.383325269` of `0.25 * exp(lam) + 0.75 * exp(-4 * lam) = 1` with renewal upper bound `K_upper = 1 - exp(-lambda*) = 0.749257` over partition-invariant search space `(2 * q_bp / W_SYNC) * total_bp` at `--alpha`. Uses a monotone two-stage pre-filter (`q_bp = WIN <= q_bp_eff`) so pre-filtering never drops a segment clearing the final library threshold.
3. **`DEFAULT_MIN_IDENT = 0.90` (`resist.hpp`) -> DERIVED `species_codon_aa_identity() = 0.895932323`:** Exact compile-time Jukes-Cantor expected amino-acid conservation across all 61 bacterial sense codons evaluated at `SPECIES_ANI_CUTOFF = 0.95`.
4. **`MIN_LOG10_BF = 3.0` (`types.hpp`, `profiler.hpp`, `resist.hpp`) -> DERIVED Przyborowski-Wilenski (1940) Two-Poisson conditional binomial FWER (`profiler.hpp`) + BH-adjusted `poisson_sf` (`resist.hpp`):** Finite-exposure exact test against empirical decoy + library PE chimera background at `alpha_fdr / (n_called_amr * n_called_species)`.
5. **`MIN_UNIQUE_READS = 3` (`types.hpp`, `profiler.hpp`) -> DERIVED Normalized Single-Host (`H1: eta = 0`) vs. Equal-Parity Multi-Host (`H2: eta = 1/2`) Marginal Posterior + Exact `H1` Off-Host Two-Poisson FWER Rejection (`profiler.hpp`):** Proper Negative-Binomial normalization `-(e_best + m_bio + 1) * ln(2)` evaluated in `O(1)` RAM, paired with `called_sp_list.size() == 1` exact single-host handling and Two-Poisson FWER off-host rejection for asymmetric shared mobile elements.

## 3. Additional Minor Literals Audited Honestly in `resist.hpp`

| File:Line | Literal | Role | Classification |
|---|---|---|---|
| `resist.hpp:1916` | `uniq_place_grps < 3U` | Minimum distinct placement groups when `< 50%` of an AMR gene reaches `>= 2x` Gumbel `Bar` depth (prevents 1-2 read trace fragments from triggering low-depth 1x ref-only mode) | **HARMLESS_FLAT** (discrete minimum independent-fragment guard; BH-FDR `poisson_sf` governs calling above 3) |
| `resist.hpp:2037` | `0.9` | Curated NCBI AMRFinderPlus `F.complete` vs. `F.partial` HMM coverage boundary (`>= 90%` of amino-acid length uses curated complete-gene identity cutoff) | **CURATED_DB_SCHEMA** (NCBI AMRFinderPlus family table definition, not a LITTORAL tuning knob) |
| `resist.hpp:1416` | `d >= SUB_STEP` (`5`) | Minimum single-site depth floor for single-error `cnt == 1` noise-rate calibration in `Bar::bar()` (sites with `cnt > 1` always enter regardless of depth) | **HARMLESS_FLAT** (prevents `1/2 = 50%` noise spikes at `2x` coverage dips) |

## 4. Lossless Format v4 Streaming & SIMD Headers Added in `v1.1.0` (`INFRA/TILE` & `DERIVED/RFC1951`)

- `deflate_symbols.hpp` & `parallel_gzip.hpp`: RFC 1951 DEFLATE prefix trees (`<= 32 KiB` window, `512 KiB -> 2 MiB` bounded interval ring, `OnePass` `O_DIRECT`) — 100% `DERIVED/RFC1951` & `INFRA/IO` (`0` statistical parameters).
- `input_team.hpp`: Cooperative shared worker pool (`chunk = 4` static lane ordering) — `INFRA/SCHED`.
- `integer_pages.hpp`: Immutable paged external output map (`rows_` capped at `512` pairs/page, residue bitfilter + `fast_chunk_hash`) — `INFRA/SPILL`.
- `rolling.hpp`: Runtime-dispatched AVX-512 + BMI2 open-syncmer & low-complexity scanner (exact scalar oracle twin) — `DERIVED/SIMD`.
- `landmark_query.hpp` & `types.hpp`: `CountCertificate`, half-resident `BloomTail`/`BloomView`, `PartitionedRuns`, 64-genome banded `WindowLog`, `1 MiB` associative `ReductionTile`, fixed `1 MiB` `fast_body_checksum_fd` chunk — `INFRA/MEMORY`.

## 5. Workflow and High-Core Code Added in `v1.2.0` (`INFRA/TILE`, `DERIVED/FORMAT`)

None of the `v1.2.0` workflow literals affects a statistical call; each changes only speed, memory, or the bytes of an output format.

- `parallel_gzip.hpp`: `256 KiB` intervals, `512 KiB` lookahead (doubled once for a block that outruns it) and `8 Mi` output symbols per interval (`INFRA/IO`; anything that does not fit goes to the ordinary reader). `ReadPass`: at most `threads / (2 x files)` intervals in flight, or half as many and at most eight when streaming, never fewer than three; at most 32 joining threads when streaming one sample (`INFRA/SCHED`).
- `landmark_query.hpp`: byte budgets of private accumulators and shared pages (`INFRA/MEMORY`; totals are integer sums, equal for any budget).
- `read_output.hpp`: `256 KiB` compression blocks at DEFLATE level 1 (`INFRA/IO`).
- `panel_input.hpp`: synthetic taxids in `[2^52, 2^53)`, the largest range exact in a double (`DERIVED/FORMAT`).
- `taxonomy_report.hpp`: Kraken, MetaPhlAn and CAMI column formats (`DERIVED/FORMAT`).
- `_pbx.py`: expansion limits `1032` (RFC 1951) and `32768` (RFC 8878) (`DERIVED/FORMAT`).

## 6. Species Evidence Law (`v1.3.0`)

The law adds one structural number, the two lineages of the divergence model (`Divergence`, `landmark_model.hpp`), and no fitted weight: every evidence term enters as a log-likelihood ratio with weight 1. Below, `as shipped` reports the locked `v1.3.0` release binary, and the single-term perturbation rows record the Loop-4 pre-lock `0.5x / 2.0x` and lineage-count sensitivity sweep across the 543-sample benchmark replay. Columns are mean F1 on the 12-sample open suite (8,522-genome index), the 16-sample open suite (2,506-genome index) and the 9 mocks; *E. coli* found on its depth ladder; *Listeria monocytogenes* wrongly called on the *L. innocua* ladder; and false species on 16 simulated long-read mixtures.

| Change | F1, 12 | F1, 16 | F1, mocks | *E. coli* | *Listeria* false | Long-read false |
|---|---:|---:|---:|---:|---:|---:|
| as shipped (`v1.3.0`) | 0.788 | 0.653 | 0.914 | 26/37 | 4/37 | 1 |
| pre-lock baseline | 0.789 | 0.653 | 0.914 | 30/37 | 4/37 | 2 |
| leak x0.5 | 0.786 | 0.654 | 0.887 | 29/37 | 4/37 | 3 |
| leak x2 | 0.787 | 0.653 | 0.914 | 31/37 | 4/37 | 2 |
| spatial x0.5 | 0.788 | 0.652 | 0.914 | 31/37 | 4/37 | 2 |
| spatial x2 | 0.782 | 0.655 | 0.887 | 29/37 | 2/37 | 3 |
| identity prior x0.5 | 0.791 | 0.652 | 0.914 | 30/37 | 7/37 | 3 |
| identity prior x2 | 0.789 | 0.653 | 0.914 | 31/37 | 4/37 | 2 |
| lineages 1 | 0.781 | 0.654 | 0.876 | 24/37 | 4/37 | 3 |
| lineages 3 | 0.787 | 0.653 | 0.914 | 33/37 | 4/37 | 3 |
| lineages 4 | 0.785 | 0.652 | 0.914 | 33/37 | 4/37 | 4 |
| flank x0.5 | 0.786 | 0.649 | 0.914 | 31/37 | 3/37 | 2 |
| flank x2 | 0.786 | 0.652 | 0.914 | 30/37 | 4/37 | 2 |

Weaker spill-over evidence, or stronger coverage evidence, loses mock F1 (0.914 to 0.887). A single lineage is clearly worse and four add false calls; two is the evolutionary model, not the best-scoring setting of every column.


## 7. Index Format v5 — Short Genomes, Host Filter, and Genome IDs (`v1.3.0`)

Format v5 removes three capacity limits while keeping `sizeof(Landmark) == 16`, bounded streaming RAM, and full read compatibility with Format v4 archives:

| Constant | Value | Location | Classification | Rationale |
|---|---:|---|---|---|
| `full_set` | `1024` | `landmark.hpp` | `DERIVED / HARMLESS_FLAT` | Matches the 1,024-group tag-richness table (`Row::occupied`). Genomes `< 9.2 kb` keep all open syncmers (`1/9 bp`); genomes `9.2–165 kb` keep `1,024` landmarks smoothly meeting `1/161 bp` with zero discontinuity. |
| `dense_bits` | `12` (`4,096` buckets) | `landmark.hpp` | `INFRA/TILE` | Bucket count for extra short-genome landmarks; changes bucket granularity only, zero call change. |
| Host filter target FPR | `0.001` (`~14.2` bits/syncmer) | `index_io.hpp` | `DERIVED` | Exact blocked-Bloom inversion `(1 - exp(-k n / m))^k <= 10^-3` from distinct host syncmers (`P = 16` HyperLogLog, `0.4%` SE in `64 KiB`), verified empirically on 65,536 held-out syncmers after build. |
| Streaming host prefix | `256 MiB` | `types.hpp` | `INFRA/TILE` | Memory ceiling for resident filter words; remaining words of candidate blocks are confirmed via `pread`, so filter membership is bit-identical to `mmap` at any filter size. |
| `Locus` split | `max(20, bit_width(ng - 1))` up to `24` bits | `landmark.hpp` | `INFRA/TILE` | Keeps `20 + 12` bits (`4,096` windows) up to `1,048,576` genomes and shifts smoothly up to `24 + 8` bits (`16,777,216` genomes, `>= 256` windows). |

 Note also that inter-window coverage dispersion in `landmark_model.hpp` weights `pairs` by Simpson's inter-window co-occurrence probability `1 - bin_m2 / m^2` (zero constants), preventing single-window conserved hotspots from fabricating genome-wide dispersion.

### `0.5x / 1.0x / 2.0x` Sensitivity Sweep on `full_set` (Rebuilt 8,522-Genome Format v5 Index + 40-Panel Short-Genome Suite)

Locked `v1.3.0` scores **`0.78770` F1 / `0.65670` L1 / `0.91437` 9-Mock F1 / `0` null FPs** (`10.48 s / 338.9 MB` stream) on Format v5 (`full_set = 1024`) vs. `0.78592` F1 / `0.65697` L1 / `0.91437` 9-Mock F1 (`10.24 s / 345.1 MB` stream) on Format v4. The Loop-5 pre-lock `0.5x / 1.0x / 2.0x` perturbation sweep across `full_set` in `{512, 1024, 2048}` is recorded below:

| `full_set` (Loop-5 sweep) | F1, 12 (`Open-8500`) | L1, 12 | F1, 9 mocks | Null FPs | Stream s / MB | 5-read recall: HBV (`3.2 kb`) / HDV (`1.7 kb`) / Flu (`1.8 kb`) / Plasmid (`4 kb`) / Free phage (`40 kb`) |
|---:|---:|---:|---:|---:|---:|---|
| Format v4 (`1/161 bp`) | 0.78924 | 0.64922 | 0.91437 | 0 | 9.91 / 340.2 | 24/40, 25/40, 24/40, 26/40, 24/40 (0 FP) |
| `512` (`0.5x`) | **0.79087** | **0.64854** | **0.91437** | **0** | 10.03 / 333.3 | **40/40, 40/40, 39/40, 40/40**, 35/40 (0 FP) |
| `1024` (`1.0x`) | **0.79087** | **0.64854** | **0.91437** | **0** | 10.18 / 333.3 | **40/40, 40/40, 39/40, 40/40, 38/40** (0 FP) |
| `2048` (`2.0x`) | **0.79087** | **0.64854** | **0.91437** | **0** | 10.23 / 334.0 | **40/40, 40/40, 39/40, 40/40, 39/40** (0 FP) |

Across a `4x` range (`512` to `2048`), `Open-8500` F1, `Open-8500` L1, `9-Mock` F1 (`0.91437`), and null false calls (`0`) are flat to five decimal places (`0.00000` spread), while 5-read viral/plasmid recall below `9 kb` stays at `97.5–100%` (`0` false calls).
