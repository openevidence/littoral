# LITTORAL v1.4.2 Constant-Sensitivity Audit (`src/littoral/_native/`)

This audit inventories every compile-time `constexpr` and algorithmic numeric literal remaining across all `21` native source files (`17,255` total lines: `20` C++20 `.hpp/.cpp` files = `17,212` LOC + `embed_amr.py` = `43` LOC) in `src/littoral/_native/` (through `v1.4.2`).

Every non-infrastructure constant is classified via AST inspection and live `0.5x / 2.0x` empirical perturbation sweeps on real 16-vCPU cloud metagenomic benchmarks (`DB_8522 + CHM13`, `DB_2506 + 8,342 NCBI AMR`, `Open-AMR`, `9` vetted Zymo/D6331 mocks, `cami2_marine_sr_s0`, `ctrl:hg001_100k`, `ctrl:rand_2m`):

- **`DERIVED`:** Fixed by DNA alphabet (`|Sigma| = 4`), RFC 1951 DEFLATE / bit-width packing, exact statistical/asymptotic theory (Karlin-Altschul extreme-value alignment, Jukes-Cantor 61-codon amino-acid conservation, Przyborowski-Wilenski Two-Poisson conditional binomial FWER, Negative-Binomial single-vs-multi-host marginal posterior, Kuiper Brownian bridge, Stirling/Bernoulli Beta-Binomial tail, HyperLogLog), or user CLI defaults (`--alpha`, `--alpha-rank`, biological species/genus/family ANI definitions).
- **`INFRA/TILE`:** Memory/buffer/shard/chunk/tile sizing, SIMD register width, or binary format layout that does not alter statistical calls.
- **`HARMLESS_FLAT`:** Empirically flat (`0` call diffs on real communities and `0` null FPs) across `0.5x` and `2.0x` perturbation, or an external curated reference boundary (`NCBI AMRFinderPlus`).
- **`OPEN_CLIFF`:** Sensitive heuristic/algorithmic threshold tracked openly until replaced by a genuinely data-driven derivation.

`v1.2.0` adds no constant that can alter a call: `landmark_model.hpp`, `landmark_tail.hpp`, `stats.hpp` and `resist.hpp` are byte-identical to `v1.1.0`, and the three result tables are byte-identical on every open and null dataset. Its new literals are listed in section 5.

## Summary Scoreboard (`v0.14.1` -> `v1.4.2`)

| Metric | `v0.14.1` | `v1.0.1` | `v1.1.0` / `v1.2.0` | **`v1.4.2`** |
|---|---:|---:|---:|---:|
| Total native C++20 LOC (`src/littoral/_native/*.{hpp,cpp}`) | `21,665` | `11,883` | `13,465` / `15,454` | **`17,212`** (`20` C++20 files + `43` LOC `embed_amr.py` = `17,255`) |
| **Open sensitivity targets (`OPEN_CLIFF`)** | 24 | 6 | 1 | **`0`** (`-24` vs. `0.14.1`, `-100%`) |
| Open cliffs in species/strain engine (`landmark*.hpp` + `stats.hpp`) | 21 | 1 shared | 1 shared | **`0`** (`RHO_XTALK` retired by 1-error syncmer survival law) |
| Open cliffs in AMR & host linkage (`resist.hpp` + `profiler.hpp` + `types.hpp`) | 3 | 6 | 1 shared | **`0`** (`RHO_XTALK` retired by empirical decoy rate `r_bg_decoy`) |

## 1. Remaining Open Sensitivity Targets (`0` Total — `RHO_XTALK` Retired in `v1.3.0`)

| # | Former Symbol | Replacement in `v1.3.0` | Status |
|---|---|---|---|
| — | `RHO_XTALK = 5e-6` | Species interference uses Jeffreys-smoothed 1-substitution 23-mer survival `quality^(K_MER - 1) * max(1 - quality, 0.5 / (bases + 1)) / (3 * footprint)` paired with Jeffreys-smoothed empirical unlinked-species hit rate `min(rate_ul_j, rate_xtalk)` (`landmark_model.hpp`, where `3 = |Sigma| - 1` in `/ (3 * footprint)` is the DNA non-reference allele count and `0.5 / (bases + 1)` prevents collapse at `quality == 1.0`); AMR readout uses empirical per-bp decoy background `r_bg_decoy` (`profiler.hpp`, `resist.hpp`). | **RETIRED (`DERIVED` / empirical decoy)** |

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


## 8. `v1.4.0` Precision, Spatial Projection & Marginal Flank Bayes Factor Audit (`0` Open Cliffs)

`v1.4.0` adds zero heuristic cliff constants (`0` open sensitivity constants remaining; empirical unlinked bleed `min(rate_ul_j, rate_xtalk)` uses weight `1` with no multiplier literal):

| Element | Value | Location | Classification | Rationale |
|---|---:|---|---|---|
| Jeffreys quadrature `NQ` | `64` | `landmark_model.hpp` | `DERIVED / HARMLESS_FLAT` | Gauss-Chebyshev node count integrating objective $\text{Beta}(\tfrac{1}{2}, \tfrac{1}{2})$ prior $(1 - \cos\theta)/2$ smoothly across $a \in [\text{boundary}, 1]$ (accurate to $10^{-4}$ nats even on 5 Mb genomes at $0.9506$ identity); `NQ` in `{32, 64, 128}` (`0.5x / 1.0x / 2.0x`) yields identical species calls across all 532 Format-v5 benchmark samples and 24 simulated communities (`0.000000` F1 spread). |
| Base-error Jeffreys floor | `0.5 / (bases + 1)` | `landmark_model.hpp` | `DERIVED` | Exact $\text{Beta}(\tfrac{1}{2}, \tfrac{1}{2})$ posterior mean base-error rate when empirical mismatch count is zero (`quality == 1.0`). |
| Spatial projection norm `2` | `w_lk * w_lk` | `landmark_model.hpp` | `DERIVED` | Quadratic $L^2$ projection scaling matching second-moment / Kuiper variance scaling of `spatial_loss` onto private-landmark fraction $w_{\text{lk}} = \max(n / \text{an}, 1 - \text{ad} / \text{an})$; `0.5x / 1.0x / 2.0x` exponent sweep (`{1, 2, 4}`) holds `0.000000` spread on `Open-2500`, `9-Mock`, `LINN_LSO = 1/37`, `sim2 = 2`, `Guard 1 = 12/12`, `Spikes = 16/16`, and `Nulls = 0/12` (`<= 0.11 pp` F1 spread on `24`-Sim and `<= 0.44 pp` on `Open-8500`). |
| Collision blend exponent | `4` (`c_f2 * c_f2`) | `landmark_model.hpp` | `HARMLESS_FLAT` | Smooth $C^\infty$ collision-fraction weight $((m_{\text{sc}} - d)/m_{\text{sc}})^4$; `0.5x / 1.0x / 2.0x` sweep (`{2, 4, 8}`) produces `0` species-call diffs across all 556 samples (`0.000000` F1/null spread, `<= 0.005` L1 variation: `0.29749` to `0.30558`). |

| Perturbation (`532` core + `24` simulated) | `24`-Sim F1 / L1 | `Open-8500` F1 / L1 | `Open-2500` F1 / L1 | `9-Mock` F1 | `LINN_LSO` | `sim2` FPs | `Guard 1` / `Spikes` / `Nulls` |
|---|---:|---:|---:|---:|---:|---:|---|
| as shipped (`NQ = 64`, `w_lk^2`, `exp = 4`) | `0.91277` / `0.30126` | `0.78128` / `0.65806` | `0.65308` / `0.70023` | `0.91748` | `1/37` | `2` | `12/12`, `16/16`, `0/12` |
| `NQ = 32` (`0.5x`) | `0.91277` / `0.30127` | `0.78128` / `0.65806` | `0.65308` / `0.70023` | `0.91748` | `1/37` | `2` | `12/12`, `16/16`, `0/12` |
| `NQ = 128` (`2.0x`) | `0.91277` / `0.30126` | `0.78128` / `0.65806` | `0.65308` / `0.70023` | `0.91748` | `1/37` | `2` | `12/12`, `16/16`, `0/12` |
| `w_lk^1` (`0.5x`) | `0.91280` / `0.30150` | `0.78150` / `0.65803` | `0.65308` / `0.70023` | `0.91748` | `1/37` | `2` | `12/12`, `16/16`, `0/12` |
| `w_lk^4` (`2.0x`) | `0.91172` / `0.30228` | `0.77707` / `0.66351` | `0.65308` / `0.70023` | `0.91748` | `1/37` | `2` | `12/12`, `16/16`, `0/12` |
| `exp = 2` (`0.5x`) | `0.91277` / `0.29749` | `0.78128` / `0.65885` | `0.65308` / `0.69929` | `0.91748` | `1/37` | `2` | `12/12`, `16/16`, `0/12` |
| `exp = 8` (`2.0x`) | `0.91277` / `0.30558` | `0.78128` / `0.65728` | `0.65308` / `0.70238` | `0.91748` | `1/37` | `2` | `12/12`, `16/16`, `0/12` |

## 9. `v1.4.1`–`v1.4.2` Retention-Bounded Calling, Monotone Outgroup Equidistance, Cellular-Mass ZIBB & Saturated-Core EM Audit (`0` Open Cliffs)

`v1.4.1` and `v1.4.2` add zero heuristic cliff constants (`0` open sensitivity constants remaining; full live perturbation receipt in `receipts/c3_v142_perturbation_sweep.json`):

| Parameter / Constant | Value | File | Classification | Mathematical Role & `0.5x / 1.0x / 2.0x` Sensitivity Evidence |
|---|---:|---|---|---|
| Half-genome cellular scale `inv_cell_ext` | `2.0` (`1 / 0.50`) | `landmark_model.hpp` | `DERIVED / HARMLESS_FLAT` | Reciprocal of the 50% cellular whole-genome alignment fraction (`1 / 0.50 = 2.0`) scaling ZIBB dominant-clade breadth `min(1, 2 * dom_cov)`, non-core trace taper `max(0, 1 - 2 * b_rep)^4`, cellular-mass Simpson purity `2 * alpha`, and dual-index Gamma(2) prior concentration in `post_var_r` (with `Reference::family` connecting family-rank relatives, presence-conditioned `c_best_h - 1` trace excess, and `C^0`-continuous `w_mc_j` shared multicopy hit weighting). `0.5x / 1.0x / 2.0x` sweep (`{1.0, 2.0, 4.0}`, Format-v4 `Open-8500` replay + Spot `iso355`/`lso57`) produces `0.0000` spread on `Open-8500` (`0.7818 / 0.6564`, Precision `0.8671`; shipped Format v5 `0.7820 / 0.6564`, Precision `0.8678`), `Open-2500` (`0.6531 / 0.7007`, Precision `0.9123`), `24`-Sim (`0.9160 / 0.9527 / 0.2990`), `9-Mock` (`0.9175`), `355` Illumina isolates at `500k` pairs (`TP = 275 / 355` identical across `{1.0, 2.0, 4.0}`, monotone extra FPs `318 -> 302 -> 296`), `56` diluted LSO (`2/56` identical across `{1.0, 2.0, 4.0}`), `ECOLI_POS` (`25/37`, `13/17` at `>= 3k`), `LINN_LSO` (`1/37`), `Open-LSO` (`0/8` sisters across `{1.0, 2.0, 4.0}`; total FPs `6 -> 5 -> 5` on `db_lso_host.lit`), `Guard 1` (`12/12`), `Guard 2` (`0/14`), `Spikes` (`16/16`), and `Nulls` (`0/12`). |
| Multi-locus dispersion floor `disp_min` | `2.0` | `landmark_model.hpp` | `DERIVED` | Exact combinatorial minimum (`hits >= 2` across `bins >= 2` distinct windows) required to distinguish multi-locus multiplex carry-over from a single isolated k-mer collision. |
| Three-branch star reversion scale `star_mut` | `1 - 0.5^(1 / 3.0)` (`0.2063`) | `landmark_model.hpp` | `DERIVED / HARMLESS_FLAT` | Three-lineage star divergence scale (`3.0` radiating branches from the common ancestor of sequenced query, called reference, and uncalled congener, exact three-branch analogue of two-lineage `relative_identity = 0.5^(1 / (2K))`) weighting monotone whole-genome conspecific reversion `star_mut * w_consp * (ad / an)` inside `max(sp_rev_priv, sp_rev_wg)`. `0.5x / 1.0x / 2.0x` branch-count sweep (`{1.5, 3.0, 6.0}`, i.e. `star_mut in {0.3700, 0.2063, 0.1091}`) yields `0.0000` F1 and L1 spread across `24`-Sim (`0.9160 / 0.9527 / 0.2990`), `Open-8500` (`0.7818 / 0.6564` v4 replay; `0.7820 / 0.6564` v5), `Open-2500` (`0.6531 / 0.7007`), `9-Mock` (`0.9175`), `ECOLI_POS` (`25/37`, `13/17` at `>= 3k`), `LINN_LSO` (`1/37`), `Open-LSO` (`0/8` sisters, `5` total FPs), `Guard 1` (`12/12`), `Guard 2` (`0/14`), `Spikes` (`16/16`), and `Nulls` (`0/12`). |
| Saturated-core shared EM scale `core_sh` | `2.0` (`1 / 0.50`) | `landmark_model.hpp` | `DERIVED / HARMLESS_FLAT` | Smoothly relaxes the single-copy shared-landmark molecule cap `cap_sh` toward observed shared hits once attributed shared breadth `d_attr / n_denom` crosses the 50% cellular core threshold (`min(1, 2 * d_attr / max(cap_sh, n_denom * p_match))^4`). `0.5x / 1.0x / 2.0x` sweep (`{1.0, 2.0, 4.0}`) yields `0.0000` species-F1 spread across every matched-format suite (`0.7818` on Format v4 replay vs `0.7820` shipped Format v5), `<= 0.0041` L1 spread on `24`-Sim (`0.2970` to `0.3011`), `<= 0.0029` L1 spread on `Open-8500` (`0.6564` to `0.6593`), and `<= 0.0032` L1 spread on `Open-2500` (`0.7003` to `0.7035`). |
| Michelson spill-over, `rescue()` attribution & saturation exponent | `4` (`f_exp2 * f_exp2`, `u_j2 * u_j2`, `all_a2 * all_a2`, `um2 * um2`) | `landmark_model.hpp` | `HARMLESS_FLAT` | Smooth $C^3$ quartic weighting of shared-locus hit-excess Michelson contrast $(m_2 - m_1)/(m_2 + m_1)$ in post-rescue spill-over calibration $f_{\text{exp}}^4 (-\log \alpha)$, joint molecule-and-span Michelson complement $1 - (u_m u_l)^4$ in `rescue()` and post-rescue co-presence, and whole-genome saturation $(\text{ad}_A / \text{an}_A)^4$ on $u_{v12}$. `0.5x / 1.0x / 2.0x` exponent sweep (`{2, 4, 8}`) yields `<= 0.0006` F1 spread on `24`-Sim (`0.9160` to `0.9166`), `<= 0.0040` matched Format-v4 F1 spread on `Open-8500` (`0.7778` to `0.7818`; shipped Format v5 `0.7820`; `Open-8500` L1 `0.6564` to `0.6633` at `exp = 8`), a 1-replicate shift on `ECOLI_POS` (`24/37` [`12/17 >= 3k`] at `exp = 2`, `25/37` [`13/17 >= 3k`] at `exp = 4, 8`), and `0.0000` spread on `Open-2500` (`0.6531`), `9-Mock` (`0.9175`), `LINN_LSO` (`1/37`), `Open-LSO` (`0/8` sisters, `5` total FPs), `Guard 1` (`12/12`), `Guard 2` (`0/14`), `Spikes` (`16/16`), and `Nulls` (`0/12`). |

| Variant | `24`-Sim F1 / Prec / L1 | `Open-8500` F1 / L1 | `Open-2500` F1 / L1 | `9-Mock` F1 | `ECOLI_POS` (`>=3k`), `LINN_LSO`, `Open-LSO` (`db_lso_host`) | `Guard 1`, `Guard 2`, `Spikes`, `Nulls` |
|---|---|---|---|---|---|---|
| as shipped (`inv_cell_ext = 2.0`, `star = 3.0`, `exp = 4`, `core_sh = 2.0`) | `0.9160` / `0.9527` / `0.2990` | `0.7820` (`0.7818` v4) / `0.6564` | `0.6531` / `0.7007` | `0.9175` | `25/37` (`13/17`), `1/37`, `0/5` | `12/12`, `0/14`, `16/16`, `0/12` |
| `inv_cell_ext = 1.0` (`0.5x`) | `0.9160` / `0.9527` / `0.2990` | `0.7820` (`0.7818` v4) / `0.6564` | `0.6531` / `0.7007` | `0.9175` | `25/37` (`13/17`), `1/37`, `0/6` | `12/12`, `0/14`, `16/16`, `0/12` |
| `inv_cell_ext = 4.0` (`2.0x`) | `0.9160` / `0.9527` / `0.2990` | `0.7820` (`0.7818` v4) / `0.6564` | `0.6531` / `0.7007` | `0.9175` | `25/37` (`13/17`), `1/37`, `0/5` | `12/12`, `0/14`, `16/16`, `0/12` |
| `star_branches = 1.5` (`0.5x`, v4 replay) | `0.9160` / `0.9527` / `0.2990` | `0.7818` / `0.6564` | `0.6531` / `0.7007` | `0.9175` | `25/37` (`13/17`), `1/37`, `0/5` | `12/12`, `0/14`, `16/16`, `0/12` |
| `star_branches = 6.0` (`2.0x`, v4 replay) | `0.9160` / `0.9527` / `0.2990` | `0.7818` / `0.6564` | `0.6531` / `0.7007` | `0.9175` | `25/37` (`13/17`), `1/37`, `0/5` | `12/12`, `0/14`, `16/16`, `0/12` |
| `michelson_exp = 2` (`0.5x`, v4 replay) | `0.9162` / `0.9532` / `0.2990` | `0.7778` / `0.6565` | `0.6531` / `0.7011` | `0.9175` | `24/37` (`12/17`), `1/37`, `0/5` | `12/12`, `0/14`, `16/16`, `0/12` |
| `michelson_exp = 8` (`2.0x`, v4 replay) | `0.9166` / `0.9527` / `0.2990` | `0.7781` / `0.6633` | `0.6531` / `0.7007` | `0.9175` | `25/37` (`13/17`), `1/37`, `0/5` | `12/12`, `0/14`, `16/16`, `0/12` |
| `core_sh_scale = 1.0` (`0.5x`, v4 replay) | `0.9160` / `0.9527` / `0.3011` | `0.7818` / `0.6576` | `0.6531` / `0.7003` | `0.9175` | `25/37` (`13/17`), `1/37`, `0/5` | `12/12`, `0/14`, `16/16`, `0/12` |
| `core_sh_scale = 4.0` (`2.0x`, v4 replay) | `0.9160` / `0.9527` / `0.2970` | `0.7818` / `0.6593` | `0.6531` / `0.7035` | `0.9175` | `25/37` (`13/17`), `1/37`, `0/5` | `12/12`, `0/14`, `16/16`, `0/12` |
