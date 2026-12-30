# LITTORAL v1.2.0 Constant-Sensitivity Audit (`src/littoral/_native/`)

This audit inventories every compile-time `constexpr` and algorithmic numeric literal remaining across all `21` native source files (`15,497` total lines: `20` C++20 `.hpp/.cpp` files = `15,454` LOC + `embed_amr.py` = `43` LOC) in `src/littoral/_native/` (through `v1.2.0`).

Every non-infrastructure constant is classified via AST inspection and live `0.5x / 2.0x` empirical perturbation sweeps on real 16-vCPU cloud metagenomic benchmarks (`DB_8522 + CHM13`, `DB_2506 + 8,342 NCBI AMR`, `Open-AMR`, `9` vetted Zymo/D6331 mocks, `cami2_marine_sr_s0`, `ctrl:hg001_100k`, `ctrl:rand_2m`):

- **`DERIVED`:** Fixed by DNA alphabet (`|Sigma| = 4`), RFC 1951 DEFLATE / bit-width packing, exact statistical/asymptotic theory (Karlin-Altschul extreme-value alignment, Jukes-Cantor 61-codon amino-acid conservation, Przyborowski-Wilenski Two-Poisson conditional binomial FWER, Negative-Binomial single-vs-multi-host marginal posterior, Kuiper Brownian bridge, Stirling/Bernoulli Beta-Binomial tail, HyperLogLog), or user CLI defaults (`--alpha`, `--alpha-rank`, biological species/genus/family ANI definitions).
- **`INFRA/TILE`:** Memory/buffer/shard/chunk/tile sizing, SIMD register width, or binary format layout that does not alter statistical calls.
- **`HARMLESS_FLAT`:** Empirically flat (`0` call diffs on real communities and `0` null FPs) across `0.5x` and `2.0x` perturbation, or an external curated reference boundary (`NCBI AMRFinderPlus`).
- **`OPEN_CLIFF`:** Sensitive heuristic/algorithmic threshold tracked openly until replaced by a genuinely data-driven derivation.

`v1.2.0` adds no constant that can alter a call: `landmark_model.hpp`, `landmark_tail.hpp`, `stats.hpp` and `resist.hpp` are byte-identical to `v1.1.0`, and the three result tables are byte-identical on every open and null dataset. Its new literals are listed in section 5.

## Summary Scoreboard (`v0.14.1` -> `v1.1.0`)

| Metric | `v0.14.1` | `v1.0.0` | `v1.0.1` | **`v1.1.0`** |
|---|---:|---:|---:|---:|
| Total native C++20 LOC (`src/littoral/_native/*.{hpp,cpp}`) | `21,665` | `11,804` | `11,883` | **`13,465`** (`-8,200` vs. `0.14.1`) |
| **Open sensitivity targets (`OPEN_CLIFF`)** | 24 | 6 | 6 | **`1`** (`-5` vs. `1.0.1`, `-23` vs. `0.14.1`, `-95.8%`) |
| Open cliffs in species/strain engine (`landmark*.hpp` + `stats.hpp`) | 21 | 0 | 1 shared | **`1` shared** (`RHO_XTALK`; `0` in strain deconvolution) |
| Open cliffs in AMR & host linkage (`resist.hpp` + `profiler.hpp` + `types.hpp`) | 3 | 6 | 6 | **`1` shared** (`RHO_XTALK`; `5` retired by derived laws) |

## 1. Remaining Open Sensitivity Target (`1` Total — Shared Cross-Talk Prior)

| # | File | Symbol / Value | Role | Evidence & Honest Tracking Status |
|---|---|---|---|---|
| 1 | `types.hpp` / `landmark_model.hpp` / `resist.hpp` / `profiler.hpp` | `RHO_XTALK = 5e-6` | Shared per-molecule index-hopping cross-talk ceiling for species interference (`rate_xtalk`) and AMR per-bp cross-talk (`mu_g`) | **OPEN_CLIFF** (retained honestly rather than disguised as an alphabet formula; `9-Mock` and `cami2_marine_sr_s0` `0.5x / 1x / 2x` sweep reported directly in `spot_v110_moltbook.json`) |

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

The native engine is now `15,454` lines of C++20 in `20` files. None of these values affects a result; each changes only speed, memory or the bytes of a file format.

- `parallel_gzip.hpp`: `256 KiB` intervals, `512 KiB` lookahead (doubled once for a block that outruns it) and `8 Mi` output symbols per interval (`INFRA/IO`; anything that does not fit goes to the ordinary reader). `ReadPass`: at most `threads / (2 x files)` intervals in flight, or half as many and at most eight when streaming, never fewer than three; at most 32 joining threads when streaming one sample (`INFRA/SCHED`).
- `landmark_query.hpp`: byte budgets of private accumulators and shared pages (`INFRA/MEMORY`; totals are integer sums, equal for any budget).
- `read_output.hpp`: `256 KiB` compression blocks at DEFLATE level 1 (`INFRA/IO`).
- `panel_input.hpp`: synthetic taxids in `[2^52, 2^53)`, the largest range exact in a double (`DERIVED/FORMAT`).
- `taxonomy_report.hpp`: Kraken, MetaPhlAn and CAMI column formats (`DERIVED/FORMAT`).
- `_pbx.py`: expansion limits `1032` (RFC 1951) and `32768` (RFC 8878) (`DERIVED/FORMAT`).
