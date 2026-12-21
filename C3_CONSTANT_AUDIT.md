# LITTORAL v0.4.0 — C3 Constant-Cliff Audit

Audited `src/` tree `fbf5f0b6c609d2b66d2b1c71d9c50629e0d5cdc7` (Linux x86_64 GCC/zlib binary `36e5f1f407529a8b7e6d0afcea92c11c4622b9bb60423bfcad23409ccdfea5ca`; local GCC/zlib-ng binary `cd09713dfc04ac6886d8f0d55a18d7dc0a222d4b6ebfaca3371a04c81557c095`). Every non-infrastructure numeric constant across `src/littoral/_native/` (AST/regex census: 5,780 C++ and 169 Python literal occurrences across `src/`; see `benchmarks/numbers.json`) was swept at `0.5x` and `2x` on the 16-input paired mock, clinical-spike, trap, AMR, and LSO corpus (rebuilding `.lit` indexes for build-time constants).

**Summary (35 swept constants — exact 1-to-1 parity with the open constant-cliff list):**
- **17 open `CLIFF/HEURISTIC` rows** (down from 18 in v0.3.2): `MIN_UNIFORMITY_RAW = 0.10` was eliminated completely (removing the raw-read PCR-duplication paradox that dropped VZV 3050294 in `SRR8580949`); `SIGMA_HOST_BIO = 0.001` moved from 0 to 1 flip after removing `k = 2` DL variance inflation and is tracked honestly as open.
- **2 accepted declared operating-point levels (user-configurable via CLI in v0.4.0):** `ALPHA_FDR = 0.01` (`--alpha`, `1` flip at `0.5x/2x`) and `ALPHA_RANK = 0.05` (`--alpha-rank`, replacing fixed `ANI_Z_95`, `16` flips at `0.5x/2x`; note `estimate_ani_jack` still uses fixed 15-df Student-t quantile `T_95_15 = 1.753050355692555` at `stats.hpp:1015` — see unswept note below — dynamic `inv_t_sf(alpha_rank, 15)` queued for `v0.4.1`). Both former hardcoded normal-quantile literals (`Z_99` in `stats.hpp` and `Z_99_HOST_GATE` in `profiler.hpp`) are now eliminated and computed dynamically via safeguarded Newton `inv_norm_sf(alpha)` (and Bonferroni `inv_norm_sf(alpha / max(1, n_ub))` for the host-vs-`theta_ub` test). *(Note: on clinical runs outside the 16-input mock corpus, `inv_norm_sf(alpha / max(1, n_ub))` also gates host retention on `patmg` and `Gu ONT SRR12458774` when `alpha` varies.)*
- **3 domain taxonomic rank cutoffs:** `SPECIES_ANI_CUTOFF = 0.95` (`89` flips — defines the microbiological species boundary), `GENUS_ANI_CUTOFF = 0.86` (`0`), `FAMILY_ANI_CUTOFF = 0.78` (`0`).
- **13 `HARMLESS_FLAT` rows** (including the new `TOL_NATS = 1e-3` nats-scaled EM stopping certificate: `0/0/0/0` flips at `5e-4 / 2e-3`!).

**Eliminated since v0.3.1 / v0.3.2:** `DISCORDANT_UNPAIRED_OOA_WEIGHT` (v0.3.2, exact 50/50 Strong–Markov), `MIN_UNIFORMITY_RAW` (v0.4.0, redundant raw-read occupancy floor), `Z_99` & `Z_99_HOST_GATE` (v0.4.0, replaced by dynamic `inv_norm_sf(alpha)`), and `SQP_MAX_ACTIVE = 4096` / `na > 512` (v0.4.0, replaced by exact per-iteration flop-cost comparison between dense Cholesky and matrix-free PCG).

| Constant | File | Rebuild | 0.5x sp | 0.5x AMR | 2x sp | 2x AMR | Total flips | Class |
|---|---|---|---:|---:|---:|---:|---:|---|
| `MIN_LOG10_BF` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-12` | `+0/-0` | 12 | CLIFF/HEURISTIC |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-12` | `+0/-0` | 12 | CLIFF/HEURISTIC |
| `MAX_FRAG_CANDS` | `types.hpp` | no | `+0/-0` | `+1/-1` | `+0/-1` | `+2/-0` | 5 | CLIFF/HEURISTIC |
| `MIN_OBS_BINS` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-5` | `+0/-0` | 5 | CLIFF/HEURISTIC |
| `MIN_UNIQUE_READS` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-5` | `+0/-0` | 5 | CLIFF/HEURISTIC |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | no | `+5/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 5 | CLIFF/HEURISTIC |
| `AMR_MIN_COV_FRAC` | `types.hpp` | no | `+0/-0` | `+1/-0` | `+0/-0` | `+0/-2` | 3 | CLIFF/HEURISTIC |
| `MAX_SPECIES_PER_KEY` | `types.hpp` | yes | `+2/-1` | `+0/-0` | `+0/-0` | `+0/-0` | 3 | CLIFF/HEURISTIC |
| `AMR_MIN_ANI` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-2` | 2 | CLIFF/HEURISTIC |
| `BLEED_QD_CUTOFF` | `profiler.hpp` | no | `+1/-0` | `+0/-0` | `+0/-1` | `+0/-0` | 2 | CLIFF/HEURISTIC |
| `MAX_AMR_POSTINGS` | `types.hpp` | yes | `+0/-0` | `+1/-1` | `+0/-0` | `+0/-0` | 2 | CLIFF/HEURISTIC |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-2` | `+0/-0` | 2 | CLIFF/HEURISTIC |
| `CHAIN_MAX_GAP` | `types.hpp` | no | `+0/-1` | `+0/-0` | `+0/-0` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `DTP_MIN_BULK_BINS` | `stats.hpp` | no | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `MAX_OCC_PER_GENOME` | `types.hpp` | yes | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `PE_MAX_INSERT` | `types.hpp` | no | `+1/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `SIGMA_HOST_BIO` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `ALPHA_RANK` | `types.hpp` | no | `+0/-7` | `+0/-0` | `+8/-1` | `+0/-0` | 16 | DECLARED_LEVEL (CLI) |
| `ALPHA_FDR` | `types.hpp` | no | `+1/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 1 | DECLARED_LEVEL (CLI) |
| `SPECIES_ANI_CUTOFF` | `types.hpp` | no | `+40/-0` | `+0/-0` | `+0/-49` | `+0/-0` | 89 | DOMAIN_CUTOFF |
| `FAMILY_ANI_CUTOFF` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | DOMAIN_CUTOFF |
| `GENUS_ANI_CUTOFF` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | DOMAIN_CUTOFF |
| `AMR_MIN_DEPTH` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `AMR_MIN_READS` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `BEST_QDLL_CUTOFF` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `CHAIN_BASE_INDEL` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `CHAIN_LOOKBACK` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `MAX_OCC_PER_AMR` | `types.hpp` | yes | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `MAX_TOTAL_POSTINGS` | `types.hpp` | yes | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `SIG_DIV_HALF` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `STRAIN_BLEED_CAP` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `TOL_NATS` | `stats.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `UNVERIFIED_Q_FLOOR_G` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `UNVERIFIED_Q_FLOOR_OUT` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `Z99_EXP_CAP` | `stats.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |

*(Unswept auxiliary internal literals: `0.5` in `sig_div` prior variance, `4096` per-read host OOA cap, `trig_h[16]` trigger mask, `2.001` truncated-Binomial boundary guard, host-gate LLR/binomial constants `-11.5129`, `-6.9078`, `0.05`, `5.0`, `0.002`, `2.0`, `TARGET_STRIPE_BYTES = 192 MiB`, `stream` 1 MiB read-once chunk size, `auto` `RAM/2` mode-selection rule, `T_95_15 = 1.753050355692555` (`stats.hpp:1015`, fixed one-sided 5% 15-df Student-t quantile on the 16-block jackknife CI; not yet scaled by `--alpha-rank`, flips 1 call in `test_v031_regressions` when perturbed), and internal EM solver iteration/parallelism constants (`5` warm steps, `64` projected-gradient warm steps, Armijo `1e-4`, `64` violator batch, `1e-12` initial ridge, `32768/2048` and `256/64` OpenMP chunk thresholds — these cannot move a certified optimum beyond `tol_nats = 1e-3` nats). Note: `v0.4.0` removes `C2-1` striped-mmap lookup and replaces hardcoded solver counts with exact dense-vs-sparse flop-cost routing.)*
