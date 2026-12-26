# LITTORAL v0.14.0 — Adversarial Constant-Cliff Audit (`C3`)

In `0.14.0`, **5** open sensitivity constants (`C_TILT_MULT`, `AMR_XTALK_SHARE`, `AMR_MIN_COV_FRAC`, `AMR_MIN_ANI`, and the `+-1 K_MER` AMR mate-projection clamp) plus **7** flat legacy AMR constants (`AMR_MIN_DEPTH`, `AMR_MIN_READS`, `AMR_DEDUP_SLOTS`, `AMR_LRT_GRID`, `AMR_BRIDGE_MAX_MISS`, `AMR_BRIDGE_MIN_CHROM_INS`, `AMR_INS_SD_FLOOR`) are genuinely retired with the removal of `spatial_ooa_jensen_dlogp` and the legacy `k=23` AMR pipeline, while all **5** named constants in the new `resist.hpp` consensus-first AMR readout (`WIN`, `MISMATCH`, `MIN_SCORE`, `ALPHA`, `DEFAULT_MIN_IDENT`) are swept at `0.5x / 2.0x` (`0` null AMR false positives across all `11/11` variants; `1` `INFRA/TILE` + `4` tracked openly as `OPEN_CLIFF`) -> **25 open cliffs of 88 audited constants** (net `-1` vs. `0.13.0`'s `26`, net `-3` vs. `0.12.0`'s `28`). See the `v0.14.0` sweep table at the bottom of this file.

### Historical `0.13.0` Summary

In `0.13.0`, **4** open sensitivity constants were retired (`AMR_BUBBLE_TOL`, `LOF_CAUCHY_DEADZONE`, `LOF_CAND_PRE_LBF`, `SIGMA_HOST_BIO`) and **3** named constants (`C_TILT_MULT`, `AMR_XTALK_SHARE`, `AMR_DEDUP_SLOTS`) were audited -> `26` open cliffs of `83` audited.

### Historical Baseline (`0.9.0`–`0.12.0`)

The main baseline sweep table below is carried over from the audited `0.9.0` single-binary sweep (`143ab22724db2c125e76dd09f635ef51be40daa8e6ad2482c4d7a595de9bd0f8`, Linux x86_64 GCC vendored `zlib-ng 2.3.3`), paired with the unified `0.12.0` single-binary sweep (exact release binary, unified `0.9005` 3-mock baseline) at the bottom of this file. In `0.12.0`, **4** open sensitivity constants are genuinely retired (`C08_INDEL_PCT`, `MAX_FRAG_CANDS`, `BLEED_QD_CUTOFF`, `DTP_MIN_BULK_BINS`), **2** newly introduced/updated constants (`RENEWAL_THIN_FACTOR`, `HOST_GUARD_MARGIN`) are audited openly as open cliffs, **`TAU2_0`** (`1 / d_act` = `0.167` at `d_act = 6`) remains tracked openly as an open cliff, and **2** previously flat outlier constants (`LOF_CAUCHY_DEADZONE`, `LOF_CAND_PRE_LBF`) are honestly promoted to open after live `2.0x` flips -> **28 open cliffs of 80 audited constants** (`28 OPEN_CLIFF`, `47 HARMLESS_FLAT`, `2 DECLARED_CLI_LEVEL`, `3 RANK_DEFINITION`). `CHAIN_MAX_GAP = 1000`, `C14_HOST_FAST_LOGP = -11.5129`, `LOF_LOO_MIN_LBF = ln(10)`, `TARGET_CAP = MAX_GENOME_BINS (4096)`, `TAU2_0 = 1 / d_act`, and `HOST_GUARD_MARGIN = host_p0 + alpha_fdr` all remain honestly tracked as open cliffs.

- **Open cliffs (`OPEN_CLIFF`):** **28** (`16` carried species/AMR-call cliffs after retiring `C08_INDEL_PCT`, `MAX_FRAG_CANDS`, `BLEED_QD_CUTOFF`, and `DTP_MIN_BULK_BINS`; `CHAIN_MAX_GAP` and `C14_HOST_FAST_LOGP` remain open + `1` AMR host-linkage ceiling `e_max_host = 0.10` + `1` AMR `+-1 K_MER = 23 bp` projection clamp width + `10` active `0.12.0` unified-sweep open cliffs [`RHO_XTALK`, `TARGET_CAP`, `ETA_0`, `NU_0`, `TAU2_0`, `LOF_LOO_MIN_LBF`, `LOF_CAUCHY_DEADZONE`, `LOF_CAND_PRE_LBF`, `RENEWAL_THIN_FACTOR`, `HOST_GUARD_MARGIN`]).
- **Harmless flat (`HARMLESS_FLAT`):** **47** (`36` carried from `0.9.0` + `8` coherent-PE outlier constants [`2` carried + `6` re-swept at `0.9005`] + `3` PE AMR bridging constants [`AMR_BRIDGE_MAX_MISS`, `AMR_BRIDGE_MIN_CHROM_INS`, `AMR_INS_SD_FLOOR`, `0` AMR flips]).
- **Declared CLI levels (`DECLARED_CLI_LEVEL`):** **2** (`ALPHA_FDR`, `ALPHA_RANK`).
- **Taxonomic rank definitions (`RANK_DEFINITION`):** **3** (`SPECIES_ANI_CUTOFF`, `GENUS_ANI_CUTOFF`, `FAMILY_ANI_CUTOFF`).
- **C++ literal census (`src/littoral/_native/`):** 284 distinct numeric literals (173 `constexpr`) scanned across C++ headers/sources (the unswept remainder being bit-packing shifts, format magic/header sizes, hash/CRC polynomials, and numerical convergence guards).

| Constant | File | Rebuild? | Low (`+sp/-sp/+amr/-amr`) | High (`+sp/-sp/+amr/-amr`) | Classification |
|---|---|---|---:|---:|---|
| `ALPHA_FDR` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-0/+0/-0` | **DECLARED_CLI_LEVEL** |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-18/+0/-0` | **OPEN_CLIFF** |
| `FAMILY_ANI_CUTOFF` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **RANK_DEFINITION** |
| `CHAIN_BASE_INDEL` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `AMR_MIN_DEPTH` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | no | `+5/-0/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `ALPHA_RANK` | `types.hpp` | no | `+0/-9/+0/-0` | `+9/-6/+0/-0` | **DECLARED_CLI_LEVEL** |
| `AMR_BUBBLE_TOL` | `profiler.hpp` | no | `+0/-0/+0/-1` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `UNVERIFIED_Q_FLOOR_G` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_OCC_PER_AMR` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C04_CORE_COLLAPSE_PCT` | `index_io.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C09_PE_MIN_OVERLAP` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C14_HOST_FAST_FRAC` | `profiler.hpp` | no | `+0/-4/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C15_HOST_SOFT_LOGP` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C24_LCA_GENUS_MAJ` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C33_ABUND_VAR_OFFSET` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MIN_LOG10_BF` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-10/+0/-0` | **OPEN_CLIFF** |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-3/+0/-0` | **OPEN_CLIFF** |
| `DTP_MIN_BULK_BINS` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-1/+0/-0` | **RETIRED_0.12.0** |
| `PE_MAX_INSERT` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `AMR_MIN_ANI` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-2` | **OPEN_CLIFF** |
| `BEST_QDLL_CUTOFF` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `INTRA_REPEAT_BIN_PAD` | `chainer.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `Z99_EXP_CAP` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_OCC_PER_GENOME` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_AMR_POSTINGS` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C07_LC_BASE_FRAC` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C11_CONC_PREF_FRAC` | `chainer.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C14_HOST_FAST_LOGP` | `profiler.hpp` | no | `+1/-3/+0/-0` | `+1/-0/+0/-0` | **OPEN_CLIFF** |
| `C17_UNVERIFIED_ERR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C25_STRAIN_FRAC_FLOOR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MIN_UNIQUE_READS` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-5/+0/-0` | **OPEN_CLIFF** |
| `SPECIES_ANI_CUTOFF` | `types.hpp` | no | `+41/-0/+0/-0` | `+0/-52/+0/-0` | **RANK_DEFINITION** |
| `CHAIN_LOOKBACK` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_FRAG_CANDS` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-2/+0/-0` | **RETIRED_0.12.0** |
| `AMR_MIN_READS` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `SIG_DIV_HALF` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `INTRA_REPEAT_FRAC` | `chainer.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `SIGMA_HOST_BIO` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-1/+0/-0` | **OPEN_CLIFF** |
| `MAX_TOTAL_POSTINGS` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `OCC_NB_ARC_FRAC` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C07_LC_SIMPSON` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C11_DISCORD_PENALTY` | `chainer.hpp` | no | `+1/-0/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C15_HOST_SOFT_P` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C19_BG_FLOOR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C30_TRUNC_BINOM_E` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MIN_OBS_BINS` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-6/+0/-0` | **OPEN_CLIFF** |
| `GENUS_ANI_CUTOFF` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **RANK_DEFINITION** |
| `CHAIN_MAX_GAP` | `types.hpp` | no | `+0/-3/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `AMR_MIN_COV_FRAC` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+1/-3` | **OPEN_CLIFF** |
| `BLEED_QD_CUTOFF` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-1/+0/-0` | **RETIRED_0.12.0** |
| `TOL_NATS` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `AMR_LRT_GRID` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `UNVERIFIED_Q_FLOOR_OUT` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_SPECIES_PER_KEY` | `types.hpp` | yes | `+2/-1/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C01_SMALL_GENOME_BP` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C08_INDEL_PCT` | `chainer.hpp` | no | `+0/-1/+0/-0` | `+0/-0/+0/-0` | **RETIRED_0.12.0** |
| `C12_MAX_DLL_KEEP` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C15_HOST_SOFT_LLR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C23_EFF_BIN_FLOOR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C32_OOA_TRIAL_CAP` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `e_max_host` (`1 - AMR_MIN_ANI`, standalone host-linkage sweep) | `profiler.hpp` | no | `D6300 bb2500 -13 (35 vs 48), core305 -12 (51 vs 63)` (`0.05`) | `D6300 bb2500 +13 (61 vs 48), core305 +13 (76 vs 63)` (`0.20`) | **OPEN_CLIFF** |


## v0.10.0 Coherent Paired-End Outlier Constant Perturbation Sweep (`stats.hpp`)

Empirical `0.5x` / `2.0x` single-constant perturbation sweep on 3 real multi-platform vetted mocks (baseline: `ERR11422908` F1 = `0.8000` [2 FP, 2 FN], `SRR12829161` F1 = `0.9524` [1 FP, 0 FN], `SRR32629729` F1 = `0.7647` [4 FP, 4 FN]):

| Constant | Default | `0.5x` (`ERR11422908` / `SRR12829161` / `SRR32629729`) | `2.0x` (`ERR11422908` / `SRR12829161` / `SRR32629729`) | Classification |
|---|---:|---|---|---|
| `LOF_ANCHOR_MIN_SHARE` *(retired in 0.11.0)* | `0.005` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.6957 (-10.4 pp)` / `0.9524` / `0.7647` | **RETIRED_0.11.0** |
| `ETA_0` | `0.03` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.6667 (-13.3 pp)` / `0.9524` / `0.7647` | **SUPERSEDED_0.11.0** |
| `NU_0` | `4.0` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.8000 (0.0 pp)` / `0.9524` / `0.7647` | **SUPERSEDED_0.11.0** |
| `LOF_LOO_MIN_LBF` | `ln(10)` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.8000 (0.0 pp)` / `0.9524` / `0.7647` | **SUPERSEDED_0.11.0** |
| `LOF_ANCHOR_MIN_FRAGS` | `256` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_STRATUM_MIN_RECS` | `64` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **SUPERSEDED_0.12.0** |
| `LOF_CAND_MIN_FRAGS` | `16` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **SUPERSEDED_0.12.0** |
| `LOF_CAND_SHARE_MULT` | `1.0` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_CAND_PRE_LBF` | `0.5` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **SUPERSEDED_0.12.0** |
| `TAU2_0` *(re-swept in 0.11.0 below)* | `0.35` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **SUPERSEDED_0.11.0** |

## v0.10.0 AMR Mate-Projection Clamp Width (`profiler.hpp`)

Sensitivity sweep of the `+-1 K_MER` (`23 bp`) overhang clamp width in `project_amr_mate_bins` and `clamp_iv` across simulated NCBI AMR families (150 bp paired-end, 10x depth):

| Clamp width | 8% divergence, 10x recall | 60% truncated partial called | Classification |
|---|---:|---:|---|
| `0 bp` (`0x`) | `0.153` | `1.0%` | — |
| `11 bp` (`0.5x K_MER`) | `0.217` | `5.7%` | — |
| `23 bp` (`1.0x K_MER`, shipped) | `0.360` | `8.0%` | **OPEN_CLIFF** |
| `46 bp` (`2.0x K_MER`) | `0.597` | `27.0%` | — |

## v0.11.0 Unified Single-Binary Constant Sweep (`stats.hpp`, `profiler.hpp`)

All 14 `v0.11.0` new/modified/outlier/AMR-bridging constants were swept on the **exact shipped `v0.11.0` binary** (`0.5x / 1.0x / 2.0x`) against the unified canonical 3-mock baseline (`ERR11422908 = 0.8421`, `SRR12829161 = 0.9524`, `SRR32629729 = 0.8125`, mean `0.8690`) and the 4 real CDC/FDA Open-AMR isolates (`0` stitched baselines; the three carried `0.10.0` flat outlier constants `LOF_CAND_MIN_FRAGS`, `LOF_STRATUM_MIN_RECS`, and `LOF_CAND_PRE_LBF` were also verified `0.0000` flat at `0.8690` on `0.11.0`).

- **Retired:** `LOF_ANCHOR_MIN_SHARE = 0.005` (`0.5%` hard share cutoff retired by continuous Shannon-entropy weights `p_half = ETA_0 * exp(-H)`).
- **Structural / algorithmic constants (non-cliff):** `MIC_HLL_P = 14` (`16,384` `uint8_t` registers = `16 KB` global HyperLogLog, Flajolet 2007 asymptotic `alpha_m = 0.7213 / (1 + 1.079 / m)`), `1e-6` zero-variance constant-Phred floor (`stats.hpp`), `MAX_QDLL` / `w_post` exponent `2` / `2.0 * W_SYN` / `max(0.5, 1 - om_s)` (`0.0000` flat on 46 official tasks).

| Constant | File | Value | 0.5x | 1.0x (shipped) | 2.0x | Max delta / flips | Classification |
|---|---|---:|---:|---:|---:|---:|---|
| `RHO_XTALK` | `profiler.hpp` | `5e-6` | `0.8531` | `0.8690` | `0.8777` | `0.0159` (`4` flips) | **SUPERSEDED_0.12.0** |
| `TARGET_CAP` | `stats.hpp` | `4096` | `0.8550` | `0.8690` | `0.8690` | `0.0140` (`1` flips) | **SUPERSEDED_0.12.0** |
| `ETA_0` | `stats.hpp` | `0.03` | `0.8846` | `0.8690` | `0.8016` | `0.0674` (`7` flips) | **SUPERSEDED_0.12.0** |
| `NU_0` | `stats.hpp` | `4.0` | `0.8846` | `0.8690` | `0.8307` | `0.0383` (`4` flips) | **SUPERSEDED_0.12.0** |
| `TAU2_0` | `stats.hpp` | `0.35` | `0.8849` | `0.8690` | `0.8307` | `0.0383` (`4` flips) | **SUPERSEDED_0.12.0** |
| `LOF_LOO_MIN_LBF` | `stats.hpp` | `ln(10) = 2.3026` | `0.8690` | `0.8690` | `0.8550` | `0.0140` (`1` flips) | **SUPERSEDED_0.12.0** |
| `AMR_BRIDGE_MAX_MISS` | `profiler.hpp` | `2.0` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **SUPERSEDED_0.12.0** |
| `AMR_BRIDGE_MIN_CHROM_INS` | `profiler.hpp` | `64` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **SUPERSEDED_0.12.0** |
| `AMR_INS_SD_FLOOR` | `profiler.hpp` | `20.0` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **SUPERSEDED_0.12.0** |
| `LOF_N0_INFO` | `stats.hpp` | `256.0` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **SUPERSEDED_0.12.0** |
| `LOF_CAUCHY_DEADZONE` | `stats.hpp` | `18.0` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **SUPERSEDED_0.12.0** |
| `LOF_DOF_W_MIN` | `stats.hpp` | `32.0` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **SUPERSEDED_0.12.0** |
| `LOF_ALPHA_SCALE_MIN` | `stats.hpp` | `0.1` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **SUPERSEDED_0.12.0** |
| `LOF_MAX_MINORITY_SHARE` | `stats.hpp` | `0.50` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **SUPERSEDED_0.12.0** |

## v0.12.0 Unified Single-Binary Constant Sweep (`stats.hpp`, `profiler.hpp`, `chainer.hpp`, `types.hpp`)

All 4 genuinely retired cliffs below were removed from `src/littoral/_native/`, and all active outlier, cross-talk, AMR-bridging, and new `0.12.0` constants were freshly audited on the **exact shipped `0.12.0` binary** (`0.5x / 1.0x / 2.0x`) against the unified canonical 3-mock baseline (`ERR11422908 = 0.8889`, `SRR12829161 = 1.0000`, `SRR32629729 = 0.8125`, mean `0.9005`) and the 4 real CDC/FDA Open-AMR isolates:

- **4 Open Cliffs Genuinely Retired in `0.12.0` (`28` open of `80` audited after tracking `TAU2_0`, `RENEWAL_THIN_FACTOR`, and `HOST_GUARD_MARGIN` open and promoting 2 newly sensitive LOF constants):**
  1. `C08_INDEL_PCT = 3/20` (`chainer.hpp`) -> derived `1.0 - FAMILY_ANI_CUTOFF` (`0.22`; adds `+1` FP on `atcc_msa1003_hifi` on the 2,500-genome index).
  2. `MAX_FRAG_CANDS = 32` (`types.hpp`, `chainer.hpp`) -> deleted (unpruned `q_dll`-bounded candidate list).
  3. `BLEED_QD_CUTOFF = 16` (`profiler.hpp`) -> deleted (continuous `exp(-0.25 * mid_qd)` weighting across `0..MAX_QDLL`).
  4. `DTP_MIN_BULK_BINS = 8` (`stats.hpp`) -> derived Wilks `max(4, ceil(-2 * ln(clamp(tail_alpha, 1e-12, 0.25))))` (`10` at default `0.01`).
- **Honest Retention & Promotion:** `CHAIN_MAX_GAP = 1000`, `C14_HOST_FAST_LOGP = -11.5129`, `LOF_LOO_MIN_LBF = ln(10)`, `TARGET_CAP = MAX_GENOME_BINS (4096)`, `TAU2_0 = 1 / d_act` (`0.167` at `d_act = 6`; rescaled from `0.35`, raising out-of-model high-spread stress rejections by `+27%` with `0` at nominal spread), `RENEWAL_THIN_FACTOR` (`0.5 * (K_MER - 1)`, `0` flips on 3 short-read mocks, sensitive on noisy long-read `cami2_strain_lr_s0` `0.4118 / 0.5000 / 0.4865`), and `HOST_GUARD_MARGIN` (`host_p0 + alpha_fdr`; `0` call changes when removed or at `0.5x`, `+1` call on `lso_n_lactamica` [`3 -> 4` calls, `Open-LSO 8 -> 9`] at `2.0x`, trading `8.3% -> 17.9%` error-rate MRE on `0.05%–0.9%` low-host libraries) are all tracked openly as `OPEN_CLIFF`; `LOF_CAUCHY_DEADZONE` & `LOF_CAND_PRE_LBF` are promoted honestly from flat to `OPEN_CLIFF` after live `2.0x` flips (`1` flip each).

| Constant | File | Value | 0.5x | 1.0x (shipped) | 2.0x | Max delta / flips | Classification |
|---|---|---:|---:|---:|---:|---:|---|
| `RHO_XTALK` | `profiler.hpp` | `5e-6` | `0.8689` | `0.9005` | `0.9092` | `0.0315` (`5` flips) | **OPEN_CLIFF** |
| `TARGET_CAP` | `stats.hpp` | `MAX_GENOME_BINS (4096)` | `0.8849` | `0.9005` | `0.9005` | `0.0156` (`1` flip) | **OPEN_CLIFF** |
| `ETA_0` | `stats.hpp` | `0.03` | `0.8846` | `0.9005` | `0.8175` | `0.0830` (`8` flips) | **OPEN_CLIFF** |
| `NU_0` | `stats.hpp` | `4.0` | `0.9005` | `0.9005` | `0.8849` | `0.0156` (`1` flip) | **OPEN_CLIFF** |
| `TAU2_0` | `stats.hpp` | `1 / d_act` (`0.167` at `d_act = 6`) | `0.9005` | `0.9005` | `0.8849` (`0.333`) | `0.0156` (`1` flip on `ERR11422908`; `+27%` high-spread stress rej.) | **OPEN_CLIFF** |
| `LOF_LOO_MIN_LBF` | `stats.hpp` | `ln(10) = 2.3026` | `0.9005` | `0.9005` | `0.8849` | `0.0156` (`1` flip) | **OPEN_CLIFF** |
| `LOF_CAUCHY_DEADZONE` | `stats.hpp` | `3.0 * d_act * ETA_0` | `0.9005` | `0.9005` | `0.8846` | `0.0159` (`1` flip) | **OPEN_CLIFF** |
| `LOF_CAND_PRE_LBF` | `stats.hpp` | `0.5` | `0.9005` | `0.9005` | `0.8849` | `0.0156` (`1` flip) | **OPEN_CLIFF** |
| `RENEWAL_THIN_FACTOR` | `profiler.hpp` | `0.5 * (K_MER - 1) (11.0)` | `0.9005` | `0.9005` | `0.9005` | `0.0000` (3 SR mocks; `cami2_strain_lr_s0` `0.4118 / 0.5000 / 0.4865`) | **OPEN_CLIFF** |
| `HOST_GUARD_MARGIN` | `profiler.hpp` | `host_p0 + alpha_fdr` | `0.9005` (`0` flips) | `0.9005` | `0.9005` (`+1` `lso_n_lactamica` call) | `0` flips at `0.5x`/removed; `+1` call (`Open-LSO 8 -> 9`) at `2.0x`; `8.3% -> 17.9%` low-host MRE | **OPEN_CLIFF** |
| `LOF_N0_INFO` | `stats.hpp` | `256.0` | `0.9005` | `0.9005` | `0.9005` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_DOF_W_MIN` | `stats.hpp` | `32.0` | `0.9005` | `0.9005` | `0.9005` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_ALPHA_SCALE_MIN` | `stats.hpp` | `0.1` | `0.9005` | `0.9005` | `0.9005` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_MAX_MINORITY_SHARE` | `stats.hpp` | `0.50` | `0.9005` | `0.9005` | `0.9005` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_CAND_MIN_FRAGS` | `stats.hpp` | `16` | `0.9005` | `0.9005` | `0.9005` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_STRATUM_MIN_RECS` | `stats.hpp` | `64` | `0.9005` | `0.9005` | `0.9005` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `AMR_BRIDGE_MAX_MISS` | `profiler.hpp` | `2.0` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **HARMLESS_FLAT** |
| `AMR_BRIDGE_MIN_CHROM_INS` | `profiler.hpp` | `64` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **HARMLESS_FLAT** |
| `AMR_INS_SD_FLOOR` | `profiler.hpp` | `20.0` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **HARMLESS_FLAT** |


## v0.13.0 Unified Single-Binary Constant Sweep (`stats.hpp`, `profiler.hpp`, `stream_index.hpp`)

- **4 Open Cliffs Genuinely Retired in `0.13.0` (`28 -> 26` open of `83` audited after tracking `C_TILT_MULT` and `AMR_XTALK_SHARE` open and verifying `AMR_DEDUP_SLOTS` flat):**
  1. `AMR_BUBBLE_TOL` (`profiler.hpp`) -> derived `1 + floor((1 - AMR_MIN_ANI) * |db|)` from `AMR_MIN_ANI`.
  2. `LOF_CAUCHY_DEADZONE` (`stats.hpp`) -> derived Wilson-Hilferty chi-square upper quantile (`1 - alpha_fdr`).
  3. `LOF_CAND_PRE_LBF` (`stats.hpp`) -> retired (`> 0.0` sign check).
  4. `SIGMA_HOST_BIO` (`profiler.hpp`) -> retired (pure `O(1/N)` Cochran sandwich + Wilson delta-method variance; inter-arm donor SNPs handled via Cochran-Birge `Q`).
- **3 New Named Constants Audited Openly (`0.5x / 1.0x / 2.0x` on shipped `0.13.0` binary; 2 open cliffs + 1 harmless flat):**

| Constant | File | Value | 0.5x | 1.0x (shipped) | 2.0x | Flips (`0.5x / 2.0x`) | Classification |
|---|---|---:|---:|---:|---:|---:|---|
| `C_TILT_MULT` | `stats.hpp` | `1 + 2 * MIN_CHAIN_SEEDS` (`5.0`) | `2` LSO sister FPs (`5` calls) | `0` LSO sister FPs (`3` calls) | `0` LSO sister FPs (`3` calls) | `3 / 0` (4 LSO + `strain_sr_s1` + `zymo_d6310_pacbio`) | **OPEN_CLIFF** |
| `AMR_XTALK_SHARE` | `profiler.hpp` | `0.05` (`0.05 * RHO_XTALK`) | `0.8670 / 0.9034` (`G4: 56`) | `0.8718 / 0.9084` (`G4: 56`) | `0.8718 / 0.9084` (`G4: 56`) | `1 / 0` (4 CDC/FDA + `cami2_strain_lr_s0`) | **OPEN_CLIFF** |
| `AMR_DEDUP_SLOTS` | `profiler.hpp` | `4096` | `0.8718 / 0.9084` (`G4: 56`) | `0.8718 / 0.9084` (`G4: 56`) | `0.8718 / 0.9084` (`G4: 56`) | `0 / 0` (4 CDC/FDA + `cami2_strain_lr_s0`) | **HARMLESS_FLAT** |


## v0.14.0 Unified Single-Binary Constant Sweep (`resist.hpp`, `stats.hpp`, `profiler.hpp`, `types.hpp`)

- **5 Open Cliffs + 7 Flat Legacy Constants Genuinely Retired in `0.14.0` (`26 -> 25` open of `88` audited after tracking 4 `resist.hpp` constants open and `WIN = 256` as `INFRA/TILE`):**
  - Retired `OPEN_CLIFF` (`5`): `C_TILT_MULT` (`stats.hpp`), `AMR_XTALK_SHARE` (`profiler.hpp`), `AMR_MIN_COV_FRAC` (`types.hpp`), `AMR_MIN_ANI` (`types.hpp`), and `+-1 K_MER` AMR mate-projection clamp (`profiler.hpp`).
  - Retired `HARMLESS_FLAT` (`7`): `AMR_MIN_DEPTH`, `AMR_MIN_READS`, `AMR_DEDUP_SLOTS`, `AMR_LRT_GRID`, `AMR_BRIDGE_MAX_MISS`, `AMR_BRIDGE_MIN_CHROM_INS`, `AMR_INS_SD_FLOOR`.
- **5 New Named Constants in `resist.hpp` Audited Openly (`0.5x / 1.0x / 2.0x` on frozen `0.14.0` source across 4 CDC/FDA Open-AMR isolates + `rand_100k_2500` null; `0` null AMR FPs across all `11/11` variants):**

| Constant | File | Value | 0.5x (`Ex / Fam`, flips) | 1.0x (shipped) | 2.0x (`Ex / Fam`, flips) | Null AMR FPs | Classification |
|---|---|---:|---:|---:|---:|---:|---|
| `WIN` | `resist.hpp` | `256` | `0.9771 / 0.9771` (`4`) | `0.9969 / 0.9969` | `0.9969 / 0.9969` (`0`) | `0 / 0` | **INFRA/TILE** |
| `MISMATCH` | `resist.hpp` | `5` | `0.9929 / 0.9929` (`1`) | `0.9969 / 0.9969` | `0.9759 / 0.9911` (`6`) | `0 / 0` | **OPEN_CLIFF** |
| `MIN_SCORE` | `resist.hpp` | `32` | `0.7798 / 0.7798` (`32`) | `0.9969 / 0.9969` | `0.9805 / 0.9881` (`3`) | `0 / 0` | **OPEN_CLIFF** |
| `ALPHA` | `resist.hpp` | `0.05` | `0.9969 / 0.9969` (`0`) | `0.9969 / 0.9969` | `0.9939 / 0.9969` (`1`) | `0 / 0` | **OPEN_CLIFF** |
| `DEFAULT_MIN_IDENT` | `resist.hpp` | `0.90` | `0.9657 / 0.9657` (`6`) | `0.9969 / 0.9969` | `0.9840 / 0.9840` (`3`) | `0 / 0` | **OPEN_CLIFF** |
