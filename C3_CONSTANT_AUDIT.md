# LITTORAL v1.0.1 Constant-Sensitivity Audit (`src/littoral/_native/`)

This audit inventories every compile-time `constexpr` and algorithmic numeric literal remaining across all 13 surviving source files (`11,926` total lines: 12 C++20 `.hpp/.cpp` files = `11,883` LOC + `embed_amr.py` = `43` LOC) in `src/littoral/_native/` after retiring the legacy Format v2/v3 engine (`-9,782` net C++20 lines vs. `v0.14.1`'s `21,665` lines, `-45%`).

Every non-infrastructure constant was classified via AST inspection and live `0.5× / 2.0×` empirical perturbation sweeps on real 16-vCPU cloud metagenomic benchmarks (`DB_8522 + CHM13`, `DB_2506 + 8,342 NCBI AMR`, `Open-AMR`, `cami2_marine_sr_s0`, `cami2_human_airways_s4`, `SRR12324253`, `ctrl:hg001_100k`, `ctrl:rand_2m`):

- **`DERIVED`:** Fixed by DNA alphabet (`|Σ| = 4`), bit-width/key-space packing, exact statistical/asymptotic theory (Jukes-Cantor, Kuiper Brownian bridge, Stirling/Bernoulli Beta-Binomial tail, HyperLogLog), or user CLI defaults (`--alpha`, `--alpha-rank`, species/genus/family ANI biological definitions).
- **`INFRA/TILE`:** Memory/buffer/shard/chunk sizing or binary format layout that does not alter statistical calls.
- **`HARMLESS_FLAT`:** Empirically flat (`0` call diffs on real communities and `0` null FPs) across `0.5×` and `2.0×` perturbation.
- **`OPEN_CLIFF`:** Sensitive heuristic/algorithmic threshold tracked openly until replaced by a derived formulation.

## Summary Scoreboard (`v0.14.1` -> `v1.0.1`)

| Metric | `v0.12.0` | `v0.13.0` | `v0.14.0` | `v0.14.1` | `v1.0.0` | **`v1.0.1`** |
|---|---:|---:|---:|---:|---:|---:|
| Total native C++20 LOC (`src/littoral/_native/*.{hpp,cpp}`) | `19,253` | `20,678` | `21,639` | `21,665` | `11,804` | **`11,883`** (`-9,794` net lines vs. `0.14.1`) |
| Audited algorithmic / modeling constants | 91 | 93 | 88 | 87 | `41` | **`41`** |
| **Open sensitivity targets (`OPEN_CLIFF`)** | 28 | 26 | 25 | 24 | `6` | **`6`** (`-18` vs. `0.14.1`, `-75%`) |
| Open cliffs in species/strain engine (`landmark*.hpp` + `stats.hpp`) | 24 | 22 | 21 | 21 | `0` | **`1`** shared (`RHO_XTALK` species ceiling; `0` in strain) |
| Open cliffs in AMR & host linkage (`resist.hpp` + `profiler.hpp` + `types.hpp`) | 4 | 4 | 4 | 3 | `6` | **`6`** (`3` `resist.hpp` + shared `RHO_XTALK` + `2` AMR host-linkage gates) |

## 1. Open Sensitivity Targets (`6` Total — `1` Shared with Species Cross-Talk Ceiling, `0` in Strain Deconvolution)

| # | File | Symbol / Value | Role | `0.5× / 2.0×` Evidence & Tracking Status |
|---|---|---|---|---|
| 1 | `resist.hpp` | `MISMATCH = 5` | Per-mismatch alignment penalty during AMR read window recruitment & tie filtering | Open (`0` null FPs across `0.5×/2×`; minor exact/family allele trade on highly mutated alleles) |
| 2 | `resist.hpp` | `MIN_SCORE = 32` | Minimum alignment score to recruit a read window into AMR consensus | Open (`0` null FPs across `0.5×/2×`; balances short-read sensitivity vs spurious recruitment) |
| 3 | `resist.hpp` | `DEFAULT_MIN_IDENT = 0.90` | Minimum consensus identity to call an AMR gene (also sets `e_max_host = 1 - 0.90 = 0.10`) | Open (standard clinical AMR 90% amino/nucleotide identity threshold; `0` null FPs across sweep) |
| 4 | `types.hpp` / `landmark_model.hpp` / `resist.hpp` | `RHO_XTALK = 5e-6` | Shared per-molecule index-hopping cross-talk ceiling for species interference (`rate_xtalk`) and AMR `mu_g` | Open (`±1` species on `9-Mock` [`0.9098/0.9131/0.9177`] & `cami2_marine_sr_s0` [`0.7458/0.7473/0.7473`] at `0.5×`, flat at `2.0×`; cures small-panel abundant-background suppression) |
| 5 | `types.hpp` / `profiler.hpp` | `MIN_LOG10_BF = 3.0` | Minimum log10 Bayes factor for AMR-to-host-species flanking/mate attribution (`profiler.hpp:2667`) | Open (retired from species/strain calling in `v1.0.0`; retained only for AMR host linkage) |
| 6 | `types.hpp` / `profiler.hpp` | `MIN_UNIQUE_READS = 3` | Minimum unique flanking/mate links for AMR host-species attribution (`profiler.hpp:2666, 2719, 2723`) | Open (retired from species/strain calling in `v1.0.0`; retained only for AMR host linkage) |

## 2. Retired Legacy Format v2/v3 Open Cliffs (`18` Retired in `v1.0.0`)

Retiring the legacy multi-table Format v2/v3 chainer, EM, DTP/ZINB occupancy, OOA/jackknife ANI, bleed, and Coherent LOF subsystems cleanly deleted all 18 legacy species/strain open cliffs from `src/littoral/_native/`:
- `chainer.hpp` (deleted): `CHAIN_LOOKBACK`, `CHAIN_MAX_GAP`, `CHAIN_BASE_INDEL`, `PE_MAX_INSERT`, `PE_MIN_OVERLAP`, `MIN_CHAIN_SEEDS`, `MAX_DLL_KEEP`, `MAX_QDLL`, `INTRA_REPEAT_FRAC`, `INTRA_REPEAT_BIN_PAD`.
- `stats.hpp` & `profiler.hpp` (v3 pruned): `MIN_OBS_BINS`, `MIN_UNIFORMITY_UNIQ`, `MIN_UNIFORMITY_BEST`, `LCA_GENUS_MAJORITY`, `LOF_LOO_MIN_LBF`, `NU_0`, `TAU2_0`, `BLEED_*`, `SQP/EM` tolerances (`MIN_LOG10_BF` and `MIN_UNIQUE_READS` are retired from species/strain calling and tracked openly above for AMR host linkage).
- `types.hpp` (21 unused v3 constants deleted): `MAX_OCC_PER_GENOME`, `MAX_TOTAL_POSTINGS`, `MAX_SPECIES_PER_KEY`, `MAX_SKETCH_SIZE`, `DEDUP_BITS`, etc.

## 3. Format v4 Engine Audit (`landmark*.hpp`, `profiler.hpp`, `stats.hpp` — Derived / Flat / Infra Inventory)

| File | Constant / Expression | Classification | Rationale / Empirical `0.5× / 2.0×` Result |
|---|---|---|---|
| `landmark_model.hpp` | `chance = 1/4`, Jukes-Cantor `3, 4` | `DERIVED` | Exact 4-letter DNA alphabet (`\|Σ\| = 4`) |
| `landmark_model.hpp` | `bridge(v) = max(0, 2v - log1p(8v))` | `DERIVED` | Exact analytical Kuiper Brownian-bridge tail inversion |
| `landmark_model.hpp` | `peak - log(3)` | `DERIVED` | Exact 3-statistic union bound in `spatial_loss` |
| `landmark_model.hpp` | `0.5` weights, `1e6` Phred fixed-point | `DERIVED` | Exact symmetric average / integer accumulator scale |
| `landmark_model.hpp` | `occ_profile_lrt` / `occ_pos_profile_lrt` (`64` trisection) & log-space `occ_posterior_mean` (`NQ = 64` quadrature) | `INFRA/TILE` | Numerical solver precision for the Poisson occupancy profile-LRT negative bound (`occ_profile_lrt`), monotone `min(kl_post, lrt)` genus/family positive upper bound (`occ_pos_profile_lrt`), and log-space uniform-prior posterior mean (`occ_posterior_mean`) (`0` statistical cliff; `64` vs `128` flat; replaces and completely removes the structural `pairs_lo` UCB kink and `min_site_breadth` raw-occupancy step cutoff) |
| `landmark_tail.hpp` | Bernoulli/Stirling coefficients (`1/12, -1/360, ...`) | `DERIVED` | Exact asymptotic remainder series for rising factorials |
| `landmark.hpp` | `footprint = 7 * K_MER` (`161 bp`) | `DERIVED` + `HARMLESS_FLAT` | Exact minimum multiple of `K_MER` fitting `limit < 2^50` (`ceil(16 * W_SYN / K_MER) = 7`; `6 * K_MER` fails `static_assert`); empirical `7x / 10x / 14x` on `DB_2506`: `airways_s4 F1 = 0.73913` identical across all 3, `0` FPs on `rand_2m` |
| `landmark.hpp` | `ext = S_MER = 15` | `DERIVED` | Exact 30-bit flanking DNA extension packing (`2 * 15 = 30` bits) |
| `landmark_query.hpp` | `groups = 1024` | `HARMLESS_FLAT` | Empirical `512 / 1024 / 2048` on `DB_8522`: **0 diffs** across `marine_sr_s0 (211)`, `airways_s4 (91)`, `SRR12324253 (11)`, `hg001_100k (0)`, `rand_2m (0)` |
| `landmark_query.hpp` | `color_bits = 14` | `INFRA/PACKING` | Exact 14-bit bitfield width in `Word`; `color_bits = 13` vs `14` gives **0 diffs** across all 5 `DB_8522` datasets (`15` overflows the 14-bit field) |
| `landmark_query.hpp` | `page_buckets = 256` | `INFRA/TILE` | Streaming I/O page batch size; zero statistical effect (`mmap == stream` SHA-256 identical) |
| `landmark_build.hpp` | `N_SHARDS = 64` | `INFRA/TILE` | External sort shard count (`1.69 GiB` peak build RSS for 8,522 genomes + CHM13); output `.lit` is SHA-256 invariant |
| `profiler.hpp` (`AsyncArenaStream`) | `RAW_SLOTS = 4`, `RAW_CAP = 2 MiB` | `INFRA/TILE` | Async vendored `zlib-ng 2.3.3` inflate ring sizing; `raw == gzip -1 == gzip -9 == concat-gzip` 4-TSV SHA-256 identical |
| `profiler.hpp` | `BATCH_LM_CAP = 1 << 20` | `INFRA/TILE` | Post-inference multi-strain streaming micro-batch bound (`< 32 MiB` peak); zero statistical effect |
| `profiler.hpp:1912` | `0.5 * erfc(sqrt(lrt * 0.5))` | `DERIVED` | Exact Self-Liang 1-sided simplex-boundary $\tfrac{1}{2}\chi^2_0 + \tfrac{1}{2}\chi^2_1$ Wilks LRT p-value gated at `--alpha` (`alpha_fdr / n_alive`) |
| `profiler.hpp:1951` | `sp_rds * wu >= 0.5` | `DERIVED` | Exact half-read integer rounding floor so zero `0.00`-read `called = 1` strain rows are ever emitted |
| `profiler.hpp` | `host_min_frac = max(0.05, 5 * host_p0)` | `HARMLESS_FLAT` | Empirical `0.025 / 0.05 / 0.10` on `DB_8522`: **0 diffs** on `marine_sr_s0 (211)`, **0 FPs** on `hg001_100k` |
| `profiler.hpp` | `fast_host_logp = -11.5129` (`ln(1e-5)`) | `HARMLESS_FLAT` | Empirical `-5.76 / -11.51 / -23.03` on `DB_8522`: **0 diffs** on `marine_sr_s0 (211)`, **0 FPs** on `hg001_100k` |
| `profiler.hpp` | `soft_host_llr = 2.0` | `HARMLESS_FLAT` | Empirical `1.0 / 2.0 / 4.0` on `DB_8522`: **0 diffs** on `marine_sr_s0 (211)`, **0 FPs** on `hg001_100k` |
| `profiler.hpp` | `MIC_HLL_P = 14`, `HLL_ALPHA` | `DERIVED` | Standard HyperLogLog-14 register width & Flajolet bias-correction constant |
| `types.hpp` | `K_MER = 23`, `S_MER = 15`, `W_SYN = 9`, `T_OFF = 4` | `DERIVED` | Symmetric odd open-syncmer geometry (`t = (k - s) / 2`) |
| `types.hpp` | `SPECIES_ANI_CUTOFF = 0.95`, `GENUS = 0.86`, `FAMILY = 0.78`, `ALPHA_FDR = 0.01`, `ALPHA_RANK = 0.05` | `DERIVED` | Standard microbial taxonomic rank boundaries & CLI defaults (`--alpha`, `--alpha-rank`) |
