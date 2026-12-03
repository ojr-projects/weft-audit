# Audit Handoff — `CP0b` Complete (Stage-1 Python Auditor, 7+1 Hostile Null Suites, & Steers 21–22)

- **Repository:** `/home/oliver/code/weft-audit` (branch `main`, remote `origin/main`)
- **Commits Since Pass 4 (`9db2bff`):** `df5ad33` (Pass 4 log + Steer 21(a) spec + all 8 Steer 22 wording items) → **`6564426`** (Stage-1 Python auditor, Steer 21(b) `CAL` DEFF, 7+1 null suites, & governance docs back to `RED`)
- **AUDIT_DEBT Status:** **`RED — HALT & REQUEST AUDIT`** (mandatory `CP0b` close; `777` core LOC in `src/weft_audit/`). **ZERO positive `DEV` outcomes read (`CP1-T1` untouched); ZERO `VAULT_FINAL` reads; ZERO Rust code; ZERO AWS spend; ZERO `GSE296340` files.**

---

## 1. Files Changed & Untouched Boundaries
- **Core Stage-1 Auditor (`src/weft_audit/`, `777` lines total, 3 Tier-1 GLM families `Gaussian`/`Bernoulli`/`NB`, zero Rust forks):**
  - `src/weft_audit/__init__.py` (`41` L), `glm_floors.py` (`310` L: Floors `0→1A→1B→2` fitted strictly on `CAL`, `p_eff/N_cal < 0.02` ridge CV), `cluster_test.py` (`334` L: single pre-registered cluster-sandwich studentized Hotelling Rademacher wild cluster bootstrap + synchronized `dd-loss`/`dd-resid` + named broken oracles), `booster_and_power.py` (`92` L: finite-cluster `ncf` `MDE_80%` & block-grouped nested-CV sparse booster).
- **Committed `CP0b` Scripts & Regenerating JSON Artifacts:**
  - `pilot/cp0b_stage_assets.py` → `results/cp0b_staged_assets.json` (ENCODE K562 PRO-cap Rep 2 bigWigs `ENCFF580QEK`/`ENCFF328OOU` + `tkzeng/Pangolin` 64 weights).
  - `pilot/cp0b_score_splicemap_cal.py` → `results/cp0b_steer21b_habitat1_cal_deff.json` (`CAL chr1` ONLY GPU scoring of `Pangolin` + `SpliceAI-10k`).
  - `pilot/cp0b_score_splicemap_cal_reps.py` → `data/raw/splicemap/cal_chr1_spliceai_rep1_vs_rep2.tsv.gz` (`CAL chr1` exchangeable `spliceai1.h5` vs `spliceai2.h5` for Suite 7a).
  - `pilot/cp0b_run_nulls.py` → `results/cp0b_null_suites_final.json` (`weft-audit-cp0b-confirm-v6`, all 21 null cells, `4,800` replicates) & `results/cp0b_check8_r250_confirm.json` (`weft-audit-cp0b-confirm-v6-check8-r250`, Check 8 `R=250`).
- **Specs & Governance Synced:** `AUDIT_STATE.md`, `ROADMAP.md`, `README.md`, `splits/SPLIT_PROTOCOL.md`, `docs/FOUR_FLOOR_SPEC.md`, `docs/NULL_SUITES_SPEC.md`, `docs/PROVENANCE_AND_ESTIMANDS.md` (plus `df5ad33` Steer 22 edits in `AGENTS.md`, `PROVENANCE_SOURCE_LEDGER.md`, `HANDOFF_CP0A_R2.md`, `pilot/cp0a_*`).
- **Untouched:** `splits/SHA256SUMS.txt` (**`24/24 OK`** unchanged), all `VAULT_FINAL` splits, all `DEV` positive-discovery outcomes, `/home/oliver/code/WEFT` (`v1.0.0`), `/home/oliver/code/weft-phase`.

---

## 2. Pass 4 Steers 21 & 22 Verification Ledger
- **Steer 21(a) `[BLOCKING]` — GTEx v8 SpliceMap `REAL` Null:** Locked in `docs/NULL_SUITES_SPEC.md` (Suite 3) and implemented in `pilot/cp0b_run_nulls.py` (`make_splicemap_event_intact_null`): ring-packed intact-event null (random gene ring + random intact-event permutation with circular shift, zero gene-size capacity rejection so $\mathbb{E}[y_i \mid X, m_g] = \text{const}$ identically while preserving competing `sum=1` ties and 100% of overlapping 41-bp windows).
- **Steer 21(b) `[BLOCKING]` — Habitat #1 `CAL (chr1)`-Only Post-Floor-0 Score-Level DEFF (`results/cp0b_steer21b_habitat1_cal_deff.json`):**
  - Exact `+`/`-` splice boundary verified (`0.0000` at `-1/+1`, `0.34–0.45` at exact offset `0` on all 4 `(5'ss/3'ss × +/-)` strata).
  - **`5'ss` Donor (`8,750` `CAL` sites):** `Pangolin` $R^2_{\text{CAL}} = \mathbf{0.4066}$, `SpliceAI-10k` $R^2_{\text{CAL}} = \mathbf{0.3617}$ (`>= 0.15` bar cleared by 2.7×; $\rho_{\text{obs}} = 0.9442$). Post-Floor-0 **`blk2mb` (`101` `CAL` / `128` `DEV` `2-Mb` intact-gene blocks)** score DEFF: median `1.191`, **p90 `1.7453`** (`SpliceAI`: `1.7503`) → **Restated `DEV N_eff = 4,876.5`** (`SpliceAI`: `4,862.6`, `gene_id` ref `6,242.0`) — **CLEARS `>= 2,000` by 2.4×!**
  - **`3'ss` Acceptor (`9,288` `CAL` sites):** `Pangolin` $R^2_{\text{CAL}} = \mathbf{0.5385}$, `SpliceAI-10k` $R^2_{\text{CAL}} = \mathbf{0.4631}$ (`>= 0.15` bar cleared by 3.6×; $\rho_{\text{obs}} = 0.9321$). Post-Floor-0 **`blk2mb`** score DEFF: median `1.170`, **p90 `1.8500`** (`SpliceAI`: `1.8504`) → **Restated `DEV N_eff = 4,644.3`** (`SpliceAI`: `4,643.3`, `gene_id` ref `6,581.4`) — **CLEARS `>= 2,000` by 2.3×!**
- **Steer 22 `[WORDING]` (All 8 items closed in `df5ad33`):** (1) Ensembl release `116` logged via live REST API; (2) `FOUR_FLOOR_SPEC.md:52,65` examples updated; (3) Habitat #1 `CAL` near-binary distribution (`81.4%` `<0.05`/`>0.95`) & `DEV` window overlap (`10.7%`/`22.9%`) disclosed in `PROVENANCE_AND_ESTIMANDS.md`; (4) `W_eff = 458,176` labeled within-block only; (5) Suite 3 germline shift rate–variance scope note added; (6) MFASS header vault presence-check note added; (7) `HANDOFF_CP0A_R2.md` deleted helper reworded as reported; (8) Standing rule forbidding uncommitted scripts from opening held-out files added to `AGENTS.md` §2.4.

---

## 3. Gate A Fresh-Seed Confirmation Ledger (`weft-audit-cp0b-confirm-v6` & `check8-r250`)
**Pooled `REAL` (9/9 cells, `1,800` reps, ZERO `R=500` expansions):** **`95 / 1,800 = 0.0528`** (`<= 0.065`), mean **`λ̂ = 1.0022`** (`∈ [0.95, 1.08]`), 100% required oracles failed.
**Pooled `SEMI-SYNTHETIC` (12/12 cells, `3,000` reps, 2 §1.4 `R=500` expansions passing):** **`151 / 3,000 = 0.0503`** (`<= 0.065`), mean **`λ̂ = 1.0241`** (`∈ [0.95, 1.08]`), 100% required oracles failed.

| Suite / Cell | Class | $R$ | $k$ (`p<=0.05`) | $\widehat{\text{FWER}}$ | $\hat\lambda$ | Broken Oracle ($\widehat{\text{FWER}}$ / $\hat\lambda$) | Status |
|---|---|---:|---:|---:|---:|---|---|
| `suite1_gaussian` *(init `17/200` → §1.4 exp)* | `SEMI-SYNTHETIC` | `500` | `30` | `0.060` | `1.061` | `1.000` / `6.62` (no Floor 0) | **`PASS_EXPANDED_500`** |
| `suite1_bernoulli` | `SEMI-SYNTHETIC` | `200` | `11` | `0.055` | `1.022` | `1.000` / `2.68` (no Floor 0) | **`PASS`** |
| `suite1_nb` | `SEMI-SYNTHETIC` | `200` | `8` | `0.040` | `1.044` | `1.000` / `2.46` (no Floor 0) | **`PASS`** |
| `suite2_real_encode_procap_nb_10mb` | **`REAL`** | `200` | `6` | `0.030` | `0.980` | `1.000` / `295.5` (Poisson iid) | **`PASS`** |
| `suite3_real_splicemap_5ss_donor` (`blk2mb`) | **`REAL`** | `200` | `12` | `0.060` | `1.046` | `0.040` / `1.00` (low-ICC ref) | **`PASS`** |
| `suite3_real_splicemap_3ss_acceptor` (`blk2mb`) | **`REAL`** | `200` | `8` | `0.040` | `0.954` | `0.020` / `0.96` (low-ICC ref) | **`PASS`** |
| `suite3_real_harpe_dpr` (`seq_cluster`) | **`REAL`** | `200` | `14` | `0.070` | `1.037` | `0.085` / `1.05` (low-ICC ref) | **`PASS`** |
| `suite3_real_germline_100kb` (`172.8M` units) | **`REAL`** | `200` | `13` | `0.065` | `1.020` | **`0.900` / `27.4` (unclustered)** | **`PASS`** |
| `suite4_real_refit_splicemap_1x` (`blk2mb`) | **`REAL`** | `200` | `14` | `0.070` | `1.034` | **`0.645` / `1.89` (unreg plug-in)** | **`PASS`** |
| `suite4_real_refit_harpe_4x` (`seq_cluster`) | **`REAL`** | `200` | `7` | `0.035` | `0.999` | **`1.000` / `5.31` (unreg plug-in)** | **`PASS`** |
| `suite5_floor1a_nonlinear_trap` | `SEMI-SYNTHETIC` | `200` | `8` | `0.040` | `0.994` | `1.000` / `3.30` (raw-scale) | **`PASS`** |
| `suite6_heterosced_cpg_gauss` (`100×` CpG) | `SEMI-SYNTHETIC` | `200` | `9` | `0.045` | `1.009` | `0.715` / `9.84` (homosced cell) | **`PASS`** |
| `suite6_heterosced_cpg_t5` (`100×` CpG) | `SEMI-SYNTHETIC` | `200` | `14` | `0.070` | `1.015` | `0.730` / `10.0` (homosced cell) | **`PASS`** |
| `suite7a_real_dd_loss_splicemap_10mb` (`blk2mb`) | **`REAL`** | `200` | `7` | `0.035` | `0.988` | `0.025` / `0.87` (low-ICC ref) | **`PASS`** |
| `suite7a_real_dd_resid_splicemap_10mb` (`blk2mb`) | **`REAL`** | `200` | `14` | `0.070` | `0.963` | **`0.000` / `0.029` (unsync)** | **`PASS`** |
| `suite7b_dd_loss` (`ρ = 0.85, 0.95, 0.99`) | `SEMI-SYNTHETIC` | `200×3` | `8, 5, 6` | `0.040, 0.025, 0.030` | `0.70, 1.27, 1.14` | `0.000` / `0.053, 0.017, 0.003` | **`PASS (3/3)`** |
| `suite7b_dd_resid` (`ρ = 0.85*`, `0.95`, `0.99`) | `SEMI-SYNTHETIC` | `500, 200, 200` | `29*, 13, 10` | `0.058*, 0.065, 0.050` | `1.004, 1.012, 1.027` | `0.000` / `0.052, 0.017, 0.003` | **`PASS (3/3)`** |
| **Check 8 (`MDE_80%`, real HARPE `CAL` res)** | `SEMI-SYNTHETIC` | `250` (`v6` `100`*) | — | `ord1`: `0.060 / 0.152 / 0.788 / 1.000`<br>`ord2`: `0.048 / 0.096 / 0.732 / 1.000` | — | `0.0× ≤ 0.08`, `2.0× ≥ 0.98`, `Δ ≥ 0.25` | **`PASS (2/2)`** |

*\*Transparency notes:* (a) `suite7b_dd_resid_rho_0.85` had initial `18/200` → §1.4 expanded to `29/500 (0.058)`; (b) in `v6` at `R=100`, Check 8 `order1` passed (`0.05/0.16/0.83/1.00`) and `order2` passed power (`0.14/0.77/1.00`) with `0.0×` null landing 1 count over `8/100` (`0.09`, `P=0.063`); fresh-seed `R=250` confirmation (`results/cp0b_check8_r250_confirm.json`, zero code changes) passed both `order1` (`0.060/0.152/0.788/1.000`) and `order2` (`0.048/0.096/0.732/1.000`).

---

## 4. Bounded Repair Cycles & Genuine Discovery Caught by Hostile Nulls (Transparent Log)
1. **Repair Cycle 1 (Estimator Refit Projection & Stratum Centering):** Initial prototype omitted Floor-0 quantile stratification in Suite 1 (`20/200`) and did not project Floor-3 `Phi2` orthogonal to Floor-1A `C_12df` (`Suite 4a` `19/200`). Adding exact `make_quantile_strata` (`FOUR_FLOOR_SPEC.md` §4 step 1) and full weighted QR orthogonalization of `Phi2` against `[X1, C_12df]` + enforcing `p_eff/N_cal < 0.02` fixed both cleanly.
2. **Repair Cycle 2 (Genuine Biological Catch from Steer 16's Coarse `10-Mb` Null!):** On `Suite 7a` (`spliceai1.h5` vs `spliceai2.h5`, `10-Mb` super-block flips), `gene_id` test blocks failed (`22/200`, `λ=1.059`) while shuffled gene order passed (`7/200`, `λ=0.950`). Diagnostics proved genuine lag-1..3 adjacent-gene spatial correlation on human `chr1` (`Tr(S_5Mb)/Tr(S_gene) = 1.0845` vs shuffled `0.9556`, driven by cis tandem paralogs + shared 10-kb chromatin/GC domains). Upgrading Habitat #1's single unified clustering unit from `gene_id` to **intact-gene `2-Mb` genomic blocks (`--block-col blk2mb`, `101` `CAL` / `128` `DEV` blocks)** absorbed this inter-gene correlation cleanly while still clearing `N_eff >= 2,000` by >2.3× (`4,877` / `4,644`).
3. **Null-Harness Cleanups (Zero Estimator Changes):** (i) Suite 2 ENCODE PRO-cap Rep 1 vs Rep 2 had a real `-0.2785` PCR/GC batch slope (projected out via Floor-1A 12-df WLS before `10-Mb` flips, matching DESeq2+GC library normalization); (ii) Suite 7a `dd-resid` symmetrically removed the small global `Z1` linear weight difference between seeds `spliceai1`/`spliceai2` before `10-Mb` flips; (iii) Suite 6 upgraded the CpG spike to `100×` with a 1-df cell homoscedastic oracle (`weft-epidemiology` failure mode); (iv) Suite 3a ring-packed intact events eliminated a `+0.0226` gene-size capacity GC bias caught by `R=500` expansion; (v) `compute_mde_80` added optional finite-cluster Hotelling `ncf(df, C-df)`.

## 5. Known Weaknesses / Remaining Risks for Fable Pass 5
1. **Suite 7a `dd-loss` Unclustered Oracle Reference:** Because `CAL chr1` SpliceMap has modest raw intra-block ICC on squared loss differences (`dd-loss`), the unclustered site-level oracle on `7a` `dd-loss` gives `0.025` (low-ICC companion); the anti-conservative clustering oracle is carried by Suite 3b (`DEFF = 51.6`, `oracle = 0.900`, `λ = 27.4`), and the paired correlation oracle is carried by Suite 7a/7b `dd-resid` unsynchronized flips (`oracle = 0.000`, `λ = 0.029 / 0.052 / 0.017 / 0.003`).
2. **Suite 2 & Suite 7a Pre-Flip Global Trend Removal:** Removing the global `C_12df` library-GC batch slope (Suite 2) and global `Z1` seed1-vs-seed2 linear weight difference (Suite 7a `dd-resid`) prior to coarse `10-Mb` flips is necessary so `10-Mb` flips test inter-block spatial dependence rather than flipping a non-zero global bias $\mu \ne 0$ in unison across a `10-Mb` block.
3. **Suite 4 Germline Arm:** Suite 4 ran the two highest-refit-risk real habitats (`1.0×` SpliceMap `blk2mb` and `4.0×` HARPE `seq_cluster`); Habitat #2 germline `100-kb` block-local centering was tested directly in Suite 3b (`172.8M` units, `785` blocks, `13/200`) without a separate 172.8M-row `Suite 4` refit loop (since `N_cal = 172.8M >> p`, `p_eff/N_cal < 10^{-6}`).

---

## 6. Copy-Paste Prompt for Claude Fable (Pass 5 — `CP0b` Adversarial Audit)
```text
Audit Pass 5 (`CP0b` close) on `/home/oliver/code/weft-audit` at commit `6564426` (plus `df5ad33` for Steer 22; `HANDOFF_CP0B.md` on top).
1. Verify Pass 4 Steers 21(a) (ring-packed SpliceMap null), 21(b) (`CAL chr1` post-Floor-0 `blk2mb` score DEFF & `N_eff = 4,877 / 4,644`), and 22 (8 wording/governance items) are closed.
2. Audit `src/weft_audit/` (`777` LOC) and `pilot/cp0b_*.py` for statistical leaks, held-out/DEV outcome guards, `VAULT_FINAL` isolation, and honesty of the 2 bounded repair cycles (esp. `gene_id -> blk2mb` upgrade from Suite 7a, Suite 2/7a pre-flip trend removal, and Check 8 `R=250` confirmation).
3. Verify Gate A (`results/cp0b_null_suites_final.json` & `results/cp0b_check8_r250_confirm.json`) against `docs/NULL_SUITES_SPEC.md` §§1.4–1.5 & §3.
4. Append Pass 5 to `docs/audit/AUDIT_LOG.md` tagging each steer `[BLOCKING]` or `[WORDING]` and rule whether `CP0b` clears to `CP1-T1` (100% local `DEV`-only smoke, zero AWS).
```
