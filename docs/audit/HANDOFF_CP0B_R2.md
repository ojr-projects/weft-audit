# Audit Handoff — `CP0b` Pass-5 Remediation (`HANDOFF_CP0B_R2.md`)

- **Repository:** `/home/oliver/code/weft-audit` (branch `main`, remote `origin/main`)
- **Commit Chain Since Pass 5 (`6564426` / `6eb6457`):**
  - `be1bb6d`: Frozen Steers 23–27 code, specs, run ledger, & Pass 5 `AUDIT_LOG.md`
  - `822b02f`: Verbatim commit of halted `weft-audit-cp0b-r2-confirm-v1` (`suite1_bernoulli = 21/200`, escalated to O.J.R.)
  - `4ea8151`: O.J.R.-approved Option A fix (weighted Floor-1A `C_12df` QR orthogonalization in Floor-2 `_block_scores_order1` + `FOUR_FLOOR_SPEC.md` §4)
  - **`1c7053d`**: Final single-command frozen fresh-seed confirmation (`weft-audit-cp0b-r2-confirm-v2` on committed `4ea8151`, directly writing `results/cp0b_null_suites_final.json` with **`"GATE_A_PASS": true`**) & synced governance docs
- **AUDIT_DEBT Status:** **`RED — HALT & REQUEST AUDIT`** (`src/weft_audit/`: `942` LOC total, `+165` LOC since `6564426`). **ZERO positive `DEV` outcomes read (`CP1-T1` untouched); ZERO `VAULT_FINAL` reads; ZERO Rust code; ZERO AWS spend; ZERO `GSE296340` files; `24/24 OK` in `splits/SHA256SUMS.txt`.** *(Precision note per Pass 5: Suite 2 reads ENCODE PRO-cap `DEV chr8` biological replicate counts with zero model predictions joined, per `NULL_SUITES_SPEC.md` Suite 2; all scripts touching any `DEV` file were committed prior to execution per `AGENTS.md` §2.4.)*

---

## 1. Pass 5 Steers 23–27 Verification Ledger
- **Steer 23 `[BLOCKING]` — Kill Escalation, Run Ledger, & §1.4 Amendment:**
  - *(i) O.J.R. Decisions:* O.J.R. ratified continuation + `2-Mb` unit (`AUDIT_LOG.md:622–626`), confirmed the §1.4 escalation wording, and after `r2-confirm-v1` hit `suite1_bernoulli = 21/200` (committed verbatim at `822b02f`, diagnosed as `CAL` Floor-1A refit leakage into unprojected Floor-2), explicitly approved **Option A** (adding Floor-1A `C_12df` QR projection to `_block_scores_order1`, committed frozen at `4ea8151`).
  - *(ii) Run Ledger:* Committed [`docs/audit/CP0B_RUN_LEDGER.md`](CP0B_RUN_LEDGER.md) documenting all 9 runs (`v1`–`v6`, `r2-confirm-v1`, `r2-confirm-v2`), seed tags, preceding changes, and per-cell counts (explicitly noting intermediate JSONs before `v6` were deleted).
  - *(iii) §1.4 Amendment:* Recorded O.J.R.'s confirmed escalation rule for coarse-unit real-genome spatial dependence in `docs/NULL_SUITES_SPEC.md` §1.4.
- **Steer 24 `[BLOCKING]` — Single `"GATE_A_PASS": true` JSON & Multi-Habitat Check 8:**
  - Registered Check 8's `R8 = 200` + `R8 = 500` expansion rule in `docs/NULL_SUITES_SPEC.md` §3 (matching §1.4).
  - Upgraded Check 8 (`pilot/cp0b_run_nulls.py`) to test **all 3 Primary habitats' real `CAL` block structures** (`SpliceMap blk2mb` `C=101`, `Germline blk100kb` `C=719` with `block_local_center=True`, `HARPE seq_cluster` `C=200`) with dependence-preserving circular-shifted/block-deranged real `CAL` residuals + Kish `c_eff`-adjusted `compute_mde_80`. All **6/6 arms PASSED at `R8 = 200`** with zero expansions!
  - Single committed JSON [`results/cp0b_null_suites_final.json`](../../results/cp0b_null_suites_final.json) directly reads **`"GATE_A_PASS": true`** (`cp0b_check8_r250_confirm.json` deleted).
- **Steer 25 `[BLOCKING]` — Zero Hard-Coded Oracles & Aligned Real Nulls:**
  - Removed `low_icc_suite3_companion` hard-coded `oracle_failed = True` completely; every oracle is reported strictly as measured (`oracle_failed_measured`), with 4 low-ICC arms explicitly labeled `oracle_role = "reference_only"` (`oracle_requirement_met = null`) and required clustering/paired oracles carried by Suite 3b (`0.880`) and Suite 7a/7b `dd-resid` (`0.000`, `λ = 0.035 / 0.051 / 0.017 / 0.004`).
  - Replaced SpliceMap Suites 3a/4a with **dependence-preserving genomic circular shifts** on `pos0`-sorted `CAL chr1` sites (`12/200`, `9/200`, `13/200` — all PASS).
  - **Dropped Suite 7a linear adjustment** in the primary `REAL` cell (`dd-resid 12/200`, `λ=1.092`; adjusted diagnostic `9/200` reported alongside).
  - Reported **Suite 2** both with (`6/200`, `λ=0.980`) and without (`9/200`, unflipped `corr_GC = -0.279`) its GC batch adjustment.
  - Aligned **Suite 4's broken oracle** to Floor-3 order-2 plug-in Wald **without** order-1 re-projection (`naive_order2_no_reproj_oracle`: `0.610`, `1.000`, `0.685`).
- **Steer 26 `[BLOCKING]` — All 4 Pre-`CP1-T1` Paths Covered:**
  - **True In-Fold Nested-CV Booster + NB `ΔLL` (`src/weft_audit/booster_and_power.py`):** Feature screening (`_default_infold_cluster_screen`) and ridge CV run strictly inside each training fold; NB returns exact log-likelihood `delta_LL_bits`; null check (`R=40`, liberal `alpha_screen=0.10`) passed cleanly (`Gauss mean_dR2 = -0.000100 <= 0.001`; `NB mean_dLL = -0.000582 <= 0.0005`).
  - **`src/` `block_local_center=True` Exact Parity:** Verified on `50,000` strided `CAL chr16` sites (`150,000` site×allele rows across all `785` `100-kb` blocks): **`max|G_src - G_sparse| = 1.69e-14`**, **`max|T_diff| = 1.56e-13`**, `|p_diff| = 0.0`.
  - **Continuous Informative Floor-0 + Floor-1B Refit (`Suite 4c`):** Real `CAL chr1` `Pangolin` predictions (`f0_true + circular-shifted res0`) + real `1-Mb` GC% Floor-1B covariate (`[gc_1mb, gc_1mb^2]`), all 4 floors refitted from scratch on `CAL_r` (`1.0×` `blk2mb` split): **`F2 = 9/200 (0.045, λ=0.997, oracle=0.995)`**, **`F3 = 6/200 (0.030, λ=1.029, oracle=0.685)`** — BOTH PASS!
- **Steer 27 `[WORDING]` — All 10 Items Closed:** Direct output to `results/cp0b_null_suites_final.json` + CLI recorded in JSON; max DEFF (`2.82/3.14` → `N_eff = 3,025/2,736`) & `5-Mb` median DEFF note (`1.25/1.22`) added to `PROVENANCE_AND_ESTIMANDS.md` & `SPLIT_PROTOCOL.md`; unified gene-wide `blk2mb` (`101` `CAL`, `128` `DEV` [`127`/view]) + Pangolin commit `5cf94b8db938c658391b4305cd7ce33297d44ff7` + PRO-cap bigWig header depth (`2.21M` vs `16.90M` raw counts, `7.63×` genome-wide / `~16.7×` peak-median depth → `s_lib=0.060`) logged programmatically in `pilot/cp0b_stage_assets.py` → `results/cp0b_staged_assets.json`; stale spec text (`Suites 3/4/5`, `FOUR_FLOOR_SPEC.md` §4 statistic & once-centering) aligned; exact pooled median `λ̂` implemented; block-grouped ridge CV (`blocks_cal`) added to `glm_floors.py`.

---

## 2. Final Frozen Fresh-Seed Confirmation Summary (`weft-audit-cp0b-r2-confirm-v2` on `4ea8151`)
**`GATE_A_PASS: true` — ALL 23/23 null cells PASS at `R = 200` (ZERO `R = 500` expansions needed!), ALL 6/6 Check 8 arms PASS at `R8 = 200`, ALL 2/2 Steer 26 checks PASS.**
- **`REAL` (11/11 cells, `2,200` reps):** Pooled FWER **`102 / 2,200 = 0.0464`** (`<= 0.065`), pooled median **`λ̂ = 1.0178`** (`mean = 1.0030`), max cell `13/200`, **7/7 required oracles failed** (4 reference-only low-ICC arms reported as measured).
- **`SEMI-SYNTHETIC` (12/12 cells, `2,400` reps):** Pooled FWER **`101 / 2,400 = 0.0421`** (`<= 0.065`), pooled median **`λ̂ = 1.0076`** (`mean = 1.0331`), max cell `12/200`, **12/12 required oracles failed**.

| Suite / Cell (`results/cp0b_null_suites_final.json`) | Class | $k / R$ | $\widehat{\text{FWER}}$ | $\hat\lambda$ | Oracle Role & Measured ($\widehat{\text{FWER}}$ / $\hat\lambda$) | Status |
|---|---|---:|---:|---:|---|---|
| `suite1_{gaussian, bernoulli, nb}` *(Floor-1A QR projected)* | `SEMI-SYNTHETIC` | `6, 10, 6 / 200` | `0.030, 0.050, 0.030` | `1.013, 1.005, 1.012` | `req_anti`: `1.000` (all 3) | **`PASS (3/3)`** |
| `suite2_real_encode_procap_nb_10mb` *(unadj diag `9/200`)* | **`REAL`** | `6 / 200` | `0.030` | `0.980` | `req_anti`: `1.000` / `296.4` | **`PASS`** |
| `suite3_real_splicemap_{5ss, 3ss}` *(cshift, `blk2mb C=101`)* | **`REAL`** | `12, 9 / 200` | `0.060, 0.045` | `1.012, 0.980` | `ref_only`: `0.030, 0.065` | **`PASS (2/2)`** |
| `suite3_real_harpe_dpr` (`seq_cluster`) | **`REAL`** | `10 / 200` | `0.050` | `0.992` | `ref_only`: `0.065` | **`PASS`** |
| `suite3_real_germline_100kb` (`172.8M` units, `C=785`) | **`REAL`** | `7 / 200` | `0.035` | `1.040` | `req_anti`: **`0.880` / `28.5`** | **`PASS`** |
| `suite4a_splicemap_1x` / `suite4b_harpe_4x` *(F3 unproj oracle)* | **`REAL`** | `13, 11 / 200` | `0.065, 0.055` | `1.031, 1.006` | `req_anti`: **`0.610, 1.000`** | **`PASS (2/2)`** |
| `suite4c_pangolin_f0_f1b_{floor2, floor3}` *(real `Pangolin` + `1-Mb` GC)* | **`REAL`** | `9, 6 / 200` | `0.045, 0.030` | `0.997, 1.029` | `req_anti`: **`0.995, 0.685`** | **`PASS (2/2)`** |
| `suite5_floor1a_nonlinear_trap` (`31-bp`) | `SEMI-SYNTHETIC` | `6 / 200` | `0.030` | `0.996` | `req_anti`: `1.000` / `3.28` | **`PASS`** |
| `suite6_heterosced_cpg_{gauss, t5}` (`100×` CpG) | `SEMI-SYNTHETIC` | `5, 10 / 200` | `0.025, 0.050` | `1.010, 1.013` | `req_anti`: `0.725, 0.705` | **`PASS (2/2)`** |
| `suite7a_real_dd_{loss, resid}_10mb` *(RAW UNADJUSTED, `blk2mb`)* | **`REAL`** | `7, 12 / 200` | `0.035, 0.060` | `0.875, 1.092` | `loss`: `ref_only` `0.020`; `resid`: `req_cons` **`0.000` / `0.035`** | **`PASS (2/2)`** |
| `suite7b_dd_{loss, resid}` (`ρ = 0.85, 0.95, 0.99`) | `SEMI-SYNTHETIC` | `9,9 / 12,6 / 11,11` | `0.030–0.060` | `1.003–1.028` (`resid`) | `req_cons`: `0.000` / `0.051, 0.017, 0.004` | **`PASS (6/6)`** |
| **Check 8 (`R8=200`, 3 Primary Habitats × `ord1`/`ord2`)** | `SEMI-SYNTHETIC` | `6 / 6 PASS` | `0.0×`: `0.020–0.080` | `1.0×`: `0.725–0.865` | `0.5×` ≤ `0.160` (`Δ ≥ 0.60`), `2.0× = 1.000` | **`PASS (6/6)`** |
| **Steer 26 (`Booster Null` + `block_local` Parity)** | `CAL` verify | `2 / 2 PASS` | `dR2 = -0.00010`<br>`dLL = -0.00058` | — | `max|G| = 1.69e-14`, `max|T| = 1.56e-13` | **`PASS (2/2)`** |

## 3. Known Caveats (Transparent)
- On Habitat #1 `CAL chr1`, `blk2mb` median DEFF (`1.19 / 1.17`) rises slightly to `1.25 / 1.22` at `5 Mb` (~5% median variance across `2–5 Mb`); `Suite 7a` unadjusted `10-Mb` super-block swaps directly test this residual megabase dependence and pass (`12/200`, `λ = 1.092`, pooled `REAL` median `λ = 1.018`).
- In `Check 8`, Habitat #2 (`Germline blk100kb`) tests `N = 20,000` strided `CAL chr16` accessible sites (`C = 719` blocks, `block_local_center=True`) rather than all 172.8M rows per replicate for tractability, while Suite 3b tests all 172.8M rows under the null.

---

## 4. Copy-Paste Prompt for Claude Fable (Pass 6 — `CP0b` Remediation Verification)
```text
Audit Pass 6 (`CP0b` Pass-5 remediation) on `/home/oliver/code/weft-audit` at commit `1c7053d` (`be1bb6d` → `822b02f` → `4ea8151` → `1c7053d`; `HANDOFF_CP0B_R2.md` on top).
1. Verify Pass 5 Steers 23 (run ledger `CP0B_RUN_LEDGER.md`, §1.4 amendment, halted `822b02f` commit + O.J.R. Option A), 24 (Check 8 rule & 6/6 multi-habitat arms + single `GATE_A_PASS: true` JSON), 25 (zero hard-coded oracles, circular-shift SpliceMap, unadjusted Suite 7a, Suite 2 both modes, Suite 4 Floor-3 oracle), 26 (in-fold nested-CV Booster + NB ΔLL + null, `1.69e-14` `block_local` parity, Suite 4c continuous Pangolin Floor-0 + `1-Mb` GC Floor-1B), and 27 (10 small items) are closed.
2. Inspect `4ea8151` (Floor-2 weighted Floor-1A `C_12df` QR projection in `src/weft_audit/cluster_test.py`) and `results/cp0b_null_suites_final.json` (`weft-audit-cp0b-r2-confirm-v2`, 23/23 cells at `R=200`, zero expansions).
3. Verify `VAULT_FINAL` remains sealed, `splits/SHA256SUMS.txt` is 24/24 OK, zero positive `DEV` outcomes were read, and zero Rust/AWS/GSE296340 files exist.
4. Append Pass 6 to `docs/audit/AUDIT_LOG.md` tagging any remaining steer `[BLOCKING]` or `[WORDING]` and rule whether `CP0b` clears to `CP1-T1` (100% local `DEV`-only smoke, zero AWS).
```
