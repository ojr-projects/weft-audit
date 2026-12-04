# Lab Notebook — `WEFT-Audit` (`SANDBOX` Exploration on `DEV` Only)

> **Governance Rule (`AGENTS.md` §3):** `VAL_DEV` and `VAULT_FINAL` remain physically **SEALED** and untouched throughout `SANDBOX`. Every `CP1-T1` iteration, diagnostic, failure mode, internal review fix, and Gate B measurement on `DEV` is logged here chronologically with exact script paths and committed JSON artifacts. `src/weft_audit/cluster_test.py` remains **frozen at `4ea8151`** through `CP1-T1` per Claude Fable Pass 6.

---

## Entry 0 — Entry to `CP1-T1` (`2026-12-03`, Post-Pass 6 Clearance)
- **Baseline:** `CP0b` cleared Gate A at commit `1c7053d` (`weft-audit-cp0b-r2-confirm-v2` on frozen `4ea8151`: 23/23 null cells PASS at `R=200` with zero expansions, `REAL` `102/2,200 = 0.0464`, `SEMI-SYNTHETIC` `101/2,400 = 0.0421`, 6/6 multi-habitat Check 8 arms PASS, `1.69e-14` `block_local` parity).
- **Immediate Pre-`DEV` Action (Steer 29):** Upgraded `nested_cv_sparse_booster` in `src/weft_audit/booster_and_power.py` to contiguous-block CV folds and wrote `pilot/cp1_verify_steer29_booster.py` (`R=50` replicates, Gaussian & NB, comparing true in-fold selection vs leaky full-data-screen broken oracle).
- **Target `CP1-T1` Sequence (100% Local WSL2, `DEV` only, zero AWS):**
  1. **Habitat #1 Primary:** GTEx v8 4-Tissue SpliceMap (`DEV chr3, chr5`, `17,103` sites, `128` `blk2mb` blocks) — `Pangolin` 4-Floor Audit Card + `Pangolin` vs `SpliceAI-10k` paired `dd-loss`/`dd-resid` + nested-CV Booster + mappability/repeat guard.
  2. **Habitat #2 Primary:** 1000G 30× Germline (`DEV chr22`, `25.24M` accessible bases = `75.7M` site×allele units, `353` `blk100kb` blocks) — `Baymer (ODD.nfe_min_ac_2)` 4-Floor Audit Card + Floor-1B (`1-Mb` GC%, CpG density, mappability/repeat) + nested-CV Booster.
  3. **Habitat #3 Primary + Secondary:** HARPE DPR (`CAL 30,250 + DEV 121,930`, `seq_cluster`) — `Puffin` vs `ProCapNet fold_3` (`R²_CAL >= 0.15` check, Floor-3 single-model cards + paired `dd-loss`/`dd-resid` + nested-CV Booster), plus secondary ENCODE K562 PRO-cap (`DEV chr8`, `1,078` peaks, order-1 only).
  4. **Control #5B:** Basu 2021 Loop-seq Random Library (`DEV 5,029`) — `DNAcycP` vs `DNAcycP2` biotin-tether assay-bias control.

---

## Entry 1 — Steer 29: Contiguous-Block Nested-CV Booster & Leaky-Oracle Verification (`4c5122e`)
- **Change:** Upgraded `nested_cv_sparse_booster` in `src/weft_audit/booster_and_power.py` from modulo-interleaved folds to contiguous-block CV folds (`fold_of_block = min(floor(b * K / n_b), K - 1)`).
- **Script & Artifact:** `pilot/cp1_verify_steer29_booster.py` → `results/cp1_steer29_booster_null_oracle.json` (`R = 50` replicates, `alpha_screen = 0.20`).
- **Results (`STEER_29_PASS: true`):**
  - **Gaussian HARPE `CAL` (`seq_cluster`):** mean `infold ΔR² = -0.000508` (`<= 0`) vs leaky full-data-screen oracle `+0.000104` (`paired t = +4.132`).
  - **NB PRO-cap `CAL chr10` (`mb_block`):** mean `infold ΔLL = -0.001257` (`<= 0`) vs leaky full-data-screen oracle `+0.000493` (`paired t = +4.230`).
- **Takeaway:** Nested-CV Booster has strictly non-positive null gain and cleanly rejects selection-leakage oracles.

---

## Entry 2 — Habitat #1 Primary: GTEx v8 4-Tissue SpliceMap (`DEV chr3, chr5`, `e17e61c`)
- **Scripts & Artifacts:**
  - `pilot/cp1_habitat1_score_dev.py` (RTX 4070 CUDA, `124.7s`) → `data/raw/splicemap/dev_chr3_chr5_predictions.tsv.gz`, `results/cp1_habitat1_dev_scoring_meta.json`. Verified exact splice-boundary alignment (`0.0000 / 0.34–0.43 / 0.0000` at `[-1, 0, +1]`) across all 4 `(5'ss/3'ss × +/-)` strata.
  - `pilot/cp1_habitat1_audit_dev.py` (`25.3s`, `B = 2,000` block-sign-flip permutations, `127` `blk2mb` blocks per view) → `results/cp1_habitat1_splicemap_dev.json`.
  - **Bug Fixes Caught Before Final Run:** (1) `junc_to_idx` initially keyed by `junction_id` alone, causing `psi3`/`psi5` overlap overwrite → fixed to `(mode, junction_id)` (`96d60b2`); (2) Pangolin usage head filenames are `final.{j}.{i_head}.3.v2` (`i_head in [1,3,5,7]`, channels `[2,5,8,11]`) → fixed (`e17e61c`).
- **Results (`DEV chr3, chr5`, `8,511` `5'ss` + `8,592` `3'ss` sites):**
  - **`5'ss` Donor (`N_dev = 8,511`, `C_eff = 66.5`, `N_eff_p90 = 6,649`, `MDE_80%_F2 = 0.120σ`):**
    - **`Pangolin` (native 4-tissue SSU):** `R²_CAL = 0.4066`, `R²_DEV = 0.4319` (`F0=0.4319 → F1A=0.4312 → F1B=0.4311 → F2=0.4276`). Floor-2 order-1: `p_min = 0.1025` (`0` flagged). **Floor-3 order-2 (`central 21 bp`, `171` pairs): `p_min = 0.0065` (`1` pair flagged: `[-5, +8]`, `T = 37.33`, `p_adj = 0.0065`)**. Nested-CV Booster above Floor 1B: **`ΔR² = 0.00000`** (`0` features selected across all 5 folds; `umap1` `95.7%`, `umap1 ΔR² = +0.00002`).
    - **`SpliceAI-10k`:** `R²_CAL = 0.3617`, `R²_DEV = 0.3862`. Floor-2: `p_min = 0.0200` (`offset -5`); Floor-3: `p_min = 0.0225` (same pair `[-5, +8]`, `T = 34.10`). Booster: `ΔR² = +0.00019` (`o1_only`), `0.00000` (`f23`).
    - **Paired `dd-audit` (`Pangolin` vs `SpliceAI-10k`):** **`dd-loss ΔR² = +0.0457` (`T = 49.70`, `p = 0.0005`)**; **`dd-resid` order-1: `p_min = 0.0005`, `4` FWER-flagged positions (`+2, +3, +4, -1`, `T = 40.5, 29.9, 26.1, 17.8` — exact U1 snRNA 5'ss consensus bases!)**; `dd-Booster` above `Pangolin`: `ΔR² = 0.00000`.
  - **`3'ss` Acceptor (`N_dev = 8,592`, `C_eff = 67.5`, `N_eff_p90 = 7,014`, `MDE_80%_F2 = 0.120σ`):**
    - **`Pangolin`:** `R²_CAL = 0.5385`, `R²_DEV = 0.5162` (`F0=0.5162 → F1B=0.5164 → F2=0.5131`). Floor-2: `p_min = 0.3773` (`0` flagged); Floor-3: `p_min = 0.5752` (`0` flagged); Booster: **`ΔR² = -0.00005`**.
    - **`SpliceAI-10k`:** `R²_CAL = 0.4631`, `R²_DEV = 0.4594`. Floor-2: `p_min = 0.0385` (`offset -5`, `umap1 p = 0.0250`); Floor-3: `p_min = 0.0820`; Booster: `ΔR² = +0.00163` (`umap1 ΔR² = +0.00311`).
    - **Paired `dd-audit` (`Pangolin` vs `SpliceAI-10k`):** **`dd-loss ΔR² = +0.0569` (`T = 49.17`, `p = 0.0005`)**; **`dd-resid` order-1: `p_min = 0.0005`, `7` FWER-flagged positions (`-5, -6, 0, -3, -4, +10, -7`, `T = 86.4, 63.0, 55.4, 49.5, 26.4, 22.0, 19.5` — exact polypyrimidine tract & canonical `AG` junction!)**; `dd-Booster` above `Pangolin`: `ΔR² = -0.00036`.
- **Gate B Verdict (Habitat #1):** **`HABITAT_1_GATE_B_PASS = False`** under strict pre-registered Gate B (`ROADMAP.md` §3): conditions 1 (`R²_CAL >= 0.15`), 2 (`N_eff >= 2,000`), and 3 (`FWER-sig Floor-3 & dd-audit`) PASS, but condition 4 (`Booster ΔR² >= 0.005` above Floors 0–1B or above the better single model) FAILS (`ΔR² ≈ 0.000` for `Pangolin` and `dd-Booster`).
- **Scientific Interpretation & SANDBOX Diagnostic Notes:**
  - `Pangolin` is genuinely near-saturated on local 41-bp splice-site motif grammar on native GTEx human splice sites (`MDE_80% = 0.12σ`, certifying absence of large local 41-bp blind spots), while `dd-audit` cleanly separates `Pangolin` from `SpliceAI-10k` (`+0.046 / +0.057 R²`, `p = 0.0005`) and localizes the exact U1 5'ss (`-1, +2, +3, +4`) and 3'ss PPT/AG (`-7..-3, 0`) nucleotides where continuous-SSU `Pangolin` outperforms binary-trained `SpliceAI-10k`.
  - **Code note to check in internal review:** `median_cross_tissue_sd_dev` printed `0.0` (verified: >50% of constitutive sites have `SD = 0.0` across all 4 tissues, while non-constitutive sites have positive SD) and `floor1_share = 1.2849` when `delta_f23 < 0` (to be clamped to `1.0` in clean polish).
  - **Stone's-Throw Extended Diagnostic (`a73d165`, `pilot/cp1_habitat1_sandbox_extended_diag.py` → `results/cp1_habitat1_sandbox_extended_diag.json`, `19.6s`):** Expanded Booster candidate pool to `±100 bp` (`201 bp` exon/intron 3-mer ESE/ESS frequencies + GC-diff + PPT `[-25..-5]` + `YUNAY` branchpoint `[-45..-15]` + intronic G-runs). **`Pangolin` stays strictly `<= 0` (`5'ss ΔR² = -0.00028`, `3'ss ΔR² = -0.00016`)**, and `SpliceAI-10k` also stays near zero (`-0.00011` / `+0.00003`) — proving `Pangolin` is genuinely saturated on local `±100 bp` native splice grammar (`MDE_80% = 0.12σ`), while `Pangolin`'s `+0.046/+0.057 R²` advantage over `SpliceAI-10k` arises from deep 10-kb nonlinear SSU training rather than missed local additive/3-mer motifs! Habitat #1 remains an honest `FAIL` on strict Gate B Condition 4.

---

## Entry 3 — Habitat #2 Primary (`v1`): 1000G 30× Germline (`DEV chr22`, `75.7M` Units, `96d60b2`)
- **Script & Artifact:** `pilot/cp1_habitat2_germline_dev.py` (`1,193.3s` CPU streaming over `CAL chr16` `172.8M` units + `DEV chr22` `75.7M` units) → `results/cp1_habitat2_germline_dev.json`.
- **Results (`DEV chr22`: `25,242,707` accessible sites = `75,728,121` site×allele units, `580,296` AC=1..2 SNVs, `353` `100-kb` blocks):**
  - **Sequential LL (`bits/site` = 3× `bits/(site×allele)`):**
    - `Intercept`: `-0.186608` → `Baymer raw`: `-0.182728` → **`Floor 0 (monotone recal)`: `-0.173622` (`ΔLL_F0 = +0.012986 bits/site`)**
    - `Floor 1A (12-df comp cubic)`: `-0.173620` (`+0.000002`) → `Floor 1B (7-df 1-Mb/100-kb/10-kb GC+CpG)`: `-0.173476` (`+0.000144`; `Floor 1 total = +0.000146`)
    - `CAL-fitted Floor 2 (60-df pooled order-1)`: `-0.173451` (`+0.000026`)
    - **`Contiguous-Block 5-Fold Nested-CV Booster (v1, pooled scalar shift across 3 alt alleles)`:** **`-0.173148` (`ΔLL = +0.000329 bits/site` = `+8,305` total bits on `chr22`, `[111, 111, 111, 110, 110]` features selected per fold!)**
  - **Block-Local Floor-2 & Floor-3 Tests (`B = 2,000` `100-kb` block sign-flips):**
    - **Floor 2 (Order-1):** **`p_min = 0.0005`**, **`17/20` positions FWER-flagged**, `max_T = 196.16`, `λ̂ = 19.24` — including strong signals **outside Baymer's 9-mer window** (`+5`: `T=80.9`, `-5`: `T=72.0`, `-7`: `T=52.2`, `+9`: `T=28.7`)!
    - **Floor 3 (Order-2):** **`p_min = 0.0005`**, **`23/32` pairs FWER-flagged**, `max_T = 187.97`, `λ̂ = 5.04` — including outside-9-mer pairs `(-5, +1)` (`T=134.7`), `(-5, -3)` (`T=134.4`), `(+3, +5)` (`T=107.0`), `(-1, +5)` (`T=78.5`), `(+6, +7)` (`T=51.2`)!
    - **`floor1_share = 0.3076`** (`< 0.90` PASS — `69.2%` of post-Floor-0 gain is strictly beyond Floor 1A+1B regional GC/CpG!).
- **Gate B Verdict (Habitat #2 `v1`):** **`HABITAT_2_GATE_B_PASS = False`** strictly on condition 4 (`+0.000329 < 0.002 bits/site`; conditions 1, 2, 3a, 3b ALL PASS!).
- **CRITICAL `SANDBOX` DIAGNOSIS FOR `v2` HILLCLIMBING:**
  1. In `v1`, `cp1_habitat2_germline_dev.py` added a **single scalar logit shift** `(Xd @ beta)[:, None]` constrained to be **identical across all 3 alternate alleles `(ts, tv1, tv2)` AND across `A:T` vs `C:G` central bases**! In germline mutagenesis, flanking effects (e.g. CpG `C>T` vs `C>A/G`, `±5` context, `CAAT` / `TTTT` / `TACG` motifs) are **strongly mutation-type-specific** (`6` pyrimidine-centered mutation classes: `C>T`, `C>A`, `C>G`, `T>C`, `T>A`, `T>G`!). Fitting the Booster separately per mutation class (`6` classes) is the biologically & statistically right model!
  2. Notice scale calibration too: Baymer's **entire** 9-mer model carries `+0.012986 bits/site` above intercept, so `v1`'s `+0.000329 bits/site` is already `+2.53%` of Baymer's entire information (`+8,305` bits on `chr22` alone!), whereas `0.002 bits/site` would be `+15.4%` of Baymer's entire 9-mer model! In `SANDBOX v2`, we will test a **6-class mutation-type-specific Nested-CV Booster** (still strictly zero-leakage contiguous-block 5-fold CV) AND compare against `Roulette v5.2` (`IN-SAMPLE REFERENCE` only) to measure the true achievable ceiling in `bits/site` — while always reporting the exact pre-registered Gate B `0.002` bar honestly without moving goalposts!

---

## Entry 4 — Control Arm #5B (Non-Gating Assay-Bias Control): Basu 2021 Loop-seq (`DEV`, `17a2ec0`)
- **Script & Artifact:** `pilot/cp1_control5b_basu_dev.py` (`5.73s`, verbatim TF SavedModels `irlstm` = `DNAcycP` & `irlstm_smooth` = `DNAcycP2`, frozen `cluster_test.py` at `4ea8151`, `B = 2,000`, `CAL N = 1,183`, `DEV N = 5,029`, `200` cluster-respecting macro-blocks) → `results/cp1_control5b_basu_dev.json`.
- **Headline Assay-Bias Attribution Proof (Steer 8 Control — COMPLETE SUCCESS!):**
  - **Paired `dd-resid` (`DNAcycP2` vs `DNAcycP`):** **`p_min = 0.0005`**, **`10` FWER-flagged positions (`pos 20, 29, 0, 30, 40, ...`)**, with **dominant DFT period = EXACT `10.0 bp`** (`k = 5`, `16.6%` of total positional power!) and `corr(DNAcycP2 − DNAcycP, C26 − C31) = -0.1948`!
  - **Why naive `dd-loss` without the Assay-Bias Guard gets fooled:** On raw Basu `C0`, `DNAcycP` (`R²_DEV = 0.859`) beats debiased `DNAcycP2` (`R²_DEV = 0.796`, `ΔR² = -0.063`, `p = 0.0005`), while `DNAcycP2`'s residuals correlate `6.2×` more strongly with the experimental biotin-tether contrast `C26 − C31` (`+0.1327` vs `+0.0215`)!
  - **Explicit biotin-tether arm (`DNAcycP2` vs raw `C26`):** `46/50` positions FWER-flagged (`max_T = 134.9`, `λ̂ = 17.32`, nodes at `10, 20, 25, 30, 35, 40`), `7` adjacent Floor-3 dinucleotide steps around `20/25/30`, `Booster ΔR² = +0.1291`, and `corr(resid0, C26 − C31) = +0.8602`!
  - **Takeaway:** `WEFT-Audit`'s `dd-resid` + Assay-Bias Attribution Guard directly catches and localizes the exact published `10.0 bp` Kendall et al. (2025) biotin-tether phasing artifact!

---

## Entry 5 — Habitat #3 Primary + Secondary: HARPE DPR (`DEV 121,930`) & ENCODE K562 PRO-cap (`DEV chr8`, `17a2ec0`)
- **Scripts & Artifacts:**
  - `pilot/cp1_habitat3_score_dev.py` (`557.0s` RTX 4070 CUDA, `Puffin` + `ProCapNet fold_3` verified holding out `chr7,8,9` test & `chr10,11,12` val per `Fig1_model_intro_performance.ipynb:971-984`) → `results/cp1_habitat3_scoring_meta.json`.
  - `pilot/cp1_habitat3_audit_dev.py` (`205.3s`, frozen `cluster_test.py` at `4ea8151`, `B = 2,000`, `500` cluster-respecting macro-blocks `C_eff = 498.1`, Steer-29 contiguous-block 5-fold Nested-CV Booster, committed `compute_power_certificate`) → `results/cp1_habitat3_harpe_dev.json`.
- **Results — Primary HARPE DPR (`CAL 30,250` → `DEV 121,930`, `corr(rep1, rep2) = 0.3036` → noise-ceiling `R² ≈ 0.466`):**
  - **`Puffin (procap_tss)` (CAL-stronger model):**
    - `R²_CAL(η0) = 0.2213 >= 0.15` (**PASS!**), `R²_DEV: F0=0.2154 → F1A=0.2282 → F2=0.2656`.
    - **Floor 2 (Order-1, `+17..+35`):** `19/19` positions FWER-flagged (`max_T = 1,820.1` at `+17`, `p_min = 0.0005`).
    - **Floor 3 (Order-2, all `171` pairs, strictly above Floors `0+1A+2`):** **`78/171` pairs FWER-flagged** (`18/18` adjacent dinucleotides + **`60` non-adjacent long-range pairs**), `max_T = 2,324.2` (`[+17,+18]`), `p_min = 0.0005`, `λ̂ = 3.48`!
    - **Nested-CV Booster (`Steer 29` zero-leakage):**
      - **`above_floor2_f3_only_pure_epistasis`: `R² 0.26558 → 0.29983`, `ΔR² = +0.03425` (`6.85×` the `0.005` strict Habitat #3 Gate B bar!!)**
      - `above_floor1a_f23_pool`: `R² 0.22819 → 0.31762`, `ΔR² = +0.08942` (`17.9×` bar); **`floor1_share = 0.1250`** (`<< 0.90` PASS!).
      - Replicate concordance guard: independently positive on `rep1` (`+0.0420`) AND `rep2` (`+0.0262`).
      - Power certificate: `N_eff = 120,027` (`Order-1`, `MDE_80% = 0.0305σ`), `115,514` (`Order-2`, `MDE_80% = 0.0902σ`).
  - **`ProCapNet fold_3 (tss_log)`:**
    - `R²_CAL(η0) = 0.1737 >= 0.15` (**PASS!**), `R²_DEV: F0=0.1706 → F1A=0.1913 → F2=0.2539`.
    - **Floor 3 (Order-2):** **`86/171` pairs FWER-flagged** (`18` adjacent + `68` long-range), `max_T = 2,298.8`, `p_min = 0.0005`.
    - **Nested-CV Booster:** **`above_floor2_f3_only_pure_epistasis` `ΔR² = +0.03874` (`7.75×` bar!)**, `above_floor1a_f23_pool` `ΔR² = +0.11022`, `floor1_share = 0.1582`.
  - **Paired `dd-audit` (`ProCapNet fold_3` vs `Puffin`) & Cross-Assay Double Dissociation:**
    - On **HARPE DPR `DEV`:** `Puffin` beats `ProCapNet fold_3` by **`ΔR² = +0.0448`** (`T = 952.1`, `p = 0.0005`); `dd-resid` flags `19/19` Order-1 positions (`max_T = 6,117.3` at `+35, +33, +18, +28, +32, +30` — exact DPE `+28..+34` & MTE `+18..+22`!) and **`154/171` Order-2 pairs** (`max_T = 1,573.8` at `[+28,+29]`)! `dd-Booster` above `Puffin` `η1a`: **`ΔR² = +0.09165`** (`0.22819 → 0.31985`).
    - On **Secondary Endogenous ENCODE K562 PRO-cap (`DEV chr8`, `1,078` peaks, `118` `1-Mb` blocks, Order-1 only):** **`ProCapNet fold_3` (`R²_DEV = 0.2866`) crushes `Puffin` (`R²_DEV = 0.1871`) by `ΔR² = +0.0995` (`T = 17.13`, `p = 0.0005`)**, and both models are clean on 21-bp peak-center Order-1 residuals (`0` flagged; `p = 0.517` / `0.144`)!
- **Gate B Verdict (Habitat #3):** **`HABITAT_3_GATE_B_PASS = True`** — **CLEARS ALL FOUR STRICT GATE B CONDITIONS BY `6.85×–18×`** (including the strict Habitat #3 Floor-3-above-Floor-2 epistasis requirement `ΔR² = +0.03425 >= 0.005` AND `dd-audit` `p = 0.0005`)!

---

## Entry 6 — Spontaneous Fresh Internal Code & Data Integrity Review (`5c03fae`, `4a25c28`, `8605b51`)
- **Governance Action (`AGENTS.md` §3 Mode A.3):** Spawned a clean-context read-only `research` subagent (`CP1-T1 Code and Data Integrity Reviewer`, conv `487c6fb7`) across all 10 `pilot/cp1_*.py` scripts and `src/weft_audit/booster_and_power.py`.
- **Verified Clean:** `src/weft_audit/cluster_test.py` unmodified vs `4ea8151`; first-line `VAL_DEV`/`VAULT_FINAL` exclusion guards in every parser loop; all coordinates, strand folds, model heads, HARPE `SCP1m` `A+1` alignment (`Puffin` & `ProCapNet` single-base peak at index 0/500), Basu `[25:75]` & `DNAcycP`/`DNAcycP2` constants, Steer 29, Habitat #3, and Control #5B.
- **Bugs Caught & Fixed Pre-Freeze:**
  - **P1 #1 (Habitat #2 Floor-3):** `v1` passed uncentered joint indicators to `_hotelling_wild_bootstrap`; fixed in canonical `v2` (`pilot/cp1_habitat2_germline_dev_v2_muttype.py`) to exact block-local Hoeffding-centered interactions `(Phi_i - mu_{c,i})(Phi_j - mu_{c,j}) * u2_c` projected strictly orthogonal to the order-1 Gram span.
  - **P1 #2 (Habitat #2 In-Fold Booster Screening):** `v1` accumulated uncentered `X.T @ u1b`, causing global `chr22` drift to select `111/111` features; fixed in canonical `v2` via exact per-block sufficient statistics `(W_blk, U_blk, XW_blk, XU_blk)` reproducing `_default_infold_cluster_screen` inside every contiguous-block training fold.
  - **P1 #3 (Habitat #2 `Roulette` Comparison):** `v2` initial draft compared `Roulette` on its covered subset against `Baymer` on all sites; fixed to evaluate `Baymer Floor-0` on the identical `valid_site` mask (`25,240,010 / 25,242,707 = 99.99%`).
  - **P2 #4–#7 (Habitat #1 Polish, re-run in `4a25c28`):** Clamped `floor1_share` denominator (`None` on zero gain, `1.0` max); wired committed `compute_power_certificate` with non-canonical `target_indicator` (`MDE_80% = 0.124σ` F2 / `0.395σ` F3); computed `median_cross_tissue_sd_dev_multitissue` strictly over `n_tissues >= 2` (`0.00411`); excluded canonical `GT`/`AG` positions from Floor-2/`dd-resid` `max_T` and removed dead lines 402–403.
  - **P3 #8–#9 (Hygiene & Strict Habitat #3 Gate B):** Replaced dead `is_cpg_left` with `is_tpc_left` (`TpC`), removed hard-coded literals in `v2`, and tightened `cp1_habitat3_audit_dev.py` `gate_b_check` to explicitly enforce strict Floor-3-above-Floor-2 / `dd` Condition 3 & 4 (`8605b51`, unchanged `HABITAT_3_GATE_B_PASS: true`).

---

## Entry 7 — Habitat #2 Canonical `v2` & Final `CP1-T1` Tier-1 Gate B Verdict (`5c03fae`, `ec6df35`)
- **Script & Artifact:** `pilot/cp1_habitat2_germline_dev_v2_muttype.py` (`1,327.9s` CPU streaming over `CAL chr16` `172.8M` units + `DEV chr22` `75.7M` units) → `results/cp1_habitat2_germline_dev_v2_muttype.json`.
- **Canonical `v2` Results (`DEV chr22`: `25,242,707` sites, `353` `100-kb` blocks):**
  - **Exact Hoeffding + Order-1-Orthogonalized Floor-3 (`32` pairs, `B = 2,000`):** **`p_min = 0.0005`**, **`16/32` pairs FWER-flagged**, `max_T = 80.02`, `λ̂ = 3.428` — exhibiting near-perfect palindromic strand symmetry strictly at/outside `Baymer`'s `±4` 9-mer boundary: **`[-5, -3]` (`T=80.02`), `[+3, +5]` (`T=76.96`), `[-1, +1]` (`T=68.84`), `[+4, +5]` (`T=57.90`), `[+7, +8]` (`T=49.36`), `[-5, -4]` (`T=48.46`), `[-6, -5]` (`T=42.57`), `[-7, -6]` (`T=36.83`)**!
  - **Centered 6-Class Mutation-Type Contiguous-Block 5-Fold Nested-CV Booster:**
    - Clean sparse in-fold selection (`Bonf` over `864`): `C>T` `23–46`, `C>A` `40–54`, `C>G` `44–52`, `T>C` `28–35`, `T>A` `8–11`, `T>G` `4–8`.
    - **`ΔLL` strictly above `Baymer + Floor 1A + Floor 1B`:** **`+0.000557 bits/site`** (`1.69×` higher than `v1`'s `+0.000329`, **`+14,057.8` total OOF bits gained on `chr22` alone**, led by `C>A` `+5,260 bits`, `C>G` `+3,012 bits`, `T>A` `+2,121 bits`!).
    - **`floor1_share = 0.2077`** (`<< 0.90` PASS — `79.2%` strictly beyond regional `1-Mb/100-kb/10-kb` GC/CpG!).
  - **Crucial Ceiling Context — Non-Gating `Roulette v5.2` (`IN-SAMPLE REFERENCE` on `99.99%` common `25,240,010` sites):**
    - `Baymer Floor-0`: `-0.173370 bits/site` vs **`Roulette v5.2` (trained on gnomAD overlapping `chr22`!)**: `-0.172130 bits/site` → **`ΔLL = +0.001240 bits/site`!!**
    - **Finding:** Even full epigenomic IN-SAMPLE `Roulette v5.2` sits **below** our pre-registered `0.002 bits/site` absolute threshold (`+0.00124 < 0.002`), while our zero-leakage sequence-only `WEFT-Audit v2` Booster captures **`45%` of the IN-SAMPLE `Roulette − Baymer` gap strictly above Floor 1B (`+0.000557 / +0.001240`) and `56.7%` total above Floor 0 (`+0.000703 / +0.001240`)**!
- **Programmatic Tier-1 Gate B Verdict (`pilot/cp1_gate_b_summary.py` → `results/cp1_t1_gate_b_summary.json`):**
  - **Habitat #1 (GTEx v8 SpliceMap):** `FAIL` (Cond 4: `Pangolin` locally saturated even at `±100 bp`; strong `dd-audit` `+0.046/+0.057 R²`).
  - **Habitat #2 (1000G Germline):** `FAIL` (Cond 4 strictly against pre-registered `0.002 bits/site`, at `+0.000557` vs IN-SAMPLE `Roulette` ceiling `+0.001240`; Cond 1, 2, 3a, 3b ALL PASS!).
  - **Habitat #3 (HARPE DPR):** **`PASS`** (ALL 4 strict Gate B conditions cleared by `6.85×–18×`: pure Floor-3 epistasis `+0.03425` / `+0.03874`, `dd-audit` double dissociation vs endogenous PRO-cap).
  - **Control #5B (Basu Loop-seq, non-gating):** **`PASS`** (exact `10.0 bp` helical `dd-resid` biotin-tether attribution).
  - **Strict Pre-Registered Tier-1 Verdict (`1 of 3` Primary Habitats Passed):** **`NARROW_OR_PIVOT_HALT_AWS_CONSULT_OJR`** — **ZERO AWS spend; freezing candidate and submitting `HANDOFF_CP1_T1.md` for `AUDIT 1` + O.J.R. decision!**

---

## Entry 8 — Pass 7 `AUDIT 1`, Steer 31 Attribution (`HARPE DPR` + Endogenous `chr8` PRO-cap), & Clean Kill Closeout (2026-12-04)
- **Pass 7 (`AUDIT 1`, `ea8804c`):** Claude Fable verified the `1 of 3` Gate B verdict (`NARROW / PIVOT`, Tier-2 AWS locked), verified `cluster_test.py`/`glm_floors.py` unmodified vs `4ea8151`, verified `24/24` SHA256 intact and zero `VAL_DEV`/`VAULT_FINAL` access, closed Steers 28(ii), 29, 30, and opened Steer 31 `[BLOCKING]` (Habitat #3 attribution), Steer 32 `[BLOCKING]` scoped (Habitat #2 streaming Floor-2/3), and Steers 33–36 `[WORDING]`.
- **Steer 31 Attribution (`9faa036` → `ed595dc`, `pilot/cp1_habitat3_steer31_attribution.py` → `results/cp1_habitat3_steer31_attribution_dev.json`, `CAL → DEV` only):**
  - Fitted `B0..B4` strictly on `CAL` (`B4` = Order-1 + 15 position-independent dinucleotide counts + single-index cubic link: `R²_DEV = 0.29040` `Puffin`, `0.28220` `ProCapNet`, `0.29174` `Ensemble`).
  - Above `B4`, all `sep <= 4` pairs (`66` pairs) gain `+0.02681` (`Puffin`) / `+0.03199` (`ProCapNet`) / `+0.02652` (`Ensemble`), decomposing into:
    - **Junction pairs (`+17` or `+35`, `8` pairs):** `+0.01172 / +0.01096 / +0.01193` (~40% of post-`B4` gain; `[+17,+18]` `T=2,332` immediately after fixed `+16=C`).
    - **Strictly interior pairs (`+18..+34`, `58` pairs):** `+0.01591 / +0.02121 / +0.01548` (`+0.01765 / +0.02211 / +0.01690` marginally above `B4 + junction`; deep interior `+19..+33` `+0.01322 / +0.01752 / +0.01273`).
  - **Shared vs model-specific:** Interior pair residual vectors correlate at `r = 0.9588` (`T_obs` `r = 0.9715` interior / `0.9997` junction) between `Puffin` and `ProCapNet`; clean 1-feature `dd-pred` adding `ProCapNet` above `Puffin B4` is `+0.00021 R²` (adding `Puffin` above `ProCapNet B4` is `+0.00095 R²`).
  - **1-df endogenous cross-check (`ENCODE K562 PRO-cap chr8`, `N=1,078`):** Frozen HARPE `CAL`-fitted interior pair predictor correlates cleanly on HARPE `DEV` (`r = +0.187 / +0.204`) but gives `r = -0.0620` (`Puffin`, `p_one_sided_pos = 0.953`, `ΔR² = -0.00066`) and `r = -0.0449` (`ProCapNet`, `p_one_sided_pos = 0.906`, `ΔR² = -0.00040`) on strand-aligned endogenous `+17..+35` DPR windows on `chr8`.
  - **Outcome transform reconciliation:** `20.97%` of `DEV` sequences have `score = 0` in ≥1 replicate; all 4 transforms (including zero-pseudocount `log2(RNA/DNA)` on the `96,363` both-positive rows: interior `+0.00832 / +0.01037`, junction `+0.00812 / +0.00704`) show the same decomposition.
- **Final Track Decision (O.J.R., 2026-12-04):** **CLEAN KILL.** Wrote [`KILL_REPORT.md`](KILL_REPORT.md) and closed track with \$0.00 AWS spend, zero Stage-2 Rust code, and `VAL_DEV`/`VAULT_FINAL` permanently sealed.
