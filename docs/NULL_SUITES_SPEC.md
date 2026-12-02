# Hostile Null Suites & Power-Certificate Validation Specification — `WEFT-Audit`

*Pre-CP0 Lock (2026-12-02) addressing Fable Pass 1 Steers 5 and 6. No `CP0b` estimator or null-suite code may be written until Fable signs off on this specification.*

---

## 1. Universal Calibration Rules & Zero-Grey-Zone Decision Boundaries
1. **Strict Provenance Labelling (`AGENTS.md` §2.5):** Every suite below is explicitly labelled **`REAL`** (real genomic sequences + real exchangeable/replicate outcomes — the **only** class permitted to support calibration claims), **`SEMI-SYNTHETIC`** (real genomic sequences + planted response/variance mechanism — adversarial trap or power validation tests), or **`SYNTHETIC`** (prohibited for calibration claims).
2. **Replicate Count & Exact Clopper–Pearson Decision Rule (Zero Grey Zone):**
   - Run **$R = 200$** independent null replicates per suite at nominal Westfall–Young FWER $\alpha = 0.05$ ($B = 500$ block permutations per replicate; $B = 1,000$ for borderline checks).
   - Let $k$ be the number of replicates with $\min_S p_{\text{adj}}(S) \le 0.05$, and $\hat p = k / 200$:
     - **`PASS`:** $\hat p \le 0.065$ ($k \le 13 / 200$; exact 95% Clopper–Pearson CI $[0.035, 0.109]$ includes $0.05$) **AND** pooled median/chi-square inflation factor $\hat\lambda \in [0.95, 1.08]$ **AND** the named broken oracle fails with $\hat p_{\text{oracle}} \ge 0.50$ ($k_{\text{oracle}} \ge 100 / 200$).
     - **`REPAIR / EXPAND` ($\hat p \in (0.065, 0.080]$, i.e., $k \in \{14, 15, 16\}/200$):** Does **NOT** pass. Either double replicates to $R = 400$ (passing ONLY if $\hat p_{400} \le 0.060$, $k \le 24 / 400$) or repair the estimator and rerun cleanly from scratch.
     - **`HARD KILL`:** If any **`REAL`** exchangeable genomic null suite (Suites 2, 3, 4, or 7-real) or adversarial trap suite (Suites 1, 5, 6) exceeds **$\hat p > 0.080$** ($k \ge 17 / 200$; exact lower 95% CI bound $> 0.05$, rejecting true $\text{FWER} \le 0.05$ at one-sided $p < 0.025$) after at most two bounded repair cycles $\implies$ **STOP & KILL** (`KILL_REPORT.md`; never ship an uncalibrated auditor).
3. **Mandatory Oracle-Fail Proof (`AGENTS.md` §2.5):** Every single suite (Suites 1–7 + Check 8) MUST run a named **broken/naive oracle** on the exact same $R$ replicates and prove it fails ($\hat p_{\text{oracle}} \ge 0.50$). A null suite whose oracle does not fail is invalid and cannot pass `CP0b`.

---

## 2. The 7 Hostile Null Suites + `MDE_80%` Planted-Effect Check

### Suite 1 — Miscalibrated-Link Null Across All 5 GLM Families
- **Class Label:** `SEMI-SYNTHETIC` *(real hg38 `chr22` sequences; monotone-warped null predictions; adversarial link-trap test — NOT used alone for real-data calibration claims)*.
- **Data Source:** Real 21-bp windows sampled from accessible `chr22` (`umap k50 == 1.0`, $N_{\text{CAL}} = 10{,}000$, $N_{\text{DEV}} = 10{,}000$).
- **Exact Construction:** For each of the 5 GLM families (**Gaussian+SE, Bernoulli, Poisson, NB, Beta-Binomial**), define a true linear predictor $\eta_i^*$ driven by a known scalar score $s_i$ (e.g., local GC/sequence score), generate $y_i$ from the family given $\eta_i^*$ (with known sequence-independent residual noise), and hand the auditor a **monotonically miscalibrated** prediction $\hat f_{\text{raw}}(x_i) = \psi(\eta_i^*)$ (e.g., cubic/power/probit-logit distortion $\psi(z) = z + 0.4 z^3$ or wrong scale/offset). Conditioned on $s_i$, $y_i$ has **zero** remaining sequence dependence.
- **Replicates & Pass Bound:** $R = 200$ per family; full Floor 0–3 auditor MUST achieve $\hat p \le 0.065$, $\hat\lambda \in [0.95, 1.08]$.
- **Named Oracle-Fail Check:** Disable Floor-0 monotone recalibration (feed $\hat f_{\text{raw}}$ directly into score residuals) $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$ in every family.

### Suite 2 — Overdispersed Real ENCODE Count Null (Biological Replicate-vs-Replicate)
- **Class Label:** **`REAL`** *(real human genomic sequences + real ENCODE biological replicate counts; primary NB calibration suite)*.
- **Data Source:** Real ENCODE K562 PRO-cap (`ENCSR261KBX` biological Replicate 1 vs Replicate 2) and/or ENCODE K562 ATAC-seq biological Replicate 1 vs Replicate 2 strictly on **`CAL` and `DEV` splits only** (`splits/SPLIT_PROTOCOL.md`; `VAL_DEV` and `VAULT_FINAL` strictly excluded by first-line parser guard!).
- **Exact Construction:** At every real peak/window $i$ on `CAL`/`DEV`, randomly swap `(Rep 1, Rep 2)` labels independently per independent 1-Mb block (making $\mathbb{E}[y_i \mid \hat f_i, x_i]$ identical across the two replicates by biological symmetry, while preserving 100% of real sequence composition, real NB overdispersion $\alpha$, real library-size depth heterogeneity, and real spatial correlation!). Use Rep A as the predictor $\hat f(x_i)$ (recalibrated on `CAL` via Floor 0 with NB dispersion $\hat\alpha$ fitted on `CAL`) and Rep B integer counts as $y_i$.
- **Replicates & Pass Bound:** $R = 200$ random block-level `(Rep 1 ↔ Rep 2)` orientation flips; NB GLM + block-clustered Floor 2/3 MUST achieve $\hat p \le 0.065$, $\hat\lambda \in [0.95, 1.08]$.
- **Named Oracle-Fail Check:** Replace NB Fisher weights $w_i = \hat\mu_i / (1 + \hat\alpha\hat\mu_i)$ with naive Poisson weights $w_i = \hat\mu_i$ (and/or Wald $z$) $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$.

### Suite 3 — Real-Genome LD / Gene-Clustered Exchangeable Null
- **Class Label:** **`REAL`** *(real hg38 sequences + real exon/LD block structure; primary cluster-calibration suite)*.
- **Data Source:** Real MFASS exon blocks on `chr3, chr5` (`exon_id` clusters) AND real accessible `chr22` 1-Mb LD blocks (`mb_block` clusters).
- **Exact Construction:** Assign each block $c$ a real block-level random phenotype shift $b_c$ drawn from the empirical distribution of real exon/block-mean residuals (inducing realistic intra-exon / intra-LD-block correlation ICC $\in [0.25, 0.50]$), while shuffling block assignments across exchangeable blocks so true sequence-to-residual association is identically zero.
- **Replicates & Pass Bound:** $R = 200$; cluster-aware `--block-col` stratified permutations MUST achieve $\hat p \le 0.065$, $\hat\lambda \in [0.95, 1.08]$.
- **Named Oracle-Fail Check:** Run naive site-level i.i.d. permutations (ignoring `--block-col`) $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$.

### Suite 4 — Refit-Variance (`1 + n_DEV / n_CAL`) Real-Data Bootstrap Null *(Restored per Steer 6!)*
- **Class Label:** **`REAL`** *(real sequences + exchangeable real outcomes split at exact habitat `n_DEV / n_CAL` ratios)*.
- **Data Source:** Real MFASS (`chr1` vs `chr3,5`, ratio $n_{\text{DEV}} / n_{\text{CAL}} \approx 1.2$), HARPE (`10% CAL` vs `40% DEV`, ratio $n_{\text{DEV}} / n_{\text{CAL}} = 4.0$), and `chr22` subsamples (sweeping $n_{\text{DEV}} / n_{\text{CAL}} \in \{1.0, 2.0, 4.0\}$).
- **Exact Construction:** In each replicate $r = 1,\dots,200$, draw an exchangeable null partition `(CAL_r, DEV_r)` from real data with zero true signal beyond a shared baseline, **refit all three nuisance stages (Floor 0, Floor 1A/1B, Floor 2) from scratch on `CAL_r`**, freeze them, and run Floor-2 and Floor-3 hypothesis tests on `DEV_r`. Directly measures whether cumulative estimation noise from 3 fitted stages leaks into `DEV_r` FWER.
- **Replicates & Pass Bound:** $R = 200$ per ratio; regularized `CAL` fits + within-stratum Hoeffding order-1 re-centering inside `DEV` permutations MUST achieve $\hat p \le 0.065$, $\hat\lambda \in [0.95, 1.08]$ even at $n_{\text{DEV}} / n_{\text{CAL}} = 4.0$.
- **Named Oracle-Fail Check:** Fit unregularized full-window order-1 Floor-2 model on `CAL_r` at $n_{\text{DEV}} / n_{\text{CAL}} = 4.0$ WITHOUT within-stratum order-1 re-centering inside `DEV` permutations (or evaluate naïve unadjusted plug-in Wald variance ignoring $1 + n_{\text{DEV}} / n_{\text{CAL}}$) $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$.

### Suite 5 — Floor-1A Raw-Scale Nonlinear-Additive Trap Null (`weft-microbe` Arm 1B Defense)
- **Class Label:** `SEMI-SYNTHETIC` *(real hg38 `chr22` 31-bp sequences + planted interaction-free nonlinear response; adversarial trap test)*.
- **Data Source:** Real accessible `chr22` sequences ($N_{\text{CAL}} = 10{,}000$, $N_{\text{DEV}} = 10{,}000$, $L = 31$ bp).
- **Exact Construction:** Generate strictly interaction-free nonlinear-additive data on the raw scale:
  $$y_i = \exp\!\left(0.35 \cdot G_{\text{count}}(x_i) + \sum_{k=1}^{31} \beta_k \mathbb{1}[x_{i,k} = G]\right) + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2)$$
  where true pairwise epistasis on the natural link scale is **identically zero**!
- **Replicates & Pass Bound:** $R = 200$; full sequential Floor 0 → 1A (composition cubic) → 1B → 2 (link-additive) → Floor-3 test MUST produce **null FWER $\hat p \le 0.065$** on Floor 3.
- **Named Oracle-Fail Check:** Run raw-scale order-2 WEFT skipping Floor-0 link transform and Floor-1A composition cubic $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$ (reproducing the `weft-microbe` Arm 1B false-positive flood!).

### Suite 6 — Within-Stratum Heteroscedasticity Null (`weft-epidemiology` FWER `0.538` Defense)
- **Class Label:** `SEMI-SYNTHETIC` *(real hg38 `chr22` sequences + sequence-dependent variance, zero mean effect; adversarial exchangeability-violation test)*.
- **Data Source:** Real accessible `chr22` sequences ($N_{\text{CAL}} = 10{,}000$, $N_{\text{DEV}} = 10{,}000$, $L = 21$ bp).
- **Exact Construction:** Zero mean effect ($\mathbb{E}[y_i \mid x_i] = 0$ identically), but realistic $4\times$–$5\times$ sequence-driven residual variance contrast within each $\hat f$ stratum:
  $$y_i \sim \mathcal{N}\!\left(0,\; \sigma_0^2 \exp\!\left(2.2 \cdot (\text{GC}_i - 0.5)\right)\right)$$
  (plus heavy-tailed $t_5$ sensitivity check). Tests the exact failure mode that broke `weft-epidemiology` at FWER `0.538`!
- **Replicates & Pass Bound:** $R = 200$; cluster-sandwich studentized / wild-bootstrap Floor 2 & Floor 3 MUST achieve $\hat p \le 0.065$, $\hat\lambda \in [0.95, 1.08]$.
- **Named Oracle-Fail Check:** Run non-studentized / homoscedastic score permutation statistic (assuming $\operatorname{Var}(u_i \mid x_i) = \text{const}$ within stratum) $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$.

### Suite 7 — Correlated-Model Paired `dd-audit` Null (Sweep $\rho \in \{0.85, 0.95, 0.99\}$)
- **Class Label:** **`REAL` + `SEMI-SYNTHETIC`** *(real sequences & real outcomes; paired correlated predictors swept up to $\rho = 0.99$ matching real `SpliceAI`/`Pangolin` correlation)*.
- **Data Source:** Real MFASS (`chr3,5`) and real `chr22` sequences with real outcomes $y_i$.
- **Exact Construction:** Construct two exchangeable models $\hat f_A, \hat f_B$ with matched accuracy and pairwise correlation swept across $\rho \in \{0.85, 0.95, 0.99\}$ (plus a **real-model flip null** where `SpliceAI` and `Pangolin` predictions on `CAL = chr1` are randomly swapped per block $c$ with probability $0.5$, preserving exact empirical $\rho_{\text{obs}}$ while forcing $\mathbb{E}[\Delta\ell_i] = 0$!). Test both **`dd-loss`** and **`dd-resid`**.
- **Replicates & Pass Bound:** $R = 200$ per $\rho$ level (and real-swap null); synchronized block permutations $\pi^{(r)}$ MUST achieve $\hat p \le 0.065$, $\hat\lambda \in [0.95, 1.08]$ across the entire range up to $\rho = 0.99$.
- **Named Oracle-Fail Check:** Run **unsynchronized** (independent) permutations $\pi_A^{(r)} \ne \pi_B^{(r)}$ for `dd-resid` (or unclustered site-level permutations for `dd-loss`) $\implies$ MUST fail calibration (`FWER >= 0.50` or variance inflation/deflation $|\hat\lambda - 1| > 0.30$ at $\rho = 0.95, 0.99$).

---

## 3. Validation Check 8 — `MDE_80%` Power-Certificate Planted-Effect Calibration
- **Class Label:** `SEMI-SYNTHETIC` *(real hg38 / MFASS sequences + planted known sequence effects after Floors 0–2)*.
- **Exact Construction:** Take real sequences and null residuals matching Habitats #1, #2, and #3 (`DEV` sample sizes and block structure). Compute the analytical **post-Floor-2 `MDE_80%`** ($\beta_{\text{MDE}}$) for both an order-1 position and an order-2 pair (`docs/FOUR_FLOOR_SPEC.md` §5). Across $R = 100$ replicates each, plant an effect of exact magnitude:
  - $0.0 \times \beta_{\text{MDE}}$ (null sanity),
  - $0.5 \times \beta_{\text{MDE}}$ (underpowered regime),
  - $1.0 \times \beta_{\text{MDE}}$ (certified 80%-power threshold),
  - $2.0 \times \beta_{\text{MDE}}$ (high-power regime).
- **Pass Criteria:**
  1. Empirical detection rate at **`1.0 × MDE_80%`** MUST fall inside **`[0.70, 0.90]`** (target `0.80`).
  2. Empirical detection rate at **`0.5 × MDE_80%`** MUST be strictly at least **25 percentage points lower** than at `1.0 × MDE_80%`.
  3. **Oracle Sanity:** Detection rate at `0.0 × MDE_80%` $\le 0.08$, and detection rate at `2.0 × MDE_80%` $\ge 0.98$.
