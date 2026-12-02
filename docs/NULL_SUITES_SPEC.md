# Hostile Null Suites & Power-Certificate Validation Specification — `WEFT-Audit`

*Updated at `CP0a` (2026-12-02) addressing Fable Pass 2 Steer 6 items (a)–(h) and Steer 15 (Tier-1 GLM scope, no restated split chromosomes). All dataset splits are defined solely in [`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md); all null suites operate strictly on `CAL` / `DEV` splits (first-line `VAULT_FINAL` exclusion guard). No `CP0b` estimator or null code may be written until Fable verifies Steers 6 and 13 closed.*

---

## 1. Calibration Rules, Family-Calibrated Binomial Bounds & Unified Oracle Standard
1. **Strict Provenance Labelling (`AGENTS.md` §2.5):**
   - **`REAL`**: Real genomic/assay sequences + real experimental outcomes with an exact mathematical null symmetry (Suites 2, 3, 4, 7-real). **ONLY `REAL` suites support empirical calibration claims.**
   - **`SEMI-SYNTHETIC`**: Real genomic sequences + planted response or variance mechanism (Suites 1, 5, 6, 7-sweep, Check 8). Used strictly as adversarial failure-mode traps and power checks, never alone for calibration claims.
2. **Tier-1 GLM Scope (Steer 15):** Stage 1 (`CP0b`–`CP1-T1`) implements **only the 3 GLM families actually used in Tier-1**: **`Gaussian` (+SE/HC3)** (Habitats #1, #3, #5B), **`Bernoulli` (logit)** (Habitat #2), and **`Negative Binomial` (log)** (Habitat #3 secondary endogenous PRO-cap & Suite 2). *(Poisson & Beta-Binomial are deferred to Stage 2 / Tier-2 where used, preventing unnecessary estimator-cap bloat in `CP0b`.)*
3. **Single Pre-Registered Procedure + Fresh-Seed Confirmation (Steer 6(g)):** Every suite tests the **single pre-registered procedure** locked in [`docs/FOUR_FLOOR_SPEC.md`](FOUR_FLOOR_SPEC.md) §4 (cluster-sandwich studentized Rademacher wild cluster score bootstrap, handling arbitrary unequal block sizes $m_c$). No selecting among competing procedures on the nulls! If a bounded repair cycle (at most two) modifies the implementation, the frozen final code MUST pass one **complete fresh-seed confirmation pass** (disjoint SHA256 seed tuple, `DEV_INSIGHTS.md` §8.2) across every suite before `CP0b` clears.
4. **Family-Calibrated Binomial Decision Rule (Steer 6(h) — Eliminating False Kills of a Valid Method):**
   - Run **$R = 200$** independent null replicates per suite × configuration cell (~12–14 total cells at $\alpha = 0.05$, $B = 500$ block sign-flips per replicate).
   - At true $\text{FWER} = 0.05$, $P(k \ge 17 / 200) = 0.024$, $P(k \ge 21 / 200) = 0.0011$ (family-wise false-kill chance across 14 cells $< 1.5\%$!). Therefore:
     - **`PASS`:** Every cell has $k \le 16 / 200$ ($\hat p \le 0.080$), pooled FWER across all `REAL` cells $\le 0.058$, pooled FWER across all `SEMI-SYNTHETIC` cells $\le 0.058$, pooled $\hat\lambda \in [0.95, 1.08]$, AND every named broken oracle fails per Rule 5.
     - **`REPAIR / EXPAND` ($k \in [17, 20] / 200$, $\hat p \in (0.080, 0.100]$):** Expand that cell on a fresh seed to $R = 500$ replicates (passes ONLY if $k_{500} \le 33 / 500$, $\hat p \le 0.066$, where $P(k \ge 34 \mid p = 0.05) = 0.044$) OR repair the estimator and run a full fresh-seed confirmation across all suites.
     - **`HARD KILL`:** Any cell hits $k \ge 21 / 200$ ($\hat p \ge 0.105$), OR any expanded cell fails $k_{500} > 33 / 500$, OR pooled `REAL` null FWER exceeds $0.065$ after two bounded repair cycles $\implies$ **STOP & KILL** (`KILL_REPORT.md`).
5. **Unified Oracle-Fail Standard (Steer 6(f)):** Every suite (Suites 1–7) runs a named **broken oracle** on the exact same $R$ replicates. An oracle fails (validating the suite) if EITHER:
   - **Anti-conservative failure** (Suites 1–6): empirical FWER $\hat p_{\text{oracle}} \ge 0.50$ ($k_{\text{oracle}} \ge 100 / 200$), OR
   - **Conservative / variance-distortion failure** (explicitly pre-registered for Suite 7's unsynchronized paired `dd` oracle, where breaking correlation inflates null variance and collapses power/calibration): $|\hat\lambda_{\text{oracle}} - 1| \ge 0.30$ OR $\hat p_{\text{oracle}} \le 0.005$ when true $\alpha = 0.05$.

---

## 2. The 7 Hostile Null Suites + `MDE_80%` Planted-Effect Check

### Suite 1 — Miscalibrated-Link Null Across Tier-1 GLM Families (`Gaussian`, `Bernoulli`, `NB`)
- **Class Label:** `SEMI-SYNTHETIC` *(real Habitat #2 `DEV` accessible sequences + planted non-composition positional link-warp; adversarial trap test)*.
- **Data Source:** Real 21-bp accessible sequences sampled from Habitat #2 `CAL` and `DEV` splits (`SPLIT_PROTOCOL.md`, $N_{\text{CAL}} = 10{,}000$, $N_{\text{DEV}} = 10{,}000$).
- **Exact Construction (Steer 6(e)):** Define a true linear predictor $\eta_i^*$ driven strictly by **position-specific indicators that window composition CANNOT express** (e.g., $\eta_i^* = 1.2\cdot\mathbb{1}[x_{i,3}=A] - 1.2\cdot\mathbb{1}[x_{i,17}=A] + 1.0\cdot\mathbb{1}[x_{i,7}=G] - 1.0\cdot\mathbb{1}[x_{i,14}=G]$, orthogonal to window `GC%`, `G-count`, `AT%`, and `3-mer` complexity!). Generate $y_i$ from each Tier-1 GLM family (`Gaussian+SE`, `Bernoulli`, `NB` with $\alpha = 0.5$) given $\eta_i^*$, and hand the auditor a strongly monotonically warped prediction $\hat f_{\text{raw}}(x_i) = \psi(\eta_i^*) = \sinh(1.5\,\eta_i^*)$. Conditioned on $\eta_i^*$, $y_i$ has zero remaining sequence dependence.
- **Pass Bound:** Family-calibrated rule (§1.4) across all 3 Tier-1 GLM families.
- **Named Oracle-Fail Check (Steer 6(e)):** Disable BOTH Floor-0 monotone recalibration AND within-stratum centering (feeding uncalibrated $\hat f_{\text{raw}}$ directly into score residuals while keeping Floor 1A active) $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$ in every family.

### Suite 2 — Overdispersed Real ENCODE Count Null (Orientation-Flipped Replicate Difference)
- **Class Label:** **`REAL`** *(real human genomic sequences + real ENCODE K562 PRO-cap biological Replicate 1 & Replicate 2 counts; primary NB calibration suite)*.
- **Data Source:** Real ENCODE K562 PRO-cap (`ENCSR261KBX` biological Rep 1 `ENCFF994CSC`/`ENCFF253HUA` and Rep 2 `ENCFF580QEK`/`ENCFF328OOU`) across called peaks strictly on Habitat #3 endogenous `CAL` and `DEV` splits (`SPLIT_PROTOCOL.md`; `VAL_DEV`/`VAULT_FINAL` excluded on line 1 of parser).
- **Exact Construction (Steer 6(a) — Mathematically Exact Null!):** Normalize Rep 1 and Rep 2 to matched total library depth on `CAL` (scale factor $s_{\text{lib}}$), yielding paired counts $(Y_{1,i}, Y_{2,i})$ and symmetric mean $\bar\mu_i = \frac{1}{2}(Y_{1,i} + Y_{2,i})$ at every peak $i$. Fit NB overdispersion $\hat\alpha$ on `CAL` from the replicate variance $(Y_{1,i} - Y_{2,i})^2 / 2 \approx \bar\mu_i(1 + \alpha\bar\mu_i)$. In each null replicate $r = 1,\dots,200$, draw an independent random swap $a_c^{(r)} \in \{1, 2\}$ per 1-Mb block $c$ and form the **orientation-flipped replicate residual**:
  $$y_i^{(r)} = Y_{a_c^{(r)}, i}, \qquad u_i^{(r)} = \frac{y_i^{(r)} - \bar\mu_i}{1 + \hat\alpha\bar\mu_i} = \frac{\pm \frac{1}{2}(Y_{1,i} - Y_{2,i})}{1 + \hat\alpha\bar\mu_i}$$
  **Why this is an EXACT null for every sequence $x_i$:** Conditional on $(x_i, Y_{1,i}, Y_{2,i})$, the block-level swap gives $\mathbb{E}[u_i^{(r)} \mid x_i, Y_{1,i}, Y_{2,i}] = 0$ identically at EVERY count depth (including low counts!), while preserving 100% of real sequence composition, real NB overdispersion, real read-depth heterogeneity, and real spatial clustering!
- **Named Oracle-Fail Check:** Replace NB weights ($1 + \hat\alpha\bar\mu_i$) with naive Poisson weights ($\hat\alpha = 0$) and non-sandwich variance $\implies$ high-count overdispersed peaks blow up the score test and MUST fail with $\hat p_{\text{oracle}} \ge 0.50$.

### Suite 3 — Real-Genome Clustered Single-Model Null (Real Outcomes, Zero Planted Effects)
- **Class Label:** **`REAL`** *(100% real sequences + 100% real experimental outcomes + 100% real intra-block correlation; primary clustered single-model calibration suite)*.
- **Data Source:** (a) Real MFASS (`CAL` split, `exon_id` clusters) continuous $\Delta\text{PSI}_i$, AND (b) Real 1000G rare SNVs (`Habitat #2 CAL` split, `1-Mb` LD blocks) binary $y_i \in \{0, 1\}$, AND (c) Real HARPE DPR (`CAL` split, `seq_cluster` blocks) continuous activity $y_i$.
- **Exact Construction (Steer 6(b) — Zero Planted $b_c$!):**
  - *Genomic coordinates (1000G):* Apply a **random circular chromosomal shift** $\Delta^{(r)} \in [5\text{ Mb}, L_{\text{chr}} - 5\text{ Mb}]$ to the real binary SNV track relative to the real hg38 sequence track, preserving 100% of real sequence, 100% of real marginal mutation rate, and 100% of real spatial ACF / 1-Mb LD block structure while making true sequence-to-mutation association identically zero!
  - *Exon / sequence-cluster assays (MFASS, HARPE):* Randomly pair each real block's intact outcome vector $\mathbf{y}_c$ with a distinct real block of matched size (within block-size strata, truncating/cyclic-matching at most 1 element if stratum sizes differ by 1 — zero synthetic $b_c$ added!), preserving 100% of real non-Gaussian/zero-inflated outcome distributions AND 100% of real intra-exon / intra-cluster ICC while breaking all sequence-to-outcome association!
- **Named Oracle-Fail Check:** Run naive site-level i.i.d. permutations (ignoring `--block-col` cluster structure) on real clustered MFASS exons / 1-Mb genomic blocks $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$.

### Suite 4 — Real Refit-Variance (`1 + n_DEV / n_CAL`) Multi-Stage Null
- **Class Label:** **`REAL`** *(built directly on Suite 3's exact signal-free real datasets; zero planted synthetic noise)*.
- **Data Source:** Real circular-shifted 1000G (`Habitat #2 CAL`) and block-paired real MFASS/HARPE (`CAL`) signal-free datasets constructed exactly as in Suite 3, partitioned across realistic `n_DEV / n_CAL` ratios matching Habitats #1–#3 (`1.2×`, `4.0×`).
- **Exact Construction (Steer 6(c)):** In each replicate $r = 1,\dots,200$, take a fresh signal-free real dataset from Suite 3, split its independent blocks into disjoint `(CAL_r, DEV_r)` at the target `n_DEV / n_CAL` ratio, **refit ALL THREE nuisance stages (Floor 0, Floor 1A/1B, Floor 2) from scratch on `CAL_r`**, freeze them, and run Floor-2 and Floor-3 tests on `DEV_r`. Directly measures whether cumulative estimation error across three fitted stages inflates `DEV_r` FWER.
- **Named Oracle-Fail Check:** Fit unregularized full-window order-1 Floor-2 model on `CAL_r` at `n_DEV / n_CAL = 4.0` and test Floor-3 residuals on `DEV_r` using naive plug-in Wald variance WITHOUT within-stratum order-1 re-centering inside `DEV_r` bootstrap replicates $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$.

### Suite 5 — Floor-1A Raw-Scale Nonlinear-Additive Trap Null (`weft-microbe` Arm 1B Defense)
- **Class Label:** `SEMI-SYNTHETIC` *(real Habitat #2 accessible 31-bp sequences + planted interaction-free nonlinear response; adversarial trap test)*.
- **Data Source:** Real 31-bp accessible sequences from Habitat #2 `CAL`/`DEV` (`SPLIT_PROTOCOL.md`, $N_{\text{CAL}} = 10{,}000$, $N_{\text{DEV}} = 10{,}000$).
- **Exact Construction:** Generate strictly interaction-free nonlinear-additive outcomes on the raw scale:
  $$y_i = \exp\!\left(0.35 \cdot G_{\text{count}}(x_i) + \sum_{k=1}^{31} \beta_k \mathbb{1}[x_{i,k} = G]\right) + \varepsilon_i, \qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2)$$
  where true pairwise epistasis on the natural link scale is identically zero.
- **Named Oracle-Fail Check:** Run raw-scale order-2 test skipping Floor-0 link transform and Floor-1A composition cubic $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$ (while full `0 → 1A → 1B → 2 → 3` Floor-3 MUST pass §1.4).

### Suite 6 — Within-Stratum Heteroscedasticity Null (`weft-epidemiology` Defense)
- **Class Label:** `SEMI-SYNTHETIC` *(real Habitat #2 accessible 21-bp sequences + unbalanced cell-attached variance spike, zero mean effect)*.
- **Data Source:** Real 21-bp accessible sequences from Habitat #2 `CAL`/`DEV` (`SPLIT_PROTOCOL.md`, $N_{\text{CAL}} = 10{,}000$, $N_{\text{DEV}} = 10{,}000$).
- **Exact Construction (Steer 6(d) — Targeted Unbalanced Cell Variance Spike!):** Zero mean sequence effect ($\mathbb{E}[y_i \mid x_i] = 0$ identically), with an $8\times$ variance spike attached specifically to a **rare unbalanced tested cell** — the CpG dinucleotide `(x_{i,10} = C, x_{i,11} = G)` (natural human frequency $\approx 1\text{--}2\%$):
  $$y_i \sim \mathcal{N}\!\left(0,\; \sigma_0^2 \cdot \left(1 + 7\,\mathbb{1}[x_{i,10}=C \wedge x_{i,11}=G]\right)\right)$$
  *(plus heavy-tailed $t_5$ check)*. Because the variance spike is concentrated on one unbalanced tested 2-mer cell (not diluted across 21 bases of GC!), an unstudentized mean-comparison permutation test breaks catastrophically, whereas cluster-sandwich studentization (`FOUR_FLOOR_SPEC.md` §4) holds nominal FWER!
- **Named Oracle-Fail Check:** Run non-studentized / homoscedastic score permutation statistic assuming constant variance within stratum $\implies$ MUST fail with $\hat p_{\text{oracle}} \ge 0.50$.

### Suite 7 — Correlated-Model Paired `dd-audit` Null (Real Swap + $\rho \in \{0.85, 0.95, 0.99\}$ Sweep)
- **Class Label:** **`REAL`** (block-level model-swap null) + **`SEMI-SYNTHETIC`** ($\rho \in \{0.85, 0.95, 0.99\}$ sweep).
- **Data Source:** Real MFASS (`CAL` / `DEV` sequences) and real Habitat #2 (`CAL` / `DEV` sequences).
- **Exact Construction:**
  - *7a (`REAL` Block-Level Model-Swap Null):* Take real paired predictions $(\hat f_A, \hat f_B)$ on `CAL` (e.g., `SpliceAI-10k` and `Pangolin` on MFASS `CAL`, preserving exact observed $\rho_{\text{obs}}$), randomly swap labels `(A ↔ B)` independently per block $c$ so $\mathbb{E}[\Delta\ell_i] = 0$ identically, and test both `dd-loss` and `dd-resid`.
  - *7b (`SEMI-SYNTHETIC` $\rho$ Sweep):* Construct exchangeable correlated predictors at $\rho \in \{0.85, 0.95, 0.99\}$ and test `dd-loss` and `dd-resid` using synchronized block sign-flips $\boldsymbol{\varepsilon}^{(r)}$.
- **Named Oracle-Fail Check (Steer 6(f)):** Run **unsynchronized** (independent) sign-flips $\boldsymbol{\varepsilon}_A^{(r)} \ne \boldsymbol{\varepsilon}_B^{(r)}$ for `dd-resid` at $\rho \in \{0.95, 0.99\}$ $\implies$ MUST exhibit severe variance distortion per §1.5 ($|\hat\lambda_{\text{oracle}} - 1| \ge 0.30$ OR $\hat p_{\text{oracle}} \le 0.005$); and unclustered site-level permutations for `dd-loss` on clustered exons $\implies$ $\hat p_{\text{oracle}} \ge 0.50$.

---

## 3. Validation Check 8 — `MDE_80%` Power-Certificate Planted-Effect Calibration
- **Class Label:** `SEMI-SYNTHETIC` *(real sequences + real `CAL` null residual distribution + planted known sequence effects after Floors 0–2)*.
- **Exact Construction:** Take real sequences and Suite-3 signal-free residuals matching Habitats #1, #2, and #3 (`DEV` sample size and block structure). Compute the analytical post-Floor-2 **`MDE_80%`** ($\beta_{\text{MDE}}$) for both an order-1 position and an order-2 pair (`docs/FOUR_FLOOR_SPEC.md` §5). Across $R = 100$ replicates each, plant an effect of magnitude `0.0×`, `0.5×`, `1.0×`, and `2.0×` $\beta_{\text{MDE}}$.
- **Pass Criteria:**
  1. Empirical power at **`1.0 × MDE_80%`** $\in [0.70, 0.90]$.
  2. Empirical power at **`0.5 × MDE_80%`** strictly at least **25 percentage points lower** than at `1.0 × MDE_80%`.
  3. **Oracle Sanity:** Power at `0.0 × MDE_80%` $\le 0.08$, and power at `2.0 × MDE_80%` $\ge 0.98$.
