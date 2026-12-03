# Formal Specification: Sequential Residual Decomposition (`Floors 0 → 1A → 1B → 2 → 3`) — `WEFT-Audit`

*Pre-CP0 Lock (2026-12-02) addressing Fable Pass 1 Steers 7 and 11. This specification supersedes the informal "strictly nested 4-floor" prose in earlier drafts.*

---

## 1. Why "Sequential Orthogonalized Decomposition" (Not "Strictly Nested")
A low-degree cubic polynomial in window `G-count` or `GC%` expands into symmetric sums of pairwise ($x_i x_j$) and three-way ($x_i x_j x_k$) position products. Therefore, **Floor 1A lives inside the low-dimensional symmetric subspace of order-2/3 interactions**, not strictly below Floor 2. Projecting Floor 1A out **before** Floors 2 and 3 is an intentional, pre-registered defense against the `weft-microbe` Arm 1B trap (where raw-scale bulk composition nonlinearities manufacture hundreds of spurious pairwise hits). Because percentage variance/deviance explained depends on projection order when predictors are collinear, the canonical order below is **fixed** and every Audit Card reports **both** sequential incremental $\Delta D^2 / \Delta R^2$ and leave-one-stage-out marginal drops for Stages 1A, 1B, and 2.

---

## 2. Fit Split vs. Evaluation/Test Split Discipline
- **Nuisance Parameter Fitting (`CAL` Split ONLY):** All recalibration mappings, dispersion parameters ($\hat\alpha$, $\hat\rho$, $\hat\sigma^2$), and nuisance GLM offsets (Floors 0, 1A, 1B, 2) are fitted **exclusively on the disjoint `CAL` split** (`splits/SPLIT_PROTOCOL.md`), producing frozen predictors $\hat\eta^{(0)}, \hat\eta^{(1A)}, \hat\eta^{(1B)}, \hat\eta^{(2)}$.
- **Residual Testing (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** Hypothesis tests, empirical FWER permutations, incremental $\Delta R^2 / \Delta\text{LL}$, and Power Certificates are computed **exclusively on the held-out evaluation split (`DEV` during Stage 1)**.
- **Why Fit on `CAL` Instead of `DEV`?** Fitting nuisance regressions on `DEV` induces hat-matrix $(I - H)$ residual correlation across sites that breaks permutation exchangeability. Fitting strictly on `CAL` preserves block-level independence on `DEV` conditional on frozen `CAL` weights.
- **Explicit Amendment for Block-Local Stratum Centering on `DEV` (Addressing Steer 17):** In addition to within-stratum centering of test statistics (§4 step 2), habitats with strong megabase regional domains (**Habitat #2 Germline Mutation**, clustered at **`100-kb` genomic blocks**, `353` non-empty blocks on `DEV chr22`) apply **block-local within-`(100-kb block × alt_slot)` stratum centering** to both residuals $u_i$ and flanking-base score indicators $\tilde\phi_S(x_i)$ on `DEV`. Because each `100-kb` block is centered strictly using **only sites inside that same `100-kb` block**, this block-local centering induces **zero cross-block coupling** across distinct `100-kb` blocks (unlike cross-block `1-Mb` centering of `100-kb` sub-blocks) while eliminating smooth megabase mutation-rate domains inside each block. This exact block-local centering step is executed and empirically validated inside **`CP0b` Null Suites 3 & 4** (`docs/NULL_SUITES_SPEC.md`).
- **Refit-Variance Guard:** Finite-sample `CAL` estimation error can inflate test-split score variance by $O(1 + n_{\text{DEV}} / n_{\text{CAL}})$ when $n_{\text{CAL}}$ is small relative to $n_{\text{DEV}}$. We guard against this in two ways:
  1. Regularize Floors 1A/1B/2 on `CAL` via cross-validated ridge penalty ($p_{\text{eff}} / n_{\text{CAL}} < 0.02$).
  2. Inside **every** Floor-3 permutation test on `DEV`, **re-project out the within-stratum weighted order-1 main effects on `DEV`** via exact weighted Hoeffding ANOVA centering (`hoeffding`), making the Floor-3 permutation null invariant to any residual order-1 refit error from `CAL`.
  3. Explicitly validate empirical FWER under the exact habitat `n_DEV / n_CAL` ratios in **Null Suite 4 (`docs/NULL_SUITES_SPEC.md`)**.

---

## 3. Canonical Projection Order & GLM Equations
Let $y_i$ be the observed outcome for site $i$ with canonical GLM link $g(\mu_i) = \eta_i$, variance function $V(\mu_i)$ (Gaussian+SE: $\hat\sigma^2 + s_i^2$; Bernoulli: $\hat p_i(1-\hat p_i)$; Poisson: $\hat\mu_i$; NB: $\hat\mu_i(1 + \hat\alpha\hat\mu_i)$; Beta-Binomial: $n_i\hat p_i(1-\hat p_i)[1+(n_i-1)\hat\rho]$), and raw model prediction $\hat f(x_i)$.

1. **Floor 0 — Scale / Link Monotone Recalibration:**
   $$\hat\eta_i^{(0)} = \phi_{\text{CAL}}\!\left(\hat f(x_i)\right), \qquad \hat\mu_i^{(0)} = g^{-1}\!\left(\hat\eta_i^{(0)}\right)$$
   where $\phi_{\text{CAL}}$ is a monotone PAVA / monotone cubic B-spline fitted on `CAL` (with $\hat p_i$ clipped to $[\epsilon, 1-\epsilon]$ for binary/binomial arms, and $\hat\sigma^2, \hat\alpha, \hat\rho$ estimated on `CAL`).
2. **Floor 1A — Sequence-Intrinsic Window Composition (12 df):**
   $$\hat\eta_i^{(1A)} = \hat\eta_i^{(0)} + h_{1A,\text{CAL}}\!\left(c(x_i)\right)$$
   where $c(x_i)$ consists of orthogonalized degree-3 polynomials (3 df each) in window `GC%`, `G-count`, `AT%`, and distinct `3-mer` count (`12 df` total), fitted via ridge GLM on `CAL` with offset $\hat\eta_i^{(0)}$. *Separates bulk local composition / homopolymer nonlinearities from specific positional grammar.*
3. **Floor 1B — Regional Genomic Context Proxy (External to Local Sequence Window):**
   $$\hat\eta_i^{(1B)} = \hat\eta_i^{(1A)} + h_{1B,\text{CAL}}\!\left(z_{\text{reg},i}\right)$$
   where $z_{\text{reg},i}$ contains genomic covariates outside the local sequence window: 1-Mb GC%, replication timing, unique mappability (`umap k50`), RepeatMasker indicator/class, and CpG-island / Hi-C A-B compartment where available (omitted / stamped `N/A (synthetic plasmid)` for non-genomic libraries such as HARPE DPR and Basu Random Loop-seq).
   - **Single Locked Clustering & Centering Unit for Habitat #2 Germline Mutation (`CP0a` Steer 17 Resolution):** On the exact registered `site × alternate_allele` unit (`172,844,898` units on `CAL chr16`; `75,728,121` units on `DEV chr22`), Habitat #2 locks **`100-kb` genomic blocks (`--block-col blk100kb`)** as its **single clustering unit** (**`353` non-empty clusters on `DEV chr22`**, `785` on `CAL chr16` — ensuring well-conditioned 9-df cluster-sandwich covariances, unlike `39` `1-Mb` clusters) paired with **block-local within-`(100-kb block × alt_slot)` stratum centering** (§2). On `CAL (chr16)`, this exact unit yields Floor-2 score-level `DEFF` median `1.14` / p90 `1.43` / max `1.94` (adjacent-block lag-1 score correlation median `0.071`), giving `DEV (chr22)` **within-block-only** effective Fisher weight **`W_eff = 458,175.5` (within-block only)** (`W_raw = 653,678.9`, `top10_conc = 3.49e-6`; even under uncentered `100-kb` scalar `DEFF = 51.61`, `W_eff = 12,666.9 >> 2,000`). Both the `100-kb` block independence assumption (inter-block dependence) and block-local centering are tested directly inside `CP0b` Null Suites 3 & 4.
   *Cleanly separates "model ignores local window composition" (1A) from "target depends on megabase epigenomic context invisible to a sequence-only model" (1B).*
4. **Floor 2 — Link-Additive Local Sequence Main Effects ($3L$ df):**
   $$\hat\eta_i^{(2)} = \hat\eta_i^{(1B)} + \sum_{k=1}^{L} \sum_{b \in \{A,C,G,T\}} \hat\beta_{k,b,\text{CAL}}\,\mathbb{1}[x_{i,k} = b]$$
   fitted with CV-selected ridge penalty on `CAL` with offset $\hat\eta_i^{(1B)}$.
   - **Floor-2 Hypothesis Test (on `DEV`):** Score test on Floor-1B residuals $u_i^{(1B)} = (y_i - \hat\mu_i^{(1B)}) / \tau_i$ (where $\tau_i = 1$ for canonical Bernoulli/Poisson, $\tau_i = \hat\sigma^2 + s_i^2$ for Gaussian+SE, $\tau_i = 1 + \hat\alpha\hat\mu_i$ for NB, $\tau_i = 1 + (n_i-1)\hat\rho$ for Beta-Binomial) with Fisher weight $w_i^{(1B)} = V(\hat\mu_i^{(1B)}) / \tau_i^2$, testing all $L$ positions (3 df per position) after within-stratum centering.
5. **Floor 3 — Non-Additive Pairwise / Jitter-Invariant Residual Structure:**
   - Computed from Floor-2 residuals $u_i^{(2)} = (y_i - \hat\mu_i^{(2)}) / \tau_i$ and weights $w_i^{(2)}$ on `DEV`.
   - **Exact Meaning (Steer 11):** A FWER-significant Floor-3 hit is **unexplained non-additive sequence structure** relative to Floors 0–2. It is NOT automatically called "true biological epistasis" until it passes the per-habitat **Assay-Bias Attribution Guard** (`docs/PROVENANCE_AND_ESTIMANDS.md` §2).

---

## 4. Pre-Registered Primary Test Procedure: Cluster-Sandwich Studentized Rademacher Wild Cluster Bootstrap
*(Updated at `CP0a` addressing Fable Pass 2 Steer 6(g): locks ONE primary test procedure — no selecting among procedures on nulls — and resolves unequal block sizes cleanly.)*

- **Within-Stratum Heteroscedasticity & Unequal-Block-Size Guard:**
  Weighted GLM score residuals can exhibit sequence-dependent residual variance $\operatorname{Var}(u_i \mid x_i) \ne w_i$ (`weft-epidemiology` FWER `0.538`), and genomic clusters (`2-Mb genomic blocks` `blk2mb`, `100-kb genomic blocks` `blk100kb`, `seq_cluster`) have **unequal block sizes $m_c$**, making naive block swapping ill-defined. Therefore, our **single pre-registered primary test procedure** is the **cluster-sandwich studentized Rademacher wild cluster score bootstrap**:
  1. Partition sites into joint strata $s \in \{1,\dots,S\}$ defined by `(model_quantile_bin × variant_or_context_class)`.
  2. Within each stratum, center the residual basis once prior to sign-flipping. For **Floor 2**, orthogonalize each position's centered basis once against Floor-1A's weighted 12-df composition cubic via reduced QR (unless `block_local_center=True`, where `N_cal = 172.8M >> 12`), making Floor-2 scores strictly invariant to `CAL` Floor-1A refit error. For **Floor 3**, orthogonalize order-2 features once against the full weighted `[order-1 main effects, Floor-1A 12-df composition cubic]` nuisance span via reduced QR so every block score $\mathbf{g}_{S,c}$ is invariant to `CAL` Floor-1A/Floor-2 refit error.
  3. Aggregate centered weighted score vectors per independent block $c \in \{1,\dots,C\}$:
     $$\mathbf{g}_{S,c} = \sum_{i \in c} \tilde\phi_S(x_i)\, u_i, \qquad \mathbf{g}_S = \sum_{c=1}^{C} \mathbf{g}_{S,c}, \qquad \mathbf{S}_S = \sum_{c=1}^{C} \mathbf{g}_{S,c}\mathbf{g}_{S,c}^\top + \epsilon_S \mathbf{I}_d$$
     where $\epsilon_S = \max(10^{-8}\operatorname{tr}(\sum_c \mathbf{g}_{S,c}\mathbf{g}_{S,c}^\top)/d,\; 10^{-12})$. Define the uncentered quadratic form $q_S = \mathbf{g}_S^\top \mathbf{S}_S^{-1} \mathbf{g}_S$ and exact finite-cluster Sherman–Morrison Hotelling statistic:
     $$T_S = \frac{C - d}{C - q_S}\, q_S \quad (\text{strictly monotone in } q_S, \text{ asymptotic } \chi^2_d \text{ calibration under } H_0).$$
  4. Because $\mathbf{S}_S$ is invariant under block sign flips $\varepsilon_c^{(r)} \in \{-1, +1\}$, one inverse $\mathbf{S}_S^{-1}$ serves all $B$ bootstrap replicates: for $r = 1,\dots,B$, draw independent Rademacher signs $\varepsilon_c^{(r)} \in \{-1, +1\}$ **one per independent block $c$** (preserving arbitrary unequal block sizes $m_c$, arbitrary intra-block correlation, and arbitrary sequence-dependent heteroscedasticity), compute $\mathbf{g}_S^{(r)} = \sum_{c=1}^{C} \varepsilon_c^{(r)} \mathbf{g}_{S,c}$, $q_S^{(r)} = \mathbf{g}_S^{(r)\top} \mathbf{S}_S^{-1} \mathbf{g}_S^{(r)}$, and $T_S^{(r)} = (C - d) q_S^{(r)} / (C - q_S^{(r)})$, and apply Westfall–Young max-$T$ adjustment across all cells $S$.
  5. For paired **`dd-resid`** (`Model A` vs `Model B`), apply the **identical** block sign vector $\boldsymbol{\varepsilon}^{(r)}$ to both models simultaneously.
- **Floor-2 Composition-Basis Rank Note (Steer 30):** Because `AT% = 1 - GC%`, the 12-column Floor-1A cubic basis has exact rank 9. In `CP1-T1`, `src/weft_audit/cluster_test.py` remains frozen at `4ea8151` (per Pass 6 ruling; size unaffected); a rank-filtering QR projection matching Floor 3 will be applied at `CP2` alongside the full fresh-seed confirmation.
- **No Claim of "Exactness" & Fresh-Seed Rule:** Finite-sample FWER control is **empirically validated on real-genome exchangeable nulls** (`CP0b`), never asserted as "exact." If any bounded repair cycle modifies the procedure during `CP0b`, the frozen final procedure MUST pass one complete fresh-seed confirmation run across all null suites (`docs/NULL_SUITES_SPEC.md`).

---

## 5. Post-Residualization `MDE_80%` Power Certificate (`CP0a` `DEV`-Outcome Guard!)
- **`CP0a` `DEV`-Outcome Guard (Steer 15):** During **`CP0a`**, `DEV` outcomes $y_i$ are **NEVER read or inspected**. All outcome variances ($\hat\sigma^2$), outcome distributions (e.g., GTEx v8 SpliceMap competitive $\overline{\text{PSI}}$), spatial ACF, and block ICC / score-level DEFF (`DEFF_block`) are estimated **exclusively on `CAL`**. On `DEV`, `CP0a` reads **only** counts ($N_{\text{dev}}$), block structure ($C_{\text{dev}}$, block-size distribution), and sequence/covariate design (plus model-prediction Fisher weights where pre-cached) to project analytical `MDE_80%`.
- **Calculation (Stage-1 Evaluation on `DEV` in `CP1`):**
  1. Intra-block design effect: $\widehat{\text{DEFF}}_{\text{block}} = 1 + (\bar m_{\text{eff}} - 1)\,\widehat{\text{ICC}}_{\text{CAL}}$ during `CP0a` (and cluster-sum variance ratio $\frac{\sum_c (\sum_{i\in c} u_i)^2}{\sum_i u_i^2}$ on post-Floor-2 residuals during `CP1`), where $\bar m_{\text{eff}} = \frac{\sum_c m_c^2}{\sum_c m_c}$.
  2. Effective Fisher weight: $W_{\text{eff}}^{(2)} = \frac{1}{\widehat{\text{DEFF}}_{\text{block}}} \sum_{i \in \text{DEV}} w_i^{(2)}$, with top-10 site leverage concentration $\text{top10\_conc} = \frac{\sum_{i \in \text{top } 10} w_i^{(2)}}{\sum_i w_i^{(2)}} \le 0.15$.
  3. For a cell $S$ of degrees of freedom $\nu$ ($\nu = 3$ for order-1, $\nu = 9$ for order-2) tested across $M$ cells with Westfall–Young empirical $95\%$ max-$T$ threshold $c_{0.05}$ (or Šidák $\chi^2_\nu$ quantile at $\alpha_{\text{eff}} = 1 - 0.95^{1/M}$ in `CP0a`), solve for $\lambda_{80}(\nu, c_{0.05})$ satisfying $\mathbb{P}(\chi^2_\nu(\lambda_{80}) > c_{0.05}) = 0.80$:
     $$\text{MDE}_{80\%}(S) = \sqrt{\frac{\lambda_{80}(\nu, c_{0.05})}{W_{\text{cell,eff}}^{(2)}(S)}}$$
     Validated empirically via planted effects in **Validation Check 8 (`docs/NULL_SUITES_SPEC.md`)**.

---

## 6. Jitter-Invariant Statistics Rule (No Fixed-Offset Structure/Periodicity Claims)
Per `META_PLAN.md` §3.7 Rule 9 and Fable Steer 7:
- **Anchored Fixed-Offset Order-2 (`4×4` cells, 9 df):** Restricted **exclusively** to base-exact biological anchors with zero positional jitter: (i) GTEx v8 SpliceMap exact `5'ss` exon|intron and `3'ss` intron|exon boundaries (`[-20, +20]`, Habitat #1), (ii) mutated SNV position `0` (Habitat #2), (iii) exact fixed `+1` TSS / Inr / randomized DPR coordinates in HARPE (Habitat #3).
- **RNA Secondary Structure (`WC+GU` Stems — Tier-2 Habitat #6):** NEVER tested via fixed-offset $(i,j)$ scans on unaligned/jittered UTRs. Pre-registered statistic: **shift-invariant local base-pair probability & stem-energy score** (correlating $u_i^{(2)}$ with partition-function pairing probability $p_{\text{pair}}(i)$ and local duplex $\Delta G$ vs distance-matched shuffled/off-structure control).
- **Rotational Chromatin Periodicity (`~10.3 bp` — Secondary Habitat #5A):** NEVER tested via fixed-offset $(i,j)$ cells. Pre-registered statistic: **jitter-invariant Slepian multi-taper cross-spectrum $S_{\text{cross}}(f)$** in the signal band $f \in [1/10.6, 1/10.0]\text{ bp}^{-1}$ contrasted against **adjacent sidebands** ($f \in [1/13.0, 1/11.5] \cup [1/9.2, 1/8.0]\text{ bp}^{-1}$), matching `weft-phase`.
- **Unaligned Enhancers (Tier-2 Habitat #4):** Motif-anchored re-centering + shift-invariant canonical $k$-mer ($k \le 6$) and spaced-dyad $(m_1, m_2, d)$ residual score scans (locked in `CP0a-T2`).
