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
   where $z_{\text{reg},i}$ contains genomic covariates outside the local sequence window: 1-Mb GC%, replication timing, unique mappability (`umap k50`), RepeatMasker indicator/class, and CpG-island / Hi-C A-B compartment where available (omitted / stamped `N/A (synthetic plasmid)` for non-genomic libraries such as HARPE DPR and Basu Random Loop-seq). *Cleanly separates "model ignores local window composition" (1A) from "target depends on megabase epigenomic context invisible to a sequence-only model" (1B).*
4. **Floor 2 — Link-Additive Local Sequence Main Effects ($3L$ df):**
   $$\hat\eta_i^{(2)} = \hat\eta_i^{(1B)} + \sum_{k=1}^{L} \sum_{b \in \{A,C,G,T\}} \hat\beta_{k,b,\text{CAL}}\,\mathbb{1}[x_{i,k} = b]$$
   fitted with CV-selected ridge penalty on `CAL` with offset $\hat\eta_i^{(1B)}$.
   - **Floor-2 Hypothesis Test (on `DEV`):** Score test on Floor-1B residuals $u_i^{(1B)} = (y_i - \hat\mu_i^{(1B)}) / \tau_i$ (where $\tau_i = 1$ for canonical Bernoulli/Poisson, $\tau_i = \hat\sigma^2 + s_i^2$ for Gaussian+SE, $\tau_i = 1 + \hat\alpha\hat\mu_i$ for NB, $\tau_i = 1 + (n_i-1)\hat\rho$ for Beta-Binomial) with Fisher weight $w_i^{(1B)} = V(\hat\mu_i^{(1B)}) / \tau_i^2$, testing all $L$ positions (3 df per position) after within-stratum centering.
5. **Floor 3 — Non-Additive Pairwise / Jitter-Invariant Residual Structure:**
   - Computed from Floor-2 residuals $u_i^{(2)} = (y_i - \hat\mu_i^{(2)}) / \tau_i$ and weights $w_i^{(2)}$ on `DEV`.
   - **Exact Meaning (Steer 11):** A FWER-significant Floor-3 hit is **unexplained non-additive sequence structure** relative to Floors 0–2. It is NOT automatically called "true biological epistasis" until it passes the per-habitat **Assay-Bias Attribution Guard** (`docs/PROVENANCE_AND_ESTIMANDS.md` §2).

---

## 4. Heteroscedasticity-Robust Studentized Statistic & Cluster-Aware Permutations
- **Within-Stratum Heteroscedasticity Guard (Addressing `weft-epidemiology` & Steer 6):**
  Weighted GLM score residuals can still exhibit sequence-dependent residual variance $\operatorname{Var}(u_i \mid x_i) \ne w_i$ (violating exchangeability under unweighted permutations). Therefore, for every tested cell $S$ (position $k$ in Floor 2, pair $(j,k)$ in Floor 3), we compute the **HC3 / cluster-sandwich studentized quadratic form**:
  $$T_S = \mathbf{g}_S^\top \widehat{\mathbf{\Sigma}}_{\text{cluster},S}^{-1} \mathbf{g}_S, \qquad \mathbf{g}_S = \sum_{c=1}^{C} \mathbf{g}_{S,c}, \qquad \widehat{\mathbf{\Sigma}}_{\text{cluster},S} = \sum_{c=1}^{C} \mathbf{g}_{S,c}\mathbf{g}_{S,c}^\top$$
  where $\mathbf{g}_{S,c} = \sum_{i \in c} \tilde\phi_S(x_i)\, u_i$ is the within-stratum-centered (and for Floor 3, weighted Hoeffding order-1-orthogonalized) score vector summed over independent cluster/block $c$ (gene, exon, 1-Mb LD block, or $\ge 70\%$ sequence cluster).
- **What Is Permuted:** Within joint strata $s \in \{1,\dots,S\}$ defined by `(model_quantile_bin × variant_or_context_class)`, we permute **whole independent blocks $c$** (block-level stratified Westfall–Young max-$T$ permutation: all sites in block $c$ move together under $\pi^{(r)}$, and for paired `dd-resid`, Model A and Model B share the **identical** block permutation $\pi^{(r)}$).
  - Note: For cluster-level score sign-flipping / wild-bootstrap comparison when stratum block counts are uneven, **Null Suite 6 (`docs/NULL_SUITES_SPEC.md`)** empirically tests whether block-stratified permutation + cluster-sandwich studentization (or Rademacher block sign-flipping on $\mathbf{g}_{S,c}$) holds nominal FWER $\le 0.065$ under $5\times$ GC-driven heteroscedasticity! Whichever exact variance-robust variant passes all 7 null suites at `CP0b` is frozen for Stage 1.
- **No Claim of "Exactness":** Because weighted GLM residuals are only asymptotically exchangeable, FWER control is **empirically validated on real-genome exchangeable nulls** (`CP0b`), never asserted as "exact."

---

## 5. Post-Residualization `MDE_80%` Power Certificate
Computed strictly **after** Floors 0–2 residualization on `DEV` using the realized cluster-adjusted effective Fisher weight $W_{\text{eff}}^{(2)}$:
1. Measure intra-block residual correlation / spatial ACF from `CP0a` (`DEFF_block = 1 + (m_bar - 1) * ICC`, or exact cluster-sum variance ratio $\widehat{\text{DEFF}} = \frac{\sum_c (\sum_{i\in c} u_i)^2}{\sum_i u_i^2}$).
2. Effective Fisher weight: $W_{\text{eff}}^{(2)} = \frac{1}{\widehat{\text{DEFF}}} \sum_{i \in \text{DEV}} w_i^{(2)}$, with top-10 site leverage concentration $\text{top10\_conc} = \frac{\sum_{i \in \text{top } 10} w_i^{(2)}}{\sum_i w_i^{(2)}}$ (requiring $\text{top10\_conc} \le 0.15$).
3. For a cell $S$ of degrees of freedom $\nu$ ($\nu = 3$ for order-1, $\nu = 9$ for order-2) tested across $M$ cells with Westfall–Young empirical $95\%$ max-$T$ threshold $c_{0.05}$, solve for the non-centrality parameter $\lambda_{80}(\nu, c_{0.05})$ such that $\mathbb{P}(\chi^2_\nu(\lambda_{80}) > c_{0.05}) = 0.80$. Then the minimum detectable link-scale effect norm is:
   $$\text{MDE}_{80\%}(S) = \sqrt{\frac{\lambda_{80}(\nu, c_{0.05})}{W_{\text{cell,eff}}^{(2)}(S)}}$$
   where $W_{\text{cell,eff}}^{(2)}(S)$ is the minimum eigenvalue of the effective Fisher information matrix of cell $S$'s orthogonalized basis. Validated empirically via planted effects in **Validation Check 8 (`docs/NULL_SUITES_SPEC.md`)**.

---

## 6. Jitter-Invariant Statistics Rule (No Fixed-Offset Structure/Periodicity Claims)
Per `META_PLAN.md` §3.7 Rule 9 and Fable Steer 7:
- **Anchored Fixed-Offset Order-2 (`4×4` cells, 9 df):** Restricted **exclusively** to base-exact biological anchors with zero positional jitter: (i) MFASS variant position `0` / canonical splice junction `[-3,+6]` (Habitat #1), (ii) mutated SNV position `0` (Habitat #2), (iii) exact fixed `+1` TSS / Inr / randomized DPR coordinates in HARPE (Habitat #3).
- **RNA Secondary Structure (`WC+GU` Stems — Tier-2 Habitat #6):** NEVER tested via fixed-offset $(i,j)$ scans on unaligned/jittered UTRs. Pre-registered statistic: **shift-invariant local base-pair probability & stem-energy score** (correlating $u_i^{(2)}$ with partition-function pairing probability $p_{\text{pair}}(i)$ and local duplex $\Delta G$ vs distance-matched shuffled/off-structure control).
- **Rotational Chromatin Periodicity (`~10.3 bp` — Secondary Habitat #5A):** NEVER tested via fixed-offset $(i,j)$ cells. Pre-registered statistic: **jitter-invariant Slepian multi-taper cross-spectrum $S_{\text{cross}}(f)$** in the signal band $f \in [1/10.6, 1/10.0]\text{ bp}^{-1}$ contrasted against **adjacent sidebands** ($f \in [1/13.0, 1/11.5] \cup [1/9.2, 1/8.0]\text{ bp}^{-1}$), matching `weft-phase`.
- **Unaligned Enhancers (Tier-2 Habitat #4):** Motif-anchored re-centering + shift-invariant canonical $k$-mer ($k \le 6$) and spaced-dyad $(m_1, m_2, d)$ residual score scans (locked in `CP0a-T2`).
