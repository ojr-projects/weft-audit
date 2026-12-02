# Master Roadmap, Prediction Registry & Kill-Gate Registry — `WEFT-Audit`

> **State at 2026-12-02 (Read This First After Restart or Compaction):**
> - **Track Scope:** Universal **Sequential 4-Floor Residual Decomposition & Head-to-Head Diagnostics Suite** (`pip install weft-audit`, target architecture across DNA/RNA sequence-to-function models; protein models are explicitly out of scope).
> - **Current Phase:** **`Pre-CP0` Steer Remediation Complete → `AUDIT_DEBT = RED`** awaiting Claude Fable Pass 2 sign-off (`docs/audit/HANDOFF_PRE_CP0.md`) before `CP0a` data staging.
> - **Authoritative Sub-Specifications (Single Sources of Truth):**
>   - Splits (ONLY place chromosome lists live): [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
>   - Model Provenance & Estimand Sheets: [`docs/PROVENANCE_AND_ESTIMANDS.md`](docs/PROVENANCE_AND_ESTIMANDS.md)
>   - Formal 4-Floor Math, Fit Split & Jitter Rules: [`docs/FOUR_FLOOR_SPEC.md`](docs/FOUR_FLOOR_SPEC.md)
>   - 7 Hostile Null Suites + `MDE_80%` Planted-Effect Check: [`docs/NULL_SUITES_SPEC.md`](docs/NULL_SUITES_SPEC.md)
> - **Frozen Foundation Binary (Canonical Path):** `/home/oliver/data/weft_shared/weft_v1_bin` *(read-only symlink to `/home/oliver/code/WEFT/rust/target/release/weft`, `v1.0.0`)*.
> - **Shared Local Cache:** `/home/oliver/data/weft_shared/` (`hg38.fa.gz`, `pcawg/`, `nonpcawg/`, `models/spliceai`, `models/maxent`, `wong2018_loci/`, `spliceai_bench/`).
> - **Conditional Ecosystem Linkage:** Planned publication manuscript combines `weft-audit` with `WEFT v1` mutagenesis results and—**conditionally, only if `weft-phase` clears its own `Pre-CP0`–`CP4` gates**—`weft-phase`'s nucleosome rotational phasing results.
> - **Standing Rules:** Zero CRISPR real-data analyses. Local ceiling `<= 12T / 1h` & `< 10 GB` VRAM (escalate heavier GPU/data runs to AWS spot ONLY after `CP1-T1` audited halt clears). Enforce all 9 `META_PLAN.md` §3.7 safeguards.

---

## 1. One-Page Win / Lose Mechanism (`DEV_INSIGHTS.md` §3.3)
- **What `weft-audit` Exploits:** Held-out model residuals ($u_i = y_i - \hat\mu_i$) on canonical GLM link scales retain systematic sequence- or covariate-structured signal whenever a model misses link calibration (**Floor 0**), local composition nonlinearities (**Floor 1A**), regional epigenomic context (**Floor 1B**), link-additive positional grammar (**Floor 2**), or non-additive pairwise / jitter-invariant sequence structure (**Floor 3**). By fitting Floors 0–2 strictly on a disjoint `CAL` split and applying cluster-sandwich studentized block-stratified Westfall–Young max-$T$ tests (`docs/FOUR_FLOOR_SPEC.md`) plus paired synchronized-permutation `dd-audit` (`dd-loss` / `dd-resid`) across models sharing an identical estimand and held-out intersection, `weft-audit` separates real model blind spots from scale drift, bulk GC/homopolymer nonlinearities, regional confounders, and assay biases—and proves practical relevance via a held-out Sparse Residual Booster (`ΔR²` / `ΔLL`).
- **What `weft-audit` Discards / Cannot Fix:**
  1. It cannot rank models with different training splits or different physical estimands on one scale (hence **Audit Card Registry**, not a universal "Leaderboard"; `IN-SAMPLE` models are stamped and excluded from all gates).
  2. Fixed-offset order-2 scans cannot detect jittered motifs or flexible-spacing enhancers (restricted strictly to base-exact anchors; jittered structure/periodicity uses shift-invariant statistics).
  3. On saturated binary tasks ($W \ll 2{,}000$), even true errors are statistically undetectable—which is reported honestly as a wide `MDE_80%` Power Certificate rather than "zero blind spots."
  4. Residual structure shared with assay artifacts (minigene boundaries, chemical cleavage chemistry, biotin tethering) cannot be separated by statistics alone and requires the per-habitat Assay-Bias Attribution Guard (`docs/PROVENANCE_AND_ESTIMANDS.md`).
- **How `weft-audit` Wins vs. Loses:**
  - **Wins** if our calibration holds on real-genome exchangeable nulls (`CP0b`) AND on at least 2 of 3 strictly held-out Primary Tier-1 habitats, `weft-audit` uncovers Floor-2/3 or head-to-head `dd` sequence structure that survives Floors 0–1B (`< 90%` composition/regional collapse), passes assay-bias attribution, and yields practical held-out Sparse Booster gains ($\Delta R^2 \ge 0.005$ or $\Delta\text{LL} \ge 0.002$ bits/site).
  - **Loses (Clean Fast-Kill)** if calibration fails on real nulls (`FWER > 0.080`), OR if modern held-out models leave no practical sequence signal beyond Floors 0–1B ($\Delta R^2 < 0.005$ and $\Delta\text{LL} < 0.002$ bits/site across Primary Tier-1 habitats).

---

## 2. Pre-Registered Primary Contrasts, Fixed Comparators & Prediction Registry (`DEV_INSIGHTS.md` §3.9)

*Splits for every dataset are defined exclusively in [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md). Provenance and estimand details are defined in [`docs/PROVENANCE_AND_ESTIMANDS.md`](docs/PROVENANCE_AND_ESTIMANDS.md). Only the single **Primary Contrast** row per Primary Gating Habitat (#1, #2, #3) decides the Tier-1 Go Gate.*

| Habitat & Gate Role | Fixed Primary Contrast `(Models, Dataset, Mode, Likelihood)` | Fixed Secondary / Non-Gating Arms | Pre-Registered Prediction & Mechanism | What Would Falsify / Fail This Habitat |
|---|---|---|---|---|
| **#1 RNA Splicing**<br>`TIER-1 PRIMARY (GATING)` | **`SpliceAI-10k` vs `Pangolin`** on **MFASS** (held-out intersection in `SPLIT_PROTOCOL.md`), **paired `dd-loss` + Floor 2/3 single-model cards**, **Gaussian (+SE/HC3)**, variant-anchored $L=41$ (`--block-col exon_id`) | GENCODE Hard Decoys (held-out, saturation risk); Wong 2018 MPSA (`HYBRID`); `MaxEntScan` (`IN-SAMPLE`); Ishigami 2024 drug MPSA (`POSITIVE CONTROL`) | Both models leave Floor-2/3 residuals at non-canonical exonic splicing enhancers/silencers and branchpoint/splice-flank combinations; `Pangolin` (multi-species usage training) vs `SpliceAI-10k` show localized `dd-loss` separation with held-out Booster $\Delta R^2 \ge 0.005$ surviving exon-length/oligo-edge bias checks. | `N_dev < 2,000` or `W_eff` fails power bar; OR `>= 90%` of signal collapses into Floor 1A/1B or oligo-edge assay artifact; OR held-out Booster $\Delta R^2 < 0.005$ above Floors 0–1B / better single model. |
| **#2 Germline Mutation**<br>`TIER-1 PRIMARY (GATING)` | **`Baymer (ODD.nfe_min_ac_2)`** on **1000G 30× rare non-coding accessible SNVs (`AC=1..2`)** (held-out even chroms in `SPLIT_PROTOCOL.md`), **4-Floor single-model card**, **Bernoulli (logit)**, SNV-anchored $L=21$ (`--block-col mb_block`) | `Roulette v5.2` stamped **`IN-SAMPLE REFERENCE (NON-GATING)`** *(fixed comparator list; `MuRaL` excluded from Tier-1)* | Because `Baymer` is a 9-mer (`±4 bp`) local-context tree without regional features, residuals will decompose cleanly into large **Floor 1B** (1-Mb GC / replication / CpG-island context) PLUS specific **Floor 2/3** signal at outer flanks (`|offset| >= 5 bp`) and extended poly-tract/CpG motifs yielding Booster $\Delta\text{LL} \ge 0.002$ bits/site above Floors 0–1B. | **`>= 90%`** of total captured deviance collapses into Floor 1A/1B (making it a Floor-1B-only diagnostic, which does **not** pass the gate), OR held-out Booster $\Delta\text{LL} < 0.002$ bits/site above Floors 0–1B. |
| **#3 Core Promoters**<br>`TIER-1 PRIMARY (GATING)` | **`Puffin` vs `ProCapNet` (Fold 0)** on **HARPE DPR synthetic library** (100% unseen by both models; split in `SPLIT_PROTOCOL.md`), **paired `dd-loss` + Floor 3 single-model cards**, **Gaussian (+SE/HC3)**, `+1` TSS-anchored (`--block-col seq_cluster`) | ENCODE K562 PRO-cap (`chr8/chr9` held-out intersection, fold-matched `ProCapNet`, order-1 + targeted TATA/Inr/DPR only unless `CP0a` verifies $N_{\text{dev}} \ge 2{,}000$) | `Puffin`'s additive motif architecture misses nonlinear Inr–DPR and internal DPR positional epistasis that `ProCapNet`'s dilated CNN captures: `Puffin` shows FWER-significant Floor-3 pairwise residuals that `ProCapNet` reduces (`dd-loss` favors `ProCapNet` on epistatic DPR motifs; Booster $\Delta R^2 \ge 0.005$ over `Puffin` Floors 0–2). | `Puffin` residuals collapse `>= 90%` into Floor 1A composition or Floor 2 additive main effects (no Floor-3 epistasis), OR `dd-loss` shows no FWER-significant separation with Booster $\Delta R^2 < 0.005$. |
| **#5 Chromatin & DNA Mechanics**<br>`TIER-1 SECONDARY (NON-GATING)` | **Arm 5A:** `NuPoP v2` (mouse chem) vs `nuCpos` (yeast chem) on human `GSE296340` (`weft-phase` split owner, Slepian $S_{\text{cross}}(f)$ vs sideband, `umap k50 == 1.0` + repeat-matched + 3-mer baseline).<br>**Arm 5B:** `DNAcycP` vs `DNAcycP2` on Basu Random Library (assay-bias control). | `GSE36063` (yeast) & `GSE82127` (mouse) stamped **`IN-SAMPLE SANITY ONLY`** | Arm 5A bridges `weft-audit` to `weft-phase` (conditional on `weft-phase` clearing its gates); Arm 5B verifies Steer-8 biotin-tether assay-bias attribution. **Excluded from Tier-1 Go Gate.** | Non-gating (failure in Arm 5B to detect known 10-bp biotin bias in `DNAcycP2` vs raw `C0` triggers pipeline debugging before `CP1-T1` close). |
| **#4 Cis-Reg & Variants**<br>`TIER-2 AWS (LOCKED)` | `Enformer` vs `Borzoi` vs `ChromBPNet` vs `Malinois` on Agarwal 2025 lentiMPRA + TraitGym eQTLs | Locked in `CP0a-T2` **only after `CP1-T1` audited halt clears** | Locked in `CP0a-T2` prior to touching any Tier-2 data | Locked in `CP0a-T2` |
| **#6 RNA Structure & Ribo**<br>`TIER-2 AWS (LOCKED)` | `RNAfold` vs `RibonanzaNet`/`RiNALMo` (Ribonanza DMS/2A3) & `choros` vs `iXnos` vs `Riboformer` (Ribo-seq) | Locked in `CP0a-T2` **only after `CP1-T1` audited halt clears** | Locked in `CP0a-T2` prior to touching any Tier-2 data | Locked in `CP0a-T2` |

---

## 3. Numeric Pass & Hard-Kill Criteria (Consolidated Design — Zero Grey Zone)

### Gate A — Calibration & Power-Certificate Gate (`CP0b`, `docs/NULL_SUITES_SPEC.md`)
- **$R = 200$ replicates per suite** (Suites 1–7, $\alpha = 0.05$):
  - **PASS:** Empirical FWER $\hat p \le 0.065$ ($k \le 13 / 200$) AND pooled $\hat\lambda \in [0.95, 1.08]$ AND named broken oracle fails with $\hat p_{\text{oracle}} \ge 0.50$.
  - **REPAIR / EXPAND ($\hat p \in (0.065, 0.080]$, $k \in \{14,15,16\}/200$):** Does NOT pass; expand to $R = 400$ (requiring $\hat p_{400} \le 0.060$, $k \le 24/400$) or fix estimator and rerun cleanly.
  - **HARD KILL (`Calibration Kill`):** Any real exchangeable null (Suites 2, 3, 4, 7-real) or adversarial trap (Suites 1, 5, 6) exceeding **$\hat p > 0.080$** ($k \ge 17/200$) after two bounded repair cycles $\implies$ **STOP & KILL** (`KILL_REPORT.md`).
- **Validation Check 8 (`MDE_80%` Planted-Effect Check, $R = 100$):** Empirical power at `1.0 × MDE_80%` MUST lie in `[0.70, 0.90]` AND power at `0.5 × MDE_80%` MUST be $\ge 25$ percentage points lower.

### Gate B — Tier-1 Go / Pivot / Kill Gate (`CP1-T1`, Evaluated Strictly on Primary Habitats #1, #2, #3)
A Primary Gating Habitat **PASSES** if and only if ALL THREE conditions hold on its single pre-registered primary contrast on `DEV`:
1. **Power Certificate Cleared:** Verified at `CP0a` ($N_{\text{dev}} \ge 2{,}000$ for whole-matrix order-2 scans; effective $W_{\text{eff}} \ge 2{,}000$ for binary or $N_{\text{eff}} \ge 2{,}000$ for continuous arms; `top10_conc <= 0.15`).
2. **Strictly Beyond Floor 1 (`Anti-GC-Collapse Rule`):** FWER-significant (`p_adj <= 0.05`) finding in **Floor 2**, **Floor 3**, OR **head-to-head `dd-loss`/`dd-resid`** between two held-out same-estimand models, **AND** Floors `1A + 1B` explain **`< 90%`** of the total residual variance/deviance captured across Floors 1–3. *(A Floor-1-only result is reported honestly as a diagnostic but **NEVER** counts as a habitat pass!)*
3. **Practical-Significance Booster Gate:** Nested-CV held-out **Sparse Residual Booster** on `DEV` folds achieves **$\Delta R^2 \ge 0.005$** (continuous Gaussian arms: #1, #3) OR **$\Delta\text{LL} \ge 0.002$ bits/site** (binary Bernoulli arm: #2) strictly above **Floors 0 + 1A + 1B** (for single-model Floor-2/3 claims) or above the **better single recalibrated model** (for paired `dd` claims).

- **Tier-1 Verdict (Reviewed at Mandatory Audited Halt `HANDOFF_CP1_T1.md` BEFORE Any AWS Spend!):**
  - **`GO TO TIER-2 AWS (CP0a-T2 → CP1-T2)`:** **`>= 2 of 3`** Primary Gating Habitats (#1, #2, #3) pass Gate B AND Fable + O.J.R. sign off on `HANDOFF_CP1_T1.md`.
  - **`NARROW / PIVOT`:** Exactly **`1 of 3`** Primary Gating Habitats passes $\implies$ **HALT all Tier-2 AWS spend**; consult O.J.R. to narrow to a focused domain tool or kill.
  - **`HARD KILL`:** **`0 of 3`** Primary Gating Habitats pass $\implies$ **STOP**, write `KILL_REPORT.md`, zero Stage-2 Rust code, zero AWS spend.

---

## 4. Phased Checkpoints & Governance Ladder (Addressing Steer 9)

### Stage 1 — Zero-Rust Fast-Kill Funnel (`Pre-CP0` → `CP0a` → `CP0b` → `CP1-T1` → [HALT] → `CP0a-T2` / `CP1-T2`)

#### `Pre-CP0` — Scope, Splits, Provenance, Estimands & Formal Specs *(Current — Awaiting Fable Pass 2)*
- [x] Fix all Fable Pass 1 Steers (1, 3–12; Steer 2 waived by O.J.R. 2026-12-02) across `SPLIT_PROTOCOL.md`, `PROVENANCE_AND_ESTIMANDS.md`, `FOUR_FLOOR_SPEC.md`, `NULL_SUITES_SPEC.md`, `ROADMAP.md`, `README.md`, `BLUEPRINT.md`, `META_PLAN.md`, `AGENTS.md`, `CLAUDE.md`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit, push, submit `docs/audit/HANDOFF_PRE_CP0.md` for Fable Pass 2 sign-off before staging data or writing `CP0a`/`CP0b` code.

#### `CP0a` — Live Access, SHA256 Split Manifests & `N`/ACF/`W`/`MDE_80%` Pre-Check *(ZERO Estimator Code!)*
- [ ] Verify live download URLs, transfer speeds, and `< 15 GB` local footprint for Tier-1 datasets (MFASS, 1000G Habitat #2 split chroms in `splits/SPLIT_PROTOCOL.md`, HARPE DPR, ENCODE K562 PRO-cap, Basu Random Library, `GSE296340` synchronized with `weft-phase`).
- [ ] Generate deterministic single-axis `CAL`/`DEV`/`VAL_DEV`/`VAULT_FINAL` manifests on the exact held-out intersections (`SPLIT_PROTOCOL.md`), with **`VAULT_FINAL` exclusion as the very first statement in every parser loop**, and commit SHA256 hashes.
- [ ] Compute exact post-filter $N_{\text{dev}}$, spatial/exon/cluster ACF (`40–5,000 bp` where genomic), effective $N_{\text{eff}}$, Fisher weight $W_{\text{eff}}$, `top10_conc`, and analytical `MDE_80%` for every Tier-1 arm via committed scripts.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit `CP0a`, write `docs/audit/HANDOFF_CP0A.md`, clear Fable audit before writing any estimator/null code.

#### `CP0b` — Stage-1 Python Prototype & 7+1 Hostile Null Suites
- [ ] Implement the modular Stage-1 Python prototype (5 GLM families, sequential `0 → 1A → 1B → 2 → 3` decomposition, cluster-sandwich block-stratified permutations, synchronized `dd-loss`/`dd-resid`, Sparse Residual Booster; zero Rust forks). Track LOC/estimators strictly in `AUDIT_STATE.md`.
- [ ] Run and pass all **7 hostile null suites** + **Validation Check 8 (`MDE_80%` planted-effect check)** (`docs/NULL_SUITES_SPEC.md`), including mandatory oracle-fail proofs on all 8 checks.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit `CP0b`, write `docs/audit/HANDOFF_CP0B.md`, clear Fable audit before touching ANY positive real-data residuals.

#### `CP1-T1` — Tier-1 100%-Local Real-Data Smoke (`DEV` Split Only, Zero AWS Spend)
- [ ] Run pre-registered Primary Contrasts on `DEV` for Habitats #1, #2, #3 (plus non-gating Secondary/Control arms: Habitat #1 controls, Habitat #5A/5B). Include mandatory 1-line 3-mer complexity baseline on any vs-background arm (`#5A`).
- [ ] Evaluate Gate B quantitatively via committed regenerating scripts.
- [ ] **MANDATORY AUDITED HALT (`AUDIT_DEBT = RED`):** Commit `CP1-T1`, write `docs/audit/HANDOFF_CP1_T1.md`, and **STOP before ANY Tier-2 AWS GPU spend or Tier-2 data download** until Fable + O.J.R. sign off!

#### `CP0a-T2` & `CP1-T2` — Tier-2 AWS GPU Lock & Smoke (`LOCKED` Until `CP1-T1` Clears!)
- [ ] **`CP0a-T2`:** Lock verified provenance, held-out intersections, estimand sheets, and SHA256 splits for Habitats #4 and #6 **before downloading or touching any Tier-2 data**; time 1 unit to verify AWS instance class + cost; clear brief audit check.
- [ ] **`CP1-T2`:** Run Tier-2 smoke on `DEV` split only (Habitats #4 & #6); **HALT (`HANDOFF_CP1_T2.md`)** for Fable + O.J.R. sign-off before Stage-2 Rust engineering.

---

### Stage 2 — `pip install weft-audit` Package & Full Audit (`CP2` → `CP3`)
- **`CP2`:** Extract shared `~/code/weft-core` + PyO3 `weft-audit` (`L <= 512`, `u32` strata, `--block-col`, GLM/NB/Beta-Binomial weights, Audit Card HTML/JSON); verify `< 1e-8` numerical parity vs Python reference, sibling-mode consistency, and E6 multi-screen BH calibration → **HALT (`HANDOFF_CP2.md`)**.
- **`CP3`:** Full `DEV` + `VAL_DEV` Audit Card Registry & `dd-audit` contrasts across all passing habitats; verify zero hard-coded branches and purge stale claims → **HALT (`HANDOFF_CP3.md`)**. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

### Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4`)
- **`CP4`:** Freeze `v1.0.0`, run **once** on untouched `VAULT_FINAL`; assemble Technical Report (`paper/weft_audit_technical_report.pdf`), Process Report (`paper/weft_audit_process_report.pdf`), and Interactive GitHub Pages Audit Card Showcase (`explainer/index.html`) → **HALT (`HANDOFF_CP4.md`)** for final Sense & Equation Audit.

---

## Changelog
- **2026-12-01:** Initialized scaffold + post-Chimera §3.7 safeguards (`078402a`).
- **2026-12-02 (morning):** Consolidated multi-habitat scope (`7d10848`).
- **2026-12-02 (evening, Pre-CP0 Pass 1 Remediation):** Addressed all Fable Pass 1 steers (`1, 3–12`; Steer 2 waived by O.J.R.): moved all splits exclusively to `SPLIT_PROTOCOL.md` (zero vault overlap, `weft-phase` split ownership), added verified `PROVENANCE_AND_ESTIMANDS.md`, formal `FOUR_FLOOR_SPEC.md`, 7+1 `NULL_SUITES_SPEC.md`, fixed primary/secondary contrasts & prediction registry, unified zero-grey-zone pass/kill criteria, split `CP0` → `CP0a`/`CP0b` and `CP1` → `CP1-T1` [audited halt] → `CP0a-T2`/`CP1-T2`, and purged premature claim language.
