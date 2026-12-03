# Master Roadmap, Prediction Registry & Kill-Gate Registry — `WEFT-Audit`

> **State at 2026-12-02 (Read This First After Restart or Compaction):**
> - **Track Scope:** Calibrated **Sequential 4-Floor Residual Decomposition & Head-to-Head Diagnostics Suite** (`pip install weft-audit`, target architecture across DNA/RNA sequence-to-function models; protein models are explicitly out of scope).
> - **Current Phase:** **`CP0a` Pass-3 Remediation Complete (+ O.J.R. Option 2A Habitat #1 Replacement) → HALT (`AUDIT_DEBT = RED`)** — Awaiting Claude Fable Pass 4 verification (`docs/audit/HANDOFF_CP0A_R2.md`). All 3 Primary Gating Habitats clear the restored pre-registered `N_eff >= 2,000` / `W_eff >= 2,000` bar. ZERO `CP0b` estimator/null code; zero `GSE296340` staging.
> - **Authoritative Sub-Specifications (Single Sources of Truth):**
>   - Splits (ONLY place chromosome lists live): [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
>   - Model Provenance, Source Ledger & Estimand Sheets: [`docs/PROVENANCE_AND_ESTIMANDS.md`](docs/PROVENANCE_AND_ESTIMANDS.md) · [`docs/PROVENANCE_SOURCE_LEDGER.md`](docs/PROVENANCE_SOURCE_LEDGER.md)
>   - Formal 4-Floor Math, Fit Split & Jitter Rules: [`docs/FOUR_FLOOR_SPEC.md`](docs/FOUR_FLOOR_SPEC.md)
>   - Hostile Null Suites + `MDE_80%` Planted-Effect Check: [`docs/NULL_SUITES_SPEC.md`](docs/NULL_SUITES_SPEC.md)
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
| **#1 RNA Splicing**<br>`TIER-1 PRIMARY (GATING)` | **`Pangolin` (4-tissue SSU head) + paired `Pangolin` vs `SpliceAI-10k`** on **GTEx v8 4-Tissue SpliceMap** (strict Ensembl BioMart paralog-free `chr1,3,5,7,9`, `1,792` genes; `SPLIT_PROTOCOL.md`; **adopted 2026-12-03 by O.J.R. Option 2A** replacing MFASS), **4-Floor single-model card (`Pangolin`) + paired `dd-loss`/`dd-resid`**, base-exact **`5'ss` (`N_dev=8,511`, `N_eff=6,403`) & `3'ss` (`N_dev=8,592`, `N_eff=7,716`)** ($L=41$, Floor-2 order-1 + Floor-3 order-2 `4×4`), **Gaussian (+HC3 / cross-tissue SE)** (`--block-col gene_id`, `502` `DEV` genes) | MFASS strict paralog-free (`N_dev=638`, `N_eff=161.2`, demoted to **`SECONDARY — NON-GATING`** per Steer 18 / O.J.R., uninformative below `MDE=0.721σ`); GENCODE Hard Decoys (`W = 386 / 336`); Wong 2018 MPSA (`HYBRID`); `MaxEntScan` (`IN-SAMPLE`); Ishigami 2024 drug MPSA (`POSITIVE CONTROL`) | After clearing `CAL` transfer ($R^2_{\text{CAL}} \ge 0.15$) on native 10-kb human splice junctions, `Pangolin` (native continuous-SSU model) leaves FWER-significant Floor-2/3 sequence residuals around canonical `5'ss`/`3'ss` (`[-20,+20]`) and/or `dd-loss`/`dd-resid` separation vs `SpliceAI-10k` yielding held-out Booster $\Delta R^2 \ge 0.005$ surviving mappability/repeat/NMD checks. | Power fail ($N_{\text{eff}} < 2{,}000$; **CLEARED** at $N_{\text{eff}} = 6{,}403 / 7{,}716$, and $\ge 2{,}146$ even at conservative `ICC=0.10`); OR transfer fail ($R^2_{\text{CAL}} < 0.15$); OR `Floor1_share >= 0.90` or RNA-seq mappability/repeat artifact; OR held-out Booster $\Delta R^2 < 0.005$ above Floors 0–1B / better single model. |
| **#2 Germline Mutation**<br>`TIER-1 PRIMARY (GATING)` | **`Baymer (ODD.nfe_min_ac_2)`** on **1000G 30× rare non-coding accessible SNVs (`AC=1..2`, exact `site × alt_allele` unit)** (held-out even chroms in `SPLIT_PROTOCOL.md`), **4-Floor single-model card**, **Bernoulli (logit)**, SNV-anchored $L=21$ (`--block-col blk100kb`, `353` `DEV` blocks + block-local within-`100-kb` centering) | `Roulette v5.2` stamped **`IN-SAMPLE REFERENCE (NON-GATING)`** *(fixed comparator list; `MuRaL` excluded from Tier-1)* | Because `Baymer` is a 9-mer (`±4 bp`) local-context tree without regional features, residuals will decompose cleanly into large **Floor 1B** (1-Mb GC / replication / CpG-island context) PLUS specific **Floor 2/3** signal at outer flanks (`|offset| >= 5 bp`) and extended poly-tract/CpG motifs yielding Booster $\Delta\text{LL} \ge 0.002$ bits/site above Floors 0–1B. | **`>= 90%`** of total captured deviance collapses into Floor 1A/1B (making it a Floor-1B-only diagnostic, which does **not** pass the gate), OR held-out Booster $\Delta\text{LL} < 0.002$ bits/site above Floors 0–1B. |
| **#3 Core Promoters**<br>`TIER-1 PRIMARY (GATING)` | **`Puffin` (agg. PRO-cap) vs `ProCapNet` (K562 `fold_3`)** on **HARPE DPR synthetic library** (`GSE139635`, 100% unseen by both models; split in `SPLIT_PROTOCOL.md`), **paired `dd-loss` + Floor-3 single-model cards (Floor-2-only does NOT pass!)**, **Gaussian (+SE/HC3)**, `+1` TSS-anchored (`--block-col seq_cluster`) | ENCODE K562 PRO-cap (held-out intersection in `SPLIT_PROTOCOL.md`, `ProCapNet fold_3`, order-1 + targeted TATA/Inr/DPR only — `CP0a` confirmed `DEV = 1,078 < 2,000` peaks) | After clearing the minimum `CAL` transfer bar ($R^2_{\text{CAL}} \ge 0.15$), `Puffin`'s additive motif architecture misses nonlinear Inr–DPR / internal DPR positional epistasis that `ProCapNet`'s dilated CNN captures: `Puffin` shows FWER-significant **Floor-3** pairwise residuals (strictly above Floors 0–2) that `ProCapNet` reduces (`dd-loss` favors `ProCapNet`; Booster $\Delta R^2 \ge 0.005$ above Floors 0+1A+2 or above the better single recalibrated model). | **Transfer fail:** both models have $R^2_{\text{CAL}} < 0.15$ on `CAL` ("out of domain, not auditable"); OR `Floor1_share >= 0.90`; OR residuals are Floor-2-only with no FWER-significant Floor-3 / `dd-loss` signal yielding Booster $\Delta R^2 \ge 0.005$ above Floors 0+1A+2 (or better single model). |
| **#5 Chromatin & DNA Mechanics**<br>`TIER-1 SECONDARY (NON-GATING)` | **Arm 5B (Stage-1 Active Control):** `DNAcycP` vs `DNAcycP2` on Basu Random Library (Steer-8 biotin-tether assay-bias control).<br>**Arm 5A (`DEFERRED TO STAGE 2`):** `NuPoP v2` (mouse) vs `nuCpos` (mouse; Kato 2021) on human `GSE296340` (`weft-phase @ 781a0b7` split owner). | `GSE36063` (yeast) & `GSE82127` (mouse) stamped **`IN-SAMPLE SANITY ONLY`** | Arm 5B verifies Steer-8 biotin-tether assay-bias attribution in Stage 1; Arm 5A deferred to Stage 2 matching `weft-phase` (zero `GSE296340` staging in Stage 1). **Excluded from Tier-1 Go Gate.** | Non-gating (failure in Arm 5B to detect known 10-bp biotin bias in `DNAcycP2` vs raw `C0` triggers pipeline debugging before `CP1-T1` close). |
| **#4 Cis-Reg & Variants**<br>`TIER-2 AWS (LOCKED)` | `Enformer` vs `Borzoi` vs `ChromBPNet` vs `Malinois` on Agarwal 2025 lentiMPRA + TraitGym eQTLs | Locked in `CP0a-T2` **only after `CP1-T1` audited halt clears** | Locked in `CP0a-T2` prior to touching any Tier-2 data | Locked in `CP0a-T2` |
| **#6 RNA Structure & Ribo**<br>`TIER-2 AWS (LOCKED)` | `RNAfold` vs `RibonanzaNet`/`RiNALMo` (Ribonanza DMS/2A3) & `choros` vs `iXnos` vs `Riboformer` (Ribo-seq) | Locked in `CP0a-T2` **only after `CP1-T1` audited halt clears** | Locked in `CP0a-T2` prior to touching any Tier-2 data | Locked in `CP0a-T2` |

---

## 3. Numeric Pass & Hard-Kill Criteria (Consolidated Design — Zero Grey Zone)

### Gate A — Calibration & Power-Certificate Gate (`CP0b`, `docs/NULL_SUITES_SPEC.md`)
- **$R = 200$ replicates per suite × configuration cell** (~12–15 cells across Tier-1 GLM families `Gaussian`, `Bernoulli`, `NB` at $\alpha = 0.05$; family-calibrated binomial rule preventing false kills of a valid method, Steer 6(h)):
  - **PASS:** Every cell satisfies $k \le 16 / 200$ ($\hat p \le 0.080$), pooled $\hat p \le 0.065$ across all cells in each family (`REAL` and `SEMI-SYNTHETIC`), pooled $\hat\lambda \in [0.95, 1.08]$ (defined in `docs/NULL_SUITES_SPEC.md` §1.4), AND every named broken oracle fails per `docs/NULL_SUITES_SPEC.md` §1.5.
  - **REPAIR / EXPAND ($k \in [17, 20] / 200$, $\hat p \in (0.080, 0.100]$):** Expand that cell to fresh-seed $R = 500$ replicates (passes ONLY if $k_{500} \le 33 / 500$, $\hat p \le 0.066$, where $P(k \ge 34 / 500 \mid p = 0.05) = 0.045$) or repair the estimator and rerun ALL suites on fresh seeds.
  - **HARD KILL (`Calibration Kill`):** Any cell with $k \ge 21 / 200$ ($\hat p \ge 0.105$; family-wise false-kill rate `1.6%` across 14 cells / `1.7%` across 15 cells), OR any expanded cell with $k_{500} > 33 / 500$, OR pooled `REAL` (or `SEMI-SYNTHETIC`) null FWER $> 0.065$ after two bounded repair cycles $\implies$ **STOP & KILL** (`KILL_REPORT.md`). *(Zero grey zone between pass `<= 0.065` and kill `> 0.065`.)*
  - **Fresh-Seed Confirmation (Steer 6(g)):** If any repair cycle occurs during `CP0b`, the final frozen configuration MUST pass one complete fresh-seed confirmation pass (disjoint SHA256 seed tuple) across all suites.
- **Validation Check 8 (`MDE_80%` Planted-Effect Check, $R = 100$):** Empirical power at `1.0 × MDE_80%` MUST lie in `[0.70, 0.90]` AND power at `0.5 × MDE_80%` MUST be $\ge 25$ percentage points lower.

### Gate B — Tier-1 Go / Pivot / Kill Gate (`CP1-T1`, Evaluated Strictly on Primary Habitats #1, #2, #3)
A Primary Gating Habitat **PASSES** if and only if ALL FOUR conditions hold on its single pre-registered primary contrast on `DEV` (fixing Steer 13 completely):
1. **Minimum `CAL` Transfer Bar:** At least one audited model MUST clear recalibrated **$R^2_{\text{CAL}} \ge 0.15$** on `CAL` for continuous arms (Habitats #1 GTEx v8 SpliceMap and #3 HARPE DPR — **pre-registered prior to scoring any model**) or beat the `CAL` intercept log-loss by **$\ge 0.002$ bits/site** for binary Habitat #2 *(note per Steer 20: recorded alongside `Baymer`'s `CP0a` `CAL` diagnostic in commit `e2e102c`, not pre-registered blind to `CAL`)*. If both models fail this bar, the habitat is stamped **"out of domain, not auditable"** and **cannot pass Gate B**.
2. **Power Certificate Cleared (Restored Pre-Registered Bar — Steer 18):** Require cluster-adjusted **$N_{\text{eff}} \ge 2{,}000$** (continuous) or **$W_{\text{eff}} \ge 2{,}000$** (binary), finite analytical `MDE_80%`, and `top10_conc <= 0.15` on `DEV` (measured strictly on valid-outcome rows using `CAL` ICC/DEFF). *(The post-hoc `N_eff ∈ [1,000, 2,000)` band added in `e2e102c` is **withdrawn** per Fable Steer 18. Because strict Ensembl BioMart paralog-free MFASS failed this bar at $N_{\text{eff}} = 161.2$, O.J.R. explicitly demoted MFASS to non-gating and adopted **GTEx v8 4-Tissue SpliceMap** [Option 2A, 2026-12-03], which clears $N_{\text{eff}} \ge 2{,}000$ in every view: $N_{\text{eff}} = 6{,}403$ on `5'ss`, $7{,}716$ on `3'ss`, $8{,}301$ combined — and $\ge 2{,}146$ even at conservative `ICC = 0.10`!)*
3. **Anti-Floor-1 Collapse Rule (Defined Denominator) & Habitat-Matched Floor Requirement:**
   Define the fitted Floor-1 share strictly using fitted predictive models on `DEV` CV folds:
   $$\text{Floor1\_share} = \frac{\Delta D^2(\text{Floor } 0 \to \text{Floor } 1A + 1B)}{\Delta D^2(\text{Floor } 0 \to \text{Floor } 1A + 1B + \text{Booster}_{\text{CV}})}$$
   where $\text{Booster}_{\text{CV}}$ is the nested-CV Sparse Residual Booster fitted on FWER-flagged features. Require $\text{Floor1\_share} < 0.90$ (with denominator $> 0$), **AND**:
   - For **endogenous genomic Habitats #1 (MFASS) & #2 (1000G Mutation):** FWER-significant (`p_adj <= 0.05`) signal in **Floor 2**, **Floor 3**, OR **paired `dd-loss`/`dd-resid`**.
   - For **synthetic plasmid Habitat #3 (HARPE DPR):** FWER-significant (`p_adj <= 0.05`) signal in **Floor 3 (strictly above Floors 0–2)** AND/OR **paired `dd-loss`/`dd-resid` between `Puffin` and `ProCapNet`** — **Floor-2-only does NOT pass Habitat #3** (preventing plasmid transfer mismatch from masquerading as a pass!).
   *(A Floor-1-only result — $\text{Floor1\_share} \ge 0.90$ — is reported honestly as a diagnostic but NEVER passes any habitat!)*
4. **Practical-Significance Booster Gate:** Nested-CV held-out **Sparse Residual Booster** on `DEV` folds achieves **$\Delta R^2 \ge 0.005$** (continuous Gaussian arms: #1, #3) OR **$\Delta\text{LL} \ge 0.002$ bits/site** (binary Bernoulli arm: #2) strictly above **Floors 0 + 1A + 1B** (for single-model Floor-2/3 claims in #1/#2), strictly above **Floors 0 + 1A + 2** (for single-model Floor-3 claims in #3), or strictly above the **better single recalibrated model** (for paired `dd` claims in #1/#3).

- **Tier-1 Verdict (Reviewed at Mandatory Audited Halt `HANDOFF_CP1_T1.md` BEFORE Any AWS Spend!):**
  - **`GO TO TIER-2 AWS (CP0a-T2 → CP1-T2)`:** **`>= 2 of 3`** Primary Gating Habitats (#1, #2, #3) pass Gate B AND Fable + O.J.R. sign off on `HANDOFF_CP1_T1.md`.
  - **`NARROW / PIVOT`:** Exactly **`1 of 3`** Primary Gating Habitats passes $\implies$ **HALT all Tier-2 AWS spend**; consult O.J.R. to narrow to a focused domain tool or kill.
  - **`HARD KILL`:** **`0 of 3`** Primary Gating Habitats pass $\implies$ **STOP**, write `KILL_REPORT.md`, zero Stage-2 Rust code, zero AWS spend.

---

## 4. Phased Checkpoints & Governance Ladder (Addressing Steer 9)

### Stage 1 — Zero-Rust Fast-Kill Funnel (`Pre-CP0` → `CP0a` → `CP0b` → `CP1-T1` → [HALT] → `CP0a-T2` / `CP1-T2`)

#### `Pre-CP0` — Scope, Splits, Provenance, Estimands & Formal Specs *(CLEARED — Pass 2 + O.J.R. 2026-12-02)*
- [x] Fix all Fable Pass 1 Steers (1, 3–12; Steer 2 waived by O.J.R. 2026-12-02) across `SPLIT_PROTOCOL.md`, `PROVENANCE_AND_ESTIMANDS.md`, `FOUR_FLOOR_SPEC.md`, `NULL_SUITES_SPEC.md`, `ROADMAP.md`, `README.md`, `BLUEPRINT.md`, `META_PLAN.md`, `AGENTS.md`, `CLAUDE.md`.
- [x] **HALT (`AUDIT_DEBT = RED`):** Committed, pushed, submitted `docs/audit/HANDOFF_PRE_CP0.md`; cleared Fable Pass 2 to scoped `CP0a`.

#### `CP0a` — Live Access, SHA256 Split Manifests & `N`/ACF/`W`/`MDE_80%` Pre-Check *(PASS-3 REMEDIATION + OPTION 2A COMPLETE — Awaiting Fable Pass 4)*
- [x] Verified live download URLs, transfer speeds, and `1,014.4 MiB` (`0.991 GB << 15 GB` ceiling) local footprint for Tier-1 datasets (`pilot/cp0a_verify_access.py`, `pilot/cp0a_download_stage.py`, `pilot/cp0a_download_splicemap.py`, `results/cp0a_downloads.json`; zero `GSE296340` access per Steer 3).
- [x] Generated deterministic single-axis `CAL`/`DEV`/`VAL_DEV`/`VAULT_FINAL` manifests on the exact held-out intersections (**24 manifests** locked in `splits/SHA256SUMS.txt` and `splits/SPLIT_PROTOCOL.md` §3, including strict Ensembl BioMart paralog-free GTEx v8 4-Tissue SpliceMap Primary + demoted MFASS Secondary + exact Hamming $\le 3$ HARPE clusters; **`VAULT_FINAL` exclusion as the very first statement in every parser loop**).
- [x] Computed exact post-filter $N_{\text{dev}}$, `CAL`-only spatial/gene/exon/cluster ACF & ICC, effective $N_{\text{eff}}$ / $W_{\text{eff}}$, `top10_conc`, GTEx SpliceMap & MFASS `CAL` distributions, HARPE `CAL` noise ceiling, and analytical `MDE_80%` via committed scripts (`results/cp0a_*.json`; zero `DEV` or `VAULT_FINAL` outcomes read; zero estimator/null code).
- [x] Addressed Pass 2 Steers 3, 6, 13, 14, 15 (all `VERIFIED_CLOSED` in Pass 3) and Pass 3 Steers 16–20 (plus O.J.R. Option 2A Habitat #1 replacement).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit Pass-3 remediation + Option 2A, push, submit `docs/audit/HANDOFF_CP0A_R2.md`, clear Fable Pass 4 before writing any `CP0b` estimator/null code.

#### `CP0b` — Stage-1 Python Prototype & 7+1 Hostile Null Suites
- [ ] Implement the modular Stage-1 Python prototype (**3 Tier-1 GLM families: `Gaussian`, `Bernoulli`, `NB`**; sequential `0 → 1A → 1B → 2 → 3` decomposition, cluster-sandwich block-stratified Rademacher wild cluster bootstrap, synchronized `dd-loss`/`dd-resid`, Sparse Residual Booster; zero Rust forks). Track LOC/estimators strictly in `AUDIT_STATE.md`.
- [ ] Run and pass all **7 hostile null suites** + **Validation Check 8 (`MDE_80%` planted-effect check)** (`docs/NULL_SUITES_SPEC.md`), including mandatory oracle-fail proofs on all 8 checks.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit `CP0b`, write `docs/audit/HANDOFF_CP0B.md`, clear Fable audit before touching ANY positive real-data residuals.

#### `CP1-T1` — Tier-1 100%-Local Real-Data Smoke (`DEV` Split Only, Zero AWS Spend)
- [ ] Run pre-registered Primary Contrasts on `DEV` for all 3 Primary Gating Habitats (#1 GTEx v8 4-Tissue SpliceMap, #2 1000G Baymer, #3 HARPE DPR) plus non-gating Secondary/Control arms (Habitat #1 MFASS/decoys/controls, Habitat #3 secondary ENCODE PRO-cap, Habitat #5B Basu biotin-tether assay-bias control; **Arm 5A deferred to Stage 2**).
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
- **2026-12-03 (`CP0a` Pass 3 Remediation + O.J.R. Option 2A Habitat #1 Replacement):** Executed `CP0a` manifests & power checks (`e2e102c`), closing Pass 2 Steers 3, 6, 13, 14, 15 in Fable Pass 3. **Withdrew** the post-hoc `N_eff ∈ [1,000, 2,000)` passing band from Gate B condition 2 (restoring the pre-registered `N_eff >= 2,000` / `W_eff >= 2,000` bar per Steer 18); applied strict Ensembl BioMart training-chromosome paralog exclusion + valid-outcome recount to MFASS (`N_dev = 638`, `50` exons, `N_eff = 161.2`), causing MFASS to fail Gate B condition 2. **Per O.J.R. decision (2026-12-03, Option 2A):** demoted MFASS to non-gating secondary and adopted **GTEx v8 4-Tissue SpliceMap** (`1,792` strict Ensembl paralog-free genes on `chr1,3,5,7,9`; `DEV` `N_eff = 6,403` `5'ss` / `7,716` `3'ss` across `502` genes) as Habitat #1 Primary; upgraded HARPE to 100% exact Hamming `<= 3`; fixed Suite 2 & Suite 7a coarse `10-Mb` super-block flip units and Habitat #2 single `100-kb` clustering unit + exact `site × alt-allele` DEFF (`W_eff = 458,176`).
