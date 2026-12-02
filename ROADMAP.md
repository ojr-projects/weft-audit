# Master Roadmap & Kill-Gate Registry — `WEFT-Audit` (Consolidated 6-Habitat Flagship)

> **State at 2026-12-02 (Read This First After Restart or Compaction):**
> - **Strategic Role:** **Main Publication Core** of the WEFT ecosystem—a universal, standardized **4-Floor Sequence-Model Error-Benchmarking & Diagnostics Suite** (`pip install weft-audit`) auditing competing SOTA models across **6 canonical genomic habitats** (absorbing the model-auditing subcomponents of `weft-rna`, `weft-ribo`, and `WEFT-TSS`). Backed in the final published manuscript by `WEFT v1`'s validated mutagenesis findings + **`weft-phase`**'s nucleosome rotational/jitter-invariant positive controls & Steer-9 closure!
> - **Phase:** Consolidated scope ready for `Pre-CP0` (Fable Scope Review) → `CP0`.
> - **AUDIT_DEBT:** `GREEN` (see `AUDIT_STATE.md`).
> - **Frozen Foundation Binary:** `/home/oliver/data/weft_shared/weft_v1_bin` (`v1.0.0`, read-only).
> - **Shared Local Cache:** `/home/oliver/data/weft_shared/` (already holds `hg38.fa.gz`, `pcawg/`, `nonpcawg/`, `models/spliceai`, `models/maxent`, `wong2018_loci/`, `spliceai_bench/`).
> - **Standing Rules:** Zero CRISPR real-data analyses. Local ceiling `<= 12T / 1h` & `< 10 GB` VRAM (escalate heavier GPU/data runs to AWS spot). Enforce **all 9 `META_PLAN.md` §3.7 safeguards**.

---

## Core Architectural Upgrade: The 4-Floor Nested Error-Benchmarking Card
Every habitat audit decomposes held-out residuals ($u_i = y_i - \hat f(x_i)$) strictly sequentially so reviewers never confuse scale drift or regional GC with true sequence epistasis:
- **Floor 0 (Scale / Link):** Disjoint-fold monotonic recalibration (Platt / isotonic / spline).
- **Floor 1 (Composition & Regional Proxy):** Low-df cubic polynomial in window composition (`GC%`, `G-count`, `AT%`, distinct `3-mer`) + regional genomic covariates (1-Mb GC, replication timing, mappability, RepeatMasker).
- **Floor 2 (Link-Additive Local Sequence):** Full-window order-1 sequence residuals on the natural link scale.
- **Floor 3 (True Specific Epistasis / Structure / Periodicity):** Non-additive order-2/3 interactions, `WC+GU` stems, or narrowband 10.3-bp phasing — **always accompanied by (1) `W` & `MDE_80%` Power Certificate, (2) strictly held-out Sparse Residual Booster `ΔR²`/`ΔLL` above Floors 0–2, and (3) head-to-head `dd-audit` (`Model A vs Model B`)**.

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`Pre-CP0` → `CP0` → 2-Tier `CP1`)

### Optional `Pre-CP0` — Claude Fable Scope & Direction Review
- [ ] Hand consolidated scope (4-Floor decomposition, 6 habitats, Tier-1 local vs Tier-2 AWS `CP1` split, kill gates) to Claude Fable for a fast pre-implementation critique before writing `CP0` code.

### Checkpoint `CP0` — 3-Way Single-Axis Splits, Live Access, ACF/Power & 5 Hostile Null Suites
- [ ] Populate & SHA256-hash `splits/SPLIT_PROTOCOL.md` using **single-axis splits** (`chr1` cal / `chr3,5` `DEV` / `chr7` `VAL_DEV` / `chr9,18,20,22` `VAULT_FINAL`; or single-axis assay/gene splits—never double-disjoint split!). Put `VAULT_FINAL` exclusion as the **first statement** in every parser loop.
- [ ] Verify live downloads, bundle sizes (`< 15 GB` local), and `DEV` effective `N`, Fisher weight `W`, spatial/gene-block ACF, and `MDE_80%` for all **Tier-1 Local** habitats (#1, #2, #3, #5).
- [ ] Build & pass all **5 real-genome hostile null suites** (`FWER <= 0.05`, `λ ∈ [0.95, 1.08]`):
  1. Miscalibrated-link null across Gaussian+SE, Bernoulli, Poisson, NB, Beta-Binomial;
  2. Overdispersed ENCODE ATAC/CAGE NB count null (**oracle-fail:** naive Poisson MUST fail `> 50%`);
  3. LD/gene-clustered real-genome null (**oracle-fail:** naive i.i.d. perm MUST fail `> 50%`);
  4. **Floor-1 Raw-Scale Nonlinear-Additive Trap Null** (modeled on `weft-microbe` Arm 1B: monotonic $\exp(\text{G-count})$ additive data MUST produce zero Floor-3 order-2 hits after Floor 0–2 residualization, while naive raw-scale order-2 MUST fail `> 50%`!);
  5. Correlated-model (`rho = 0.85`) paired `dd-audit` null.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit `CP0`, write `docs/audit/HANDOFF_CP0.md`, clear Fable Pass 1 before touching positive data.

### Checkpoint `CP1` — 2-Tier Fast Real-Data Smoke (`DEV` Split Only)
- [ ] **Tier-1 Local Smoke (Run FIRST, 100% Local, Zero AWS Spend):**
  - **Habitat #1 (Splicing & Drugs):** `MaxEntScan` vs `SpliceAI-10k` vs `Pangolin` on Wong *BRCA2* GT+GC + MFASS + **Ishigami/Kinney 2024 risdiplam/branaplam MPSA**;
  - **Habitat #2 (Mutation Rates):** `Baymer` vs `Roulette v5.2` (plus `MuRaL` if lightweight) on `chr22`/`chr18` dev;
  - **Habitat #3 (1-bp Core Promoters — `WEFT-TSS`):** **`Puffin`** (*Science* 2024) vs **`ProCapNet`** (2024) on ENCODE K562 PRO-cap + HARPE DPR;
  - **Habitat #5 (Chromatin & DNA Mechanics):** `NuPoP v2`/`nuCpos` vs `DNAcycP2` on `GSE36063` (yeast) / `GSE82127` (mouse) / `GSE296340` (human) chemical dyads.
- [ ] **Tier-1 Go Gate (Required Before Any AWS GPU Spend):** At least **3 of 4** Tier-1 habitats must yield interpretable, tight-`MDE_80%` Floor 1–3 diagnoses AND/OR clear head-to-head `dd-audit` separation with strictly positive held-out Sparse Booster gains (`ΔR² >= 0.005` or `ΔLL >= 0.002` bits/site) above Floors 0–2!
- [ ] **Tier-2 AWS GPU Smoke (ONLY After Tier-1 Passes):**
  - **Habitat #4 (Cis-Reg & Variant Effects):** `Enformer` vs `Borzoi` vs `ChromBPNet` vs `Malinois` vs `Evo 2 7B` on Agarwal 2025 lentiMPRA + TraitGym eQTLs;
  - **Habitat #6 (RNA Structure & Translation):** `RNAfold` vs `RibonanzaNet`/`RiNALMo` (Ribonanza DMS/2A3) + `choros` vs `iXnos` vs `Riboformer` (yeast/human Ribo-seq).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit `CP1`, write `docs/audit/HANDOFF_CP1.md`, obtain Fable + O.J.R. sign-off before building Stage-2 `weft-core` / PyO3 package.

---

## Stage 2 — `pip install weft-audit` Package & Full 6-Habitat Audit (`CP2` → `CP3`)

### Checkpoint `CP2` — Shared `weft-core` + PyO3 `weft-audit` Engine & Sibling Parity
- [ ] Extract clean `~/code/weft-core` (`L <= 512`, `u32` strata, `--block-col` cluster perms, exact GLM/NB/Beta-Binomial score weights, motif-anchored & spaced-dyad modes) + 3-line Python API (`weft_audit.audit(...)`, `weft_audit.contrast(...)`) emitting self-contained HTML/JSON **Audit Cards**.
- [ ] Verify `< 1e-8` numerical parity vs Python reference, sibling-mode consistency, and E6 multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Clear `HANDOFF_CP2.md` before running full 6-habitat sweeps.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Cross-Domain Error-Benchmarking Report
- [ ] Run standardized 4-Floor Audit Cards + `dd-audit` matrices across all 6 habitats on `DEV` + `VAL_DEV`, verifying zero hard-coded branches and purging stale claims.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Clear `HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation, Published Paper Assembly & Release Trio (`CP4`)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Publication Package
- [ ] Freeze binary/package (`v1.0.0`), run **once** on untouched `VAULT_FINAL` across all 6 habitats.
- [ ] Assemble the **Main Published Manuscript** combining:
  1. `weft-audit` 4-Floor Error-Benchmarking Suite & 6-Habitat Cross-Domain Audit Report (primary product & reviewer standard),
  2. Validated Somatic Mutagenesis credibility pillar (`WEFT v1` + optional half-day local `NanoSeq` / `Petljak ΔUNG` check),
  3. Nucleosome Rotational & Jitter-Invariant Phasing credibility pillar (imported from `weft-phase`!).
- [ ] Ship the **3-Artifact Release Trio** (`paper/weft_audit_technical_report.pdf`, `paper/weft_audit_process_report.pdf`, interactive GitHub Pages Audit Card Showcase + live Leaderboard) and link into the Master `WEFT` Hub!
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact verification, and Methods equation-to-code check (`HANDOFF_CP4.md`).

---

## Changelog
- **2026-12-01:** Initialized scaffold + post-Chimera §3.7 safeguards (`078402a`).
- **2026-12-02:** Consolidated into **Main Publication Core** (`4-Floor Error Decomposition`, **6 Natural Habitats** absorbing `weft-rna`/`weft-ribo`/`WEFT-TSS` audits, Local Tier-1 → AWS Tier-2 `CP1` ladder, and `META_PLAN.md` §3.7 Rules 7–9).
