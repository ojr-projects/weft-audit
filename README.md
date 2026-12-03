# WEFT-Audit

**Calibrated Sequential 4-Floor Residual Decomposition & Head-to-Head Diagnostics Suite for DNA/RNA Sequence Models (`pip install weft-audit`, planned)**

*Part of the [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) ecosystem. Evaluates held-out sequence-model prediction residuals across natural genomic and synthetic assay habitats using standardized **Model Audit Cards** and same-estimand head-to-head contrasts (`dd-audit`).*

---

## Core Design: Sequential Orthogonalized Residual Decomposition (`Floors 0 → 1A → 1B → 2 → 3`)
Every `weft-audit` Audit Card fits Floors 0–2 strictly on a disjoint `CAL` split and decomposes held-out prediction residuals ($y_i - \hat\mu_i$) on `DEV` / `VAL_DEV` / `VAULT_FINAL` in a fixed sequential projection order ([formal specification](docs/FOUR_FLOOR_SPEC.md)):
- **Floor 0 — Scale / Link Miscalibration:** Monotone recalibration on the natural GLM link scale (fitted on `CAL`).
- **Floor 1A — Sequence-Intrinsic Window Composition:** Low-df cubic polynomial in local window composition (`GC%`, `G-count`, `AT%`, distinct `3-mer` complexity; `12 df`) removing bulk homopolymer/composition nonlinearities before positional testing.
- **Floor 1B — Regional Genomic Context Proxy:** Megabase/regional covariates outside a local sequence window (1-Mb GC%, replication timing, mappability, RepeatMasker, CpG/Hi-C context; `N/A` on synthetic plasmid assays).
- **Floor 2 — Link-Additive Local Sequence Residuals:** Full-window order-1 positional effects on the natural link scale.
- **Floor 3 — Non-Additive Pairwise / Jitter-Invariant Residual Structure:** Pairwise order-2 interactions (strictly on base-exact anchors) or jitter-invariant statistics (Slepian multi-taper spectra / shift-invariant pairing scores), always paired with:
  1. A post-residualization **`MDE_80%` Power Certificate** (`W_eff`, `top10_conc`),
  2. A per-habitat **Assay-Bias Attribution Guard** ([`docs/PROVENANCE_AND_ESTIMANDS.md`](docs/PROVENANCE_AND_ESTIMANDS.md)),
  3. A nested-CV held-out **Sparse Residual Booster** (`ΔR²` / `ΔLL`), and
  4. Synchronized-permutation **`dd-audit`** (`dd-loss` / `dd-resid`) strictly between models sharing an identical estimand and held-out partition.

## Target Habitat Architecture (Tier-1 Local First → Audited Halt → Tier-2 AWS)
*All dataset splits are defined solely in [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md); training/held-out provenance and estimands are locked in [`docs/PROVENANCE_AND_ESTIMANDS.md`](docs/PROVENANCE_AND_ESTIMANDS.md).*

- **Tier-1 Primary (Gating, 100% Local — Zero AWS Spend):**
  1. **Habitat #1 — RNA Splicing:** `Pangolin` + paired `Pangolin` vs `SpliceAI-10k` on held-out, strict Ensembl paralog-free **GTEx v8 4-Tissue SpliceMap** (`5'ss`/`3'ss` competitive usage, primary) + non-gating secondary/control arms (MFASS strict paralog-free, GENCODE hard decoys, Wong 2018, `MaxEntScan` [in-sample], Ishigami 2024 drug positive control).
  2. **Habitat #2 — Germline Mutation Rates:** Strictly held-out `Baymer (ODD.nfe_min_ac_2)` on 1000G 30× rare non-coding SNVs (`Roulette v5.2` stamped `IN-SAMPLE REFERENCE`, non-gating).
  3. **Habitat #3 — 1-bp Core Promoters:** `Puffin` vs `ProCapNet` on synthetic HARPE DPR (primary) + held-out ENCODE K562 PRO-cap (secondary endogenous arm).
- **Tier-1 Secondary (Non-Gating Control, 100% Local):**
  - **Habitat #5 — Chromatin & DNA Mechanics:** Arm 5B (`DNAcycP` vs `DNAcycP2` on Basu Random Library as a biotin-tether assay-bias control). *Arm 5A (`NuPoP v2` mouse vs `nuCpos` mouse on human `GSE296340`, `weft-phase @ 781a0b7` split owner) is deferred to Stage 2 matching `weft-phase`.*
- **Tier-2 AWS GPU Burst (Locked Behind Mandatory Audited Halt at Tier-1 Gate):**
  - **Habitat #4 — Cis-Regulation & Variant Effects:** `Enformer` vs `Borzoi` vs `ChromBPNet` vs `Malinois` (Agarwal 2025 lentiMPRA, TraitGym eQTLs; splits locked in `CP0a-T2`).
  - **Habitat #6 — RNA Structure & Translation:** `RNAfold` vs `RibonanzaNet`/`RiNALMo` (Ribonanza DMS/2A3) & `choros` vs `iXnos` vs `Riboformer` (Ribo-seq; splits locked in `CP0a-T2`).

## Governance & Specifications
- **Live Audit & Debt Status:** [`AUDIT_STATE.md`](AUDIT_STATE.md) *(Currently `RED — HALT & REQUEST AUDIT`: `CP0b` Pass-5 remediation complete — single-command frozen fresh-seed confirmation reads `GATE_A_PASS: true` across 23/23 null cells, 6/6 multi-habitat Check 8 arms, & 2/2 Steer 26 checks; awaiting Claude Fable Pass 6)*
- **Master Roadmap, Prediction Registry & Kill Gates:** [`ROADMAP.md`](ROADMAP.md)
- **Authoritative Splits:** [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
- **Model Provenance, Source Ledger & Estimand Sheets:** [`docs/PROVENANCE_AND_ESTIMANDS.md`](docs/PROVENANCE_AND_ESTIMANDS.md) · [`docs/PROVENANCE_SOURCE_LEDGER.md`](docs/PROVENANCE_SOURCE_LEDGER.md)
- **4-Floor Math Spec & Null Suites Spec:** [`docs/FOUR_FLOOR_SPEC.md`](docs/FOUR_FLOOR_SPEC.md) · [`docs/NULL_SUITES_SPEC.md`](docs/NULL_SUITES_SPEC.md)
- **Meta-Plan & Historical Blueprint:** [`docs/META_PLAN.md`](docs/META_PLAN.md) · [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md)

## License
MIT (see [`LICENSE`](LICENSE)).
