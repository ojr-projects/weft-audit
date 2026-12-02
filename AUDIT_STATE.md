# Audit State & Debt Ledger — `WEFT-Audit`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, stage data, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-audit` (`WEFT-Audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA/RNA Sequence Models)
- **Current Checkpoint:** **`CP0a` — Live Access, SHA256 Split Manifests & `N`/ACF/`W`/`MDE_80%` (ZERO estimator code), entered under the scoped O.J.R. decision below**
- **AUDIT_DEBT:** **`GREEN FOR CP0a ONLY (SCOPED — O.J.R. 2026-12-02)`** *(see the O.J.R. decision below; open steers 3, 6, 13, 14, 15 are scoped there. `CP0b` and all `GSE296340` work remain halted.)*
- **Last Audited Commit:** `d8c32a3` *(Pass 2, `Pre-CP0` verification, 2026-12-02; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Stage 1 (`CP0a` → `CP0b` → `CP1-T1`) **100% Local WSL2 (`<= 12T / 1h`, `< 10 GB` VRAM, `< 15 GB` scratch)**; Tier-2 AWS GPU (`CP0a-T2` / `CP1-T2`) **LOCKED behind mandatory audited halt `HANDOFF_CP1_T1.md`**!
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off!)*

## O.J.R. Decision — Scoped `CP0a` Entry (2026-12-02)
Recorded by Claude Fable on O.J.R.'s instruction after Pass 2 (`d8c32a3`). Pass 2 closed Steers 1, 4, 5, 7–12; Steers 3, 6, 13, 14, 15 are open. O.J.R. overrides `AGENTS.md` §3 trigger 4 **for `CP0a` only**: `CP0a` may proceed with those steers open, under these restrictions:
1. **Steer 3:** no `GSE296340` / Arm 5A manifest, download or staging until Steer 3 is `VERIFIED_CLOSED`.
2. **Steers 6 and 13:** must be fixed in the specs and shown in `docs/audit/HANDOFF_CP0A.md`. No `CP0b` estimator or null code until both are `VERIFIED_CLOSED`. No HARPE outcome may be compared with a model prediction until Steer 13 is fixed in the documents.
3. **Steers 14 and 15 (`[WORDING]`):** due with `HANDOFF_CP0A.md`.
4. `CP0a` itself stays as defined: live access checks, SHA256 split manifests, `N`/ACF/`W`/`MDE_80%`, zero estimator code. `AUDIT_DEBT` returns to `RED` at the `CP0a` checkpoint as normal.

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` | `2` |
| Core statistical / evaluation LOC added since last audit | `0` | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers *(`[BLOCKING]`: 3, 6, 13; `[WORDING]`: 14, 15 — scoped by O.J.R. decision above)* | `5` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | Scope, Splits, Provenance, Estimands, Formal 4-Floor & 7+1 Null Specs, Gates | **`CLEARED TO CP0a (SCOPED — Pass 2 + O.J.R. 2026-12-02)`** | `d8c32a3` *(Pass 2)* | `docs/audit/HANDOFF_PRE_CP0.md` |
| **`CP0a`** | Live downloads, SHA256 single-axis split manifests, `N`/ACF/`W`/`MDE_80%` *(ZERO estimator code; no `GSE296340` until Steer 3 closes)* | **`ACTIVE (SCOPED)`** | — | `docs/audit/HANDOFF_CP0A.md` *(next)* |
| **`CP0b`** | Stage-1 Python prototype & 7 hostile null suites + Check 8 `MDE_80%` planted-effect check | `LOCKED (needs CP0a audit AND Steers 6, 13 closed)` | — | — |
| **`CP1-T1`** | Tier-1 100%-Local Smoke (`DEV` only: #1, #2, #3 Primary + #5 Secondary) → **MANDATORY AUDITED HALT BEFORE AWS** | `LOCKED (needs CP0b)` | — | — |
| **`CP0a-T2` / `CP1-T2`** | Tier-2 provenance/split lock (before Tier-2 data) + AWS GPU Smoke (#4, #6) | `LOCKED (needs CP1-T1)` | — | — |
| **`CP2`** | Shared `weft-core` + PyO3 `pip install weft-audit` package, sibling parity (`< 1e-8`), E6 nulls | `LOCKED (needs CP1-T2)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` Audit Card Registry, `dd-audit` contrasts & Booster gains | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation Audit + Release Trio | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1 | 1 | `[BLOCKING]` | Same chromosomes (`chr18/20/22`) assigned to both `DEV` and `VAULT_FINAL`. Fixed: one per-habitat split table in `splits/SPLIT_PROTOCOL.md` only (`CAL=chr16`, `DEV=chr22`, `VAL_DEV=chr18`, `VAULT_FINAL=chr20`); all other docs point there. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 2 | 1 | `[WAIVED — O.J.R.]` (auditor tag was `[BLOCKING]`) | Vault/dev chromosomes for Habitats #1/#2 previously analysed in `WEFT v1`. **Waived 2026-12-02 by O.J.R.:** `weft-audit` starts afresh as its own rediscovery track; `v1` exposure is not a split concern and `v1` results are not used to infer outcomes here. Also removes the `v1`-exclusion clause of Steer 5. | `WAIVED (O.J.R.)` | — |
| 3 | 1 | `[BLOCKING]` | Habitat #5 shared datasets with `weft-phase` under incompatible split (`chr9` odd in vault vs `weft-phase` odd=dev). Fixed: `weft-phase` designated sole split owner for `GSE296340`; `weft-audit` adopts exact odd=`CAL`/`DEV`, even=`VAL_DEV`/`VAULT_FINAL` partition; `GSE36063`/`GSE82127` marked in-sample sanity only. | **`OPEN`** — Pass 2: adopted partition does not match `weft-phase` @ `781a0b7` (e.g. `chr2,8,10` are `VAL_DEV` here, `VAULT_FINAL` there). Blocks all `GSE296340` / Arm 5A work. | — |
| 4 | 1 | `[BLOCKING]` | Single chromosome split not held out for all compared models. Fixed: `docs/PROVENANCE_AND_ESTIMANDS.md` §1 verifies primary-source training/test partitions for every model × dataset, computes per-habitat held-out intersections, and stamps `Roulette v5.2` (1000G), `MaxEntScan`, `GSE36063`/`GSE82127` as `IN-SAMPLE — NON-GATING`. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 5 | 1 | `[BLOCKING]` | Tier-1 gate unfalsifiable, contradictory kill criteria, grey-zone calibration, missing prediction registry/mechanism. Fixed in `ROADMAP.md` §§1–3: one fixed primary contrast & fixed comparator list per habitat, win/lose mechanism, Floor-1-only explicitly non-passing (`< 90%` rule), numeric Booster bars, 2-of-3 Go / 1-of-3 Narrow / 0-of-3 Kill, and $R=200$ Clopper–Pearson zero-grey-zone calibration bounds. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 6 | 1 | `[BLOCKING]` | Null suites lacked oracles, real-vs-synthetic labels, refit-variance null, heteroscedasticity null, $\rho$ sweep, and `MDE` planted-effect check. Fixed in `docs/NULL_SUITES_SPEC.md`: all 7 hostile null suites + Check 8 `MDE_80%` planted-effect validation fully specified with class labels, real biological-replicate construction (Suite 2), restored refit-variance null (Suite 4), heteroscedasticity null (Suite 6), $\rho \in \{0.85, 0.95, 0.99\}$ sweep (Suite 7), and mandatory oracles on all 8 checks. | **`OPEN`** — Pass 2 items (a)–(h) in the log: Suite 2 not a null; Suites 3–4 not valid real nulls; Suite 1 and 6 oracles unlikely to fail; decision rule over-rejects a correct method. Blocks `CP0b`. | — |
| 7 | 1 | `[BLOCKING]` | 4-floor decomposition lacked formal definition (fit split, order, Floor-1 composition vs regional conflation, fixed-offset jitter). Fixed in `docs/FOUR_FLOOR_SPEC.md`: fit Floors 0–2 strictly on `CAL` (+ Hoeffding order-1 re-centering inside `DEV` permutations), drop "strictly nested", split Floor 1 into `1A` (local composition) and `1B` (regional covariates), define HC3/cluster-sandwich block permutations & post-Floor-2 `MDE_80%`, and mandate jitter-invariant stats for structure/periodicity. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 8 | 1 | `[BLOCKING]` | Several arms compared different estimands (`DNAcycP2` vs `NuPoP`), were positive controls (Ishigami drug MPSA), or lacked synthetic-flank/assay-bias rules. Fixed in `docs/PROVENANCE_AND_ESTIMANDS.md` §2: per-habitat estimand sheets; split Habitat #5 into single-estimand Arm 5A (`NuPoP v2` vs `nuCpos`) and Arm 5B (`DNAcycP` vs `DNAcycP2` assay-bias control); relabelled Ishigami drug MPSA as non-gating positive control; locked genomic/plasmid input-window and assay-bias guards. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 9 | 1 | `[BLOCKING]` | No audited halt before Tier-2 AWS spend; `CP0` tripped debt caps. Fixed across `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`: split `CP0` → `CP0a` (splits/access/power, zero estimator code) + `CP0b` (prototype + nulls), each with a handoff; added mandatory audited halt `HANDOFF_CP1_T1.md` before any Tier-2 AWS spend; lock Tier-2 provenance/splits in `CP0a-T2` before touching Tier-2 data. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 10 | 1 | `[WORDING]` | Name primary vs secondary habitats; align breadth to 48-hour smoke; drop achieved "6-Habitat Flagship" phrasing. Fixed in `ROADMAP.md` & `README.md`: 3 Primary (Gating) Tier-1 habitats (#1, #2, #3) + 1 Secondary (Non-Gating) Habitat (#5) + 2 Locked Tier-2 habitats (#4, #6). | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 11 | 1 | `[WORDING]` | Claim language ahead of evidence ("True Specific Epistasis", "Exact FWER", "True white space"/"8.7/10", unconditional `weft-phase` linkage, "Leaderboard", "Protein"). Fixed across `README.md`, `ROADMAP.md`, `AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/FOUR_FLOOR_SPEC.md`. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 12 | 1 | `[WORDING]` | Document consistency (`docs/AUDIT_LOG.md`, superseded `BLUEPRINT` §§1–6, "odd dev chroms as needed", whole-genome split accounting, duplicate frozen-binary paths). Fixed across `docs/META_PLAN.md`, `docs/BLUEPRINT.md`, `splits/SPLIT_PROTOCOL.md`, `AGENTS.md`, `ROADMAP.md`. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 13 | 2 | `[BLOCKING]` | Habitat #3 gate can be passed by model transfer failure on the synthetic plasmid assay; registry row and Gate B disagree on whether a Floor-2-only result passes; the 90% rule denominator is undefined. | **`OPEN`** — blocks `CP0b` and any HARPE outcome-vs-prediction comparison | — |
| 14 | 2 | `[WORDING]` | Provenance table claims primary-source verification without an evidence trail; source ledger required. | **`OPEN`** — due in `HANDOFF_CP0A.md` | — |
| 15 | 2 | `[WORDING]` | Small items: `DEV`-outcome guard for `CP0a`, unused GLM families in Suite 1, restated chromosomes, leftover wording. | **`OPEN`** — due in `HANDOFF_CP0A.md` | — |
