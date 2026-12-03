# Audit State & Debt Ledger — `WEFT-Audit`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, stage data, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-audit` (`WEFT-Audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA/RNA Sequence Models)
- **Current Checkpoint:** **`CP0b` Active (Scoped O.J.R. Decision after Fable Pass 4)** — Stage-1 Python Prototype (`Gaussian`/`Bernoulli`/`NB`), 7+1 Hostile Null Suites, & Habitat #1 `CAL`-only Post-Floor-0 Score-Level DEFF (`Steer 21(b)`).
- **AUDIT_DEBT:** **`GREEN — SCOPED `CP0b` ENTRY ONLY (O.J.R. 2026-12-03)`** *(Pass 4 @ `9db2bff` verified ALL Pass 3 Steers `16–20` `VERIFIED_CLOSED` and cleared `CP0a → CP0b` on two scoped conditions [Steer 21] + wording cleanup [Steer 22]. O.J.R. approved scoped `CP0b` entry on 2026-12-03: (1) fix Steer 21(a) spec before coding SpliceMap Suites 3–4; (2) compute Habitat #1 `CAL`-only post-Floor-0 score-level DEFF & `N_eff` [Steer 21(b)] before any Habitat #1 `DEV` read; (3) close all Steer 22 items in `HANDOFF_CP0B.md`; (4) return `AUDIT_DEBT = RED` at `CP0b` completion for Fable Pass 5 before touching any positive `DEV` residuals.)*
- **Last Audited Commit:** `9db2bff` *(Pass 4, `CP0a` remediation + Option 2A audit, 2026-12-03; read at `34aacf7`; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Stage 1 (`CP0a` → `CP0b` → `CP1-T1`) **100% Local WSL2 (`<= 12T / 1h`, `< 10 GB` VRAM, `< 15 GB` scratch)**; Tier-2 AWS GPU (`CP0a-T2` / `CP1-T2`) **LOCKED behind mandatory audited halt `HANDOFF_CP1_T1.md`**!
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off! Zero `VAULT_FINAL` outcome values read; standing rule added per Steer 22: NO uncommitted script may open any held-out file, including `v1` copies.)*

## O.J.R. Decision — Scoped `CP0b` Entry (2026-12-03)
Per Claude Fable's Pass 4 recommendation (`docs/audit/AUDIT_LOG.md`) and O.J.R.'s explicit authorization (`2026-12-03`):
1. **Steer 21(a):** Lock the exact gene-level `REAL` null for GTEx v8 SpliceMap in `docs/NULL_SUITES_SPEC.md` before coding the SpliceMap arm of Suites 3 & 4.
2. **Steer 21(b):** Compute Habitat #1's post-Floor-0 gene-clustered **score-level DEFF** on **`CAL (chr1)` ONLY** and restate `N_eff` before any `CP1-T1` `DEV` outcome read (escalating to O.J.R. if restated `N_eff < 2,000`).
3. **Steer 22:** Address all 8 wording/governance items (including Ensembl release `116` version logging and the no-uncommitted-held-out-access rule) by `HANDOFF_CP0B.md`.
4. **Mandatory Halt at `CP0b` Close:** Return `AUDIT_DEBT` to **`RED — HALT & REQUEST AUDIT`** upon completing the 7+1 null suites and commit `docs/audit/HANDOFF_CP0B.md` for Fable Pass 5 before touching ANY positive `DEV` residuals in `CP1-T1`.

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` | `2` |
| Core statistical / evaluation LOC added since last audit *(CP0a manifest/paralog/power scripts only; ZERO estimator/null LOC)* | `0` | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers *(Pass 4 Steers 21 [scoped] & 22; scoped `CP0b` entry approved by O.J.R. 2026-12-03)* | `2` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | Scope, Splits, Provenance, Estimands, Formal 4-Floor & Null Specs, Gates | `CLEARED TO CP0a (Pass 2 + O.J.R.)` | `d8c32a3` *(Pass 2)* | `docs/audit/HANDOFF_PRE_CP0.md` |
| **`CP0a`** | Live downloads, 24 SHA256 split manifests, `CAL`-only ACF/ICC & `MDE_80%` + Steers 16–20 + Option 2A | **`CLEARED TO CP0b (Pass 4 + O.J.R.)`** | `9db2bff` *(Pass 4)* | `docs/audit/HANDOFF_CP0A_R2.md` |
| **`CP0b`** | Stage-1 Python prototype (`Gaussian`/`Bernoulli`/`NB`), 7+1 hostile null suites, & Steer 21(b) Habitat #1 `CAL` score DEFF | **`IN PROGRESS (Scoped O.J.R.)`** | — | `docs/audit/HANDOFF_CP0B.md` *(upcoming)* |
| **`CP1-T1`** | Tier-1 100%-Local Smoke (`DEV` only: active Primary + #5B Control) → **MANDATORY AUDITED HALT BEFORE AWS** | `LOCKED (needs CP0b)` | — | — |
| **`CP0a-T2` / `CP1-T2`** | Tier-2 provenance/split lock (before Tier-2 data) + AWS GPU Smoke (#4, #6) | `LOCKED (needs CP1-T1)` | — | — |
| **`CP2`** | Shared `weft-core` + PyO3 `pip install weft-audit` package, sibling parity (`< 1e-8`), E6 nulls | `LOCKED (needs CP1-T2)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` Audit Card Registry, `dd-audit` contrasts & Booster gains | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation Audit + Release Trio | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1 | 1 | `[BLOCKING]` | Same chromosomes in `DEV` and `VAULT_FINAL`. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 2 | 1 | `[WAIVED — O.J.R.]` | Prior `WEFT v1` exposure on Habitats #1/#2 (waived 2026-12-02: fresh rediscovery track). | `WAIVED (O.J.R.)` | — |
| 3 | 1/2 | `[BLOCKING]` | Habitat #5A (`GSE296340`) split alignment with `weft-phase` + Stage-2 deferral *(carried condition: record `CAL=chr1` in `weft-phase` before Stage 2)*. | `VERIFIED_CLOSED (Fable)` | `e2e102c` |
| 4 | 1 | `[BLOCKING]` | Held-out provenance table & intersections. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 5 | 1 | `[BLOCKING]` | Tier-1 gate, kill criteria, prediction registry. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 6 | 1/2 | `[BLOCKING]` | Null suites items (a)–(h) *(new Suite 2/7a coarse-unit issue carried in Steer 16)*. | `VERIFIED_CLOSED (Fable)` | `e2e102c` |
| 7 | 1 | `[BLOCKING]` | Formal 4-Floor spec & jitter rules. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 8 | 1 | `[BLOCKING]` | Per-habitat single-estimand sheets & controls. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 9 | 1 | `[BLOCKING]` | Split `CP0` → `CP0a`/`CP0b` + Tier-1 halt before AWS. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 10–12 | 1 | `[WORDING]` | Primary/secondary habitats, claim language, consistency. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 13 | 2 | `[BLOCKING]` | HARPE transfer bar, Gate B Floor-2 consistency, 90% denominator. | `VERIFIED_CLOSED (Fable)` | `e2e102c` |
| 14 | 2 | `[WORDING]` | Primary-source provenance evidence trail (`docs/PROVENANCE_SOURCE_LEDGER.md`). | `VERIFIED_CLOSED (Fable)` | `e2e102c` |
| 15 | 2 | `[WORDING]` | `DEV`-outcome guard in `CP0a`, Tier-1 GLM scope, MFASS `CAL` `ΔPSI` distribution. | `VERIFIED_CLOSED (Fable)` | `e2e102c` |
| 16 | 3 | `[BLOCKING]` | Suite 2 & Suite 7a (`dd-loss`) coarse `10-Mb` super-block flips + Suite 3 compressed accessible-site shift & centering. | `VERIFIED_CLOSED (Fable)` | `9db2bff` |
| 17 | 3 | `[BLOCKING]` | Habitat #2 single `100-kb` block unit (`353` `DEV` blocks) + block-local centering + exact `site × alt_allele` score DEFF (`W_eff = 458,176` within-block only). | `VERIFIED_CLOSED (Fable)` | `9db2bff` |
| 18 | 3 | `[BLOCKING]` | Withdrew post-hoc `1,000` floor (`N_eff >= 2,000` restored); demoted strict paralog-free MFASS (`N_eff = 161.2`); adopted GTEx v8 4-Tissue SpliceMap Primary (O.J.R. Option 2A). | `VERIFIED_CLOSED (Fable)` | `9db2bff` |
| 19 | 3 | `[BLOCKING]` | Ensembl BioMart paralog exclusion (`1,792` genes / `141` MFASS exons), HARPE exact Hamming `<= 3` + guard order, 24/24 SHA256SUMS. | `VERIFIED_CLOSED (Fable)` | `9db2bff` |
| 20 | 3 | `[WORDING]` | Committed `cp0a_downloads.json`, `declared_*` labels, exact binomials & closed `(0.058, 0.065]` gap, `λ̂`, doc leftovers, access-time explanation. | `VERIFIED_CLOSED (Fable)` | `9db2bff` |
| 21 | 4 | `[BLOCKING]` | **(Scoped — does not block `CP0b` entry):** (a) Define gene-level `REAL` null for GTEx v8 SpliceMap (handling 1–100+ sites/gene & within-event `sum=1` ties) in `NULL_SUITES_SPEC.md` before coding SpliceMap Suites 3–4; (b) Compute post-Floor-0 gene-clustered score-level DEFF on Habitat #1 `CAL (chr1)` in `CP0b` and restate `N_eff` before any `CP1-T1` `DEV` outcome read (escalate to O.J.R. if `< 2,000`). | `IN_PROGRESS (21a spec fixed; 21b runs in CP0b)` | — |
| 22 | 4 | `[WORDING]` | 8 small items due in `HANDOFF_CP0B.md`: Ensembl release (`116`) recorded; `FOUR_FLOOR_SPEC.md:52,65` examples updated; Habitat #1 near-binary `CAL` & `11%`/`23%` overlap noted; `W_eff = 458,176` labeled within-block only; Suite 3 germline shift rate–variance note; MFASS header vault presence-check note; `HANDOFF_CP0A_R2.md` deleted helper reworded as reported; standing rule forbidding uncommitted scripts from opening held-out files (`AGENTS.md`). | `FIXED_PENDING_VERIFICATION` | — |
