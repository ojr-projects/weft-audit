# Audit State & Debt Ledger — `WEFT-Audit`

> **GOVERNANCE UPDATE (2026-12-03 — Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY`):**
> Mechanical `500-LOC` / `2-mode` / `3-table` `AUDIT_DEBT` hard-halts are **RETIRED** (see `AGENTS.md` §3 & `docs/META_PLAN.md` §3). The builder may now hillclimb freely in **`SANDBOX` mode on `DEV`**, spawning fresh internal code/data integrity review subagents after substantial work, logging iterations in `LAB_NOTEBOOK.md`, pausing for the **"Stone's Throw" check**, and **self-submitting** frozen candidates for deep Claude Fable audit (`AUDIT 1` `DEV` freeze → `AUDIT 2` `VAL_DEV` → `AUDIT 3` `VAULT_FINAL`). **`VAL_DEV` and `VAULT_FINAL` remain strictly sealed throughout `SANDBOX`!**

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, stage data, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-audit` (`WEFT-Audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA/RNA Sequence Models)
- **Governance Mode:** **`SANDBOX — CP1-T1 ACTIVE ON DEV ONLY`** *(Two-Speed Governance adopted 2026-12-03 in `AGENTS.md` §3: open methodological hillclimbing on `DEV` logged in `LAB_NOTEBOOK.md`, spontaneous fresh internal code/data integrity review subagents, "Stone's Throw" pause, and builder-triggered freeze into `CONFIRMATORY — AUDIT 1`. `VAL_DEV` & `VAULT_FINAL` remain strictly **SEALED**; zero AWS spend before `AUDIT 1` clears; `src/weft_audit/cluster_test.py` stays frozen at `4ea8151` through `CP1-T1` per Pass 6 ruling.)*
- **Current Checkpoint:** **`CP1-T1` Active** *(Pass 6 + O.J.R. Steer 28(i) cleared `CP0b → CP1-T1` on 2026-12-03! Steer 29 [contiguous-block Booster CV + leaky-oracle null proof] executed FIRST before any `DEV` Booster figure; Steers 28(ii) & 30 due at `HANDOFF_CP1_T1.md` / `HANDOFF_AUDIT_1.md`.)*
- **AUDIT_DEBT:** **`GREEN — SANDBOX (`DEV` ONLY)`** *(Pass 6 verified Steers 23–27 closed; O.J.R. recorded Steer 28(i) approval in `docs/audit/AUDIT_LOG.md:745–750`.)*
- **Last Audited Commit:** `1c7053d` *(Pass 6, `CP0b` Pass-5 remediation audit, 2026-12-03; read at `fc963d4`; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Stage 1 (`CP1-T1`) **100% Local WSL2 (`<= 12T / 1h`, `< 10 GB` VRAM, `< 15 GB` scratch)**; Tier-2 AWS GPU (`CP0a-T2` / `CP1-T2`) **LOCKED until `AUDIT 1` clears**!
- **VAULT_FINAL & VAL_DEV Status:** **`SEALED`** *(Must remain completely untouched throughout `SANDBOX`! Every parser puts the vault exclusion guard as its very first statement; zero uncommitted scripts open held-out files.)*

## Two-Speed Governance Trackers (Superseding Mechanical Debt Caps per `AGENTS.md` §3)
| Tracker | Current State | Governance Rule |
|---|---|---|
| Active Mode | **`SANDBOX (DEV ONLY)`** | Open methodological hillclimbing on `DEV`; `VAL_DEV` & `VAULT_FINAL` physically sealed |
| Frozen Null Engine (`src/weft_audit/cluster_test.py`) | **Frozen at `4ea8151`** | Unchanged through `CP1-T1` per Pass 6 ruling (rank-9 Floor-2 QR deferred to `CP2`) |
| External Confirmatory Steers (Pass 6) | **28(i) CLOSED; 28(ii) & 29 IMPLEMENTED; 30 IN PROGRESS** | Verified by Claude Fable at builder-submitted `AUDIT 1` (`HANDOFF_CP1_T1.md`) |
| `CP1-T1` Habitats & Controls Completed (`DEV` only) | **Habitat #1 (done), Habitat #2 `v1` (done), Control #5B (done), Habitat #3 (scoring)** | Logged chronologically in `LAB_NOTEBOOK.md` |
| Spontaneous Fresh Internal Code/Data Review | **Scheduled post-Habitat #3** | Clean-context subagent inspects all `pilot/cp1_*.py` & `results/cp1_*.json` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | Scope, Splits, Provenance, Estimands, Formal 4-Floor & Null Specs, Gates | `CLEARED TO CP0a (Pass 2 + O.J.R.)` | `d8c32a3` *(Pass 2)* | `docs/audit/HANDOFF_PRE_CP0.md` |
| **`CP0a`** | Live downloads, 24 SHA256 split manifests, `CAL`-only ACF/ICC & `MDE_80%` + Steers 16–20 + Option 2A | `CLEARED TO CP0b (Pass 4 + O.J.R.)` | `9db2bff` *(Pass 4)* | `docs/audit/HANDOFF_CP0A_R2.md` |
| **`CP0b`** | Stage-1 Python prototype (`Gaussian`/`Bernoulli`/`NB`), 7+1 hostile null suites, Steer 21(b) `CAL` DEFF, & Steers 23–27 remediation | **`CLEARED TO CP1-T1 (Pass 6 + O.J.R.)`** | `1c7053d` *(Pass 6)* | `docs/audit/HANDOFF_CP0B_R2.md` |
| **`CP1-T1`** | Tier-1 100%-Local Smoke (`DEV` only: active Primary + #5B Control) → **Builder-Submitted `AUDIT 1` Before AWS** | **`IN PROGRESS (SANDBOX)`** | — | `docs/audit/HANDOFF_CP1_T1.md` *(upcoming)* |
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
| 21 | 4 | `[BLOCKING]` | Habitat #1 SpliceMap null spec (`21(a)`, replacement carried in Steer 25) & `CAL (chr1)` post-Floor-0 score-level DEFF (`21(b)`, reproduced by Fable: `N_eff > 2,000` even at max DEFF). | `VERIFIED_CLOSED (Fable)` | `6564426` |
| 22 | 4 | `[WORDING]` | All 8 wording/governance items (Ensembl release 116, `FOUR_FLOOR_SPEC`, Habitat #1 disclosures, `W_eff` label, Suite 3 note, MFASS header, standing rule in `AGENTS.md`). | `VERIFIED_CLOSED (Fable)` | `df5ad33` |
| 23 | 5 | `[BLOCKING]` | O.J.R. ratified continuation + `2-Mb` unit; committed full run ledger (`CP0B_RUN_LEDGER.md`); §1.4 escalation wording confirmed by O.J.R. (Steer 28(i)). | `VERIFIED_CLOSED (Fable)` | `1c7053d` |
| 24 | 5 | `[BLOCKING]` | Registered Check 8 `R8=200` + `R8=500` rule; 6/6 multi-habitat arms PASS; single `results/cp0b_null_suites_final.json` reads `"GATE_A_PASS": true`. | `VERIFIED_CLOSED (Fable)` | `1c7053d` |
| 25 | 5 | `[BLOCKING]` | Removed hard-coded oracle branch; circular-shift SpliceMap; unadjusted Suite 7a; Suite 2 both modes; Floor-3 unprojected Suite 4 oracle. | `VERIFIED_CLOSED (Fable)` | `1c7053d` |
| 26 | 5 | `[BLOCKING]` | In-fold nested-CV Booster + NB `ΔLL`, `1.69e-14` `block_local` parity, Suite 4c continuous `Pangolin` Floor-0 + `1-Mb` GC Floor-1B *(Booster null oracle carried in Steer 29)*. | `VERIFIED_CLOSED (Fable)` | `1c7053d` |
| 27 | 5 | `[WORDING]` | All 10 wording/metadata items addressed *(residue carried in Steer 30)*. | `VERIFIED_CLOSED (Fable)` | `1c7053d` |
| 28 | 6 | `[BLOCKING]` | (i) O.J.R. recorded approval of Option A + §1.4 wording (`AUDIT_LOG.md:745–750` — settled!); (ii) Rewrote `NULL_SUITES_SPEC.md` §§1.3–1.4 to the actual operating rule (3 repairs; any kill-level cell halts, commits verbatim, O.J.R. decides) at `e7caf42`. | `IMPLEMENTED — PENDING AUDIT 1` | `e7caf42` |
| 29 | 6 | `[BLOCKING]` | **(Scoped — blocks Booster gain figures from `DEV`):** Upgraded `nested_cv_sparse_booster` to contiguous-block CV folds; committed & ran `R=50` Booster null check with leaky full-data-screen broken oracle (`results/cp1_steer29_booster_null_oracle.json`, `STEER_29_PASS: true`: Gaussian `-0.00051` vs `+0.00010` `t=+4.13`; NB `-0.00126` vs `+0.00049` `t=+4.23`). | `IMPLEMENTED — PENDING AUDIT 1` | `4c5122e` |
| 30 | 6 | `[WORDING]` | 12 documentation/cleanup items addressed in `e7caf42` & `AUDIT_STATE.md` (Suite 7a adjusted-primary note; rank-9 Floor-2 QR deferred to `CP2`; Check 8 #2/#3 labels; `compute_power_certificate` in `src/`; Suite 1 Bernoulli `0.06` note; ledger/commit-order notes). | `IMPLEMENTED — PENDING AUDIT 1` | `e7caf42` |
