# Audit State & Debt Ledger — `WEFT-Audit`

> **GOVERNANCE UPDATE (2026-12-03 — Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY`):**
> Mechanical `500-LOC` / `2-mode` / `3-table` `AUDIT_DEBT` hard-halts are **RETIRED** (see `AGENTS.md` §3 & `docs/META_PLAN.md` §3). The builder may now hillclimb freely in **`SANDBOX` mode on `DEV`**, spawning fresh internal code/data integrity review subagents after substantial work, logging iterations in `LAB_NOTEBOOK.md`, pausing for the **"Stone's Throw" check**, and **self-submitting** frozen candidates for deep Claude Fable audit (`AUDIT 1` `DEV` freeze → `AUDIT 2` `VAL_DEV` → `AUDIT 3` `VAULT_FINAL`). **`VAL_DEV` and `VAULT_FINAL` remain strictly sealed throughout `SANDBOX`!**

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, stage data, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-audit` (`WEFT-Audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA/RNA Sequence Models)
- **Governance Mode:** **`CLOSED — CLEAN KILL (O.J.R. Decision, 2026-12-04)`** *(See [`KILL_REPORT.md`](KILL_REPORT.md). Track terminated cleanly at `CP1-T1` following Claude Fable Pass 7 `AUDIT 1` and Steer 31 Habitat #3 attribution.)*
- **Current Checkpoint:** **`CP1-T1` Falsified — CLEAN KILL** *(Strict pre-registered Tier-1 Gate B verdict: **`1 of 3` Primary Habitats passed** → `NARROW_OR_PIVOT_HALT_AWS_CONSULT_OJR`; Steer 31 attribution showed the sole pass [#3 HARPE DPR] is a shared synthetic-plasmid domain-shift + junction residual with zero transfer to endogenous `chr8` PRO-cap [`r = -0.062 / -0.045`]; O.J.R. elected Clean Kill.)*
- **AUDIT_DEBT:** **`CLOSED (CLEAN KILL)`** *(Pass 7 verified Steers 28(ii), 29, 30 closed; Steer 31 attribution executed at `ed595dc` and motivated the kill; Steers 32–36 wording/scope corrections incorporated into `KILL_REPORT.md` and `ROADMAP.md`.)*
- **Last Audited Commit:** `0c933a3` *(Pass 7 `AUDIT 1`, read at `e678c60`, 2026-12-03; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Stage 1 (`CP1-T1`) **100% Local WSL2 (\$0.00 AWS spend)**; Tier-2 AWS (`CP0a-T2`/`CP1-T2`) and Stage-2 Rust (`CP2+`) **CANCELLED**.
- **VAULT_FINAL & VAL_DEV Status:** **`PERMANENTLY SEALED (UNTOUCHED)`** *(24/24 SHA256 manifests verified `OK` in Pass 7; zero held-out access occurred at any point in this track.)*

## Two-Speed Governance Trackers (Final Closeout State)
| Tracker | Current State | Governance Rule |
|---|---|---|
| Active Mode | **`CLOSED — CLEAN KILL`** | `KILL_REPORT.md` committed; `VAL_DEV` & `VAULT_FINAL` permanently sealed; \$0 AWS spend; zero Stage-2 Rust |
| Frozen Null Engine (`src/weft_audit/cluster_test.py`) | **Frozen at `4ea8151`** (`0` lines diff!) | Preserved as calibrated `CP0b` Gate-A verified Stage-1 reference (`GATE_A_PASS: true`) |
| External Confirmatory Steers (Pass 7) | **28(ii), 29, 30 `VERIFIED_CLOSED`; 31 Executed (`ed595dc`); 32–36 Reflected in `KILL_REPORT.md`** | No `VAL_DEV`/`VAULT_FINAL` runs or Tier-2 sweeps executed |
| `CP1-T1` Habitats & Controls Completed (`DEV` only) | **ALL COMPLETE:** #1 SpliceMap (`FAIL`), #2 Germline `v1`+`v2` (`FAIL`), #3 HARPE (`PASS` as written, failed Steer 31 attribution), Control #5B (`inconclusive/suggestive`) | Programmatically recorded in `results/cp1_*.json`; summarized in `KILL_REPORT.md` |
| Spontaneous Fresh Internal Code/Data Review | **COMPLETED (`487c6fb7`) — ALL P1/P2/P3 FIXED & RE-RUN** | Clean-context review fixed 3 P1 bugs (Hab2) & 4 P2 items (Hab1) before freeze (`5c03fae`, `4a25c28`, `8605b51`) |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | Scope, Splits, Provenance, Estimands, Formal 4-Floor & Null Specs, Gates | `CLEARED TO CP0a (Pass 2 + O.J.R.)` | `d8c32a3` *(Pass 2)* | `docs/audit/HANDOFF_PRE_CP0.md` |
| **`CP0a`** | Live downloads, 24 SHA256 split manifests, `CAL`-only ACF/ICC & `MDE_80%` + Steers 16–20 + Option 2A | `CLEARED TO CP0b (Pass 4 + O.J.R.)` | `9db2bff` *(Pass 4)* | `docs/audit/HANDOFF_CP0A_R2.md` |
| **`CP0b`** | Stage-1 Python prototype (`Gaussian`/`Bernoulli`/`NB`), 7+1 hostile null suites, Steer 21(b) `CAL` DEFF, & Steers 23–27 remediation | `CLEARED TO CP1-T1 (Pass 6 + O.J.R.)` | `1c7053d` *(Pass 6)* | `docs/audit/HANDOFF_CP0B_R2.md` |
| **`CP1-T1`** | Tier-1 100%-Local Smoke (`DEV` only: Primary #1, #2, #3 + Secondary PRO-cap + Control #5B) + Pass 7 `AUDIT 1` + Steer 31 Attribution | **`FALSIFIED — CLEAN KILL (O.J.R. 2026-12-04)`** | `0c933a3` *(Pass 7)* | `docs/audit/HANDOFF_CP1_T1.md` · `KILL_REPORT.md` |
| **`CP0a-T2` / `CP1-T2`** | Tier-2 provenance/split lock + AWS GPU Smoke (#4, #6) | `CANCELLED (CLEAN KILL)` | — | — |
| **`CP2`** | Shared `weft-core` + PyO3 `pip install weft-audit` package | `CANCELLED (CLEAN KILL)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` Audit Card Registry | `CANCELLED (CLEAN KILL)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Release Trio | `CANCELLED (CLEAN KILL)` | — | — |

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
| 28 | 6 | `[BLOCKING]` | (i) O.J.R. recorded approval of Option A + §1.4 wording (`AUDIT_LOG.md:745–750`); (ii) Rewrote `NULL_SUITES_SPEC.md` §§1.3–1.4 to actual operating rule (`e7caf42`). | `VERIFIED_CLOSED (Fable)` | `e7caf42` |
| 29 | 6 | `[BLOCKING]` | Contiguous-block CV folds in `nested_cv_sparse_booster` + `R=50` Booster null/oracle check (`results/cp1_steer29_booster_null_oracle.json`, `STEER_29_PASS: true`). | `VERIFIED_CLOSED (Fable)` | `4c5122e` |
| 30 | 6 | `[WORDING]` | 12 documentation/cleanup items addressed (`e7caf42`, `ac1d9df`, `3455bd4`; harmless dead conditional at `pilot/cp0b_run_nulls.py:804` moot on track kill). | `VERIFIED_CLOSED (Fable)` | `e7caf42` |
| 31 | 7 | `[BLOCKING]` | Habitat #3 HARPE attribution: dinucleotide+cubic baselines (`B0..B4`), junction vs strictly/deep interior partition, shared vs clean 1-feat `dd-pred`, 1-df endogenous `chr8` PRO-cap cross-check, outcome transform reconciliation. Executed (`ed595dc`), showed shared synthetic-plasmid domain-shift + junction residual with zero endogenous transfer (`r = -0.062 / -0.045`), motivating Clean Kill. | `EXECUTED — CLOSED BY CLEAN KILL` | `ed595dc` |
| 32 | 7 | `[BLOCKING]` scoped | Habitat #2 streaming Floor-2/3 parity/null check & un-folded mirror-pair disclosure. Scoped to quoting Hab2 Floor-2/3 hits or `VAL_DEV` runs; hits omitted as findings in `KILL_REPORT.md` and `VAL_DEV` cancelled. | `CLOSED BY CLEAN KILL` | — |
| 33–36 | 7 | `[WORDING]` | `Roulette` non-ceiling wording, Control #5B honest inconclusive reporting, Habitat #1 table/DEFF/wording fixes, hype-adjective purge across closeout docs. Applied in `KILL_REPORT.md`, `ROADMAP.md`, `LAB_NOTEBOOK.md`, `AUDIT_STATE.md`. | `CLOSED BY CLEAN KILL` | — |
