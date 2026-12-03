# Audit State & Debt Ledger — `WEFT-Audit`

> **GOVERNANCE UPDATE (2026-12-03 — Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY`):**
> Mechanical `500-LOC` / `2-mode` / `3-table` `AUDIT_DEBT` hard-halts are **RETIRED** (see `AGENTS.md` §3 & `docs/META_PLAN.md` §3). The builder may now hillclimb freely in **`SANDBOX` mode on `DEV`**, spawning fresh internal code/data integrity review subagents after substantial work, logging iterations in `LAB_NOTEBOOK.md`, pausing for the **"Stone's Throw" check**, and **self-submitting** frozen candidates for deep Claude Fable audit (`AUDIT 1` `DEV` freeze → `AUDIT 2` `VAL_DEV` → `AUDIT 3` `VAULT_FINAL`). **`VAL_DEV` and `VAULT_FINAL` remain strictly sealed throughout `SANDBOX`!**

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, stage data, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-audit` (`WEFT-Audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA/RNA Sequence Models)
- **Current Checkpoint:** **`CP0b` REMEDIATION COMPLETE — Awaiting Claude Fable Pass 6 Audit (`docs/audit/HANDOFF_CP0B_R2.md`)** — All Pass 5 Steers `23–27` addressed; frozen fresh-seed confirmation (`4ea8151`, `weft-audit-cp0b-r2-confirm-v2`) wrote directly to `results/cp0b_null_suites_final.json` with **`GATE_A_PASS: true`** (23/23 null cells PASS at `R=200` with ZERO expansions, 6/6 multi-habitat Check 8 arms PASS at `R8=200`, 2/2 Steer 26 checks PASS).
- **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** *(Mandatory `CP0b` remediation halt awaiting Fable Pass 6. FORBIDDEN to touch any positive `DEV` residuals [`CP1-T1`], launch discovery sweeps, write Rust code, or incur AWS spend until Fable Pass 6 + O.J.R. sign off on `docs/audit/HANDOFF_CP0B_R2.md`!)*
- **Last Audited Commit:** `6564426` *(Pass 5, `CP0b` audit, 2026-12-03; read at `6eb6457`; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Stage 1 (`CP0a` → `CP0b` → `CP1-T1`) **100% Local WSL2 (`<= 12T / 1h`, `< 10 GB` VRAM, `< 15 GB` scratch)**; Tier-2 AWS GPU (`CP0a-T2` / `CP1-T2`) **LOCKED behind mandatory audited halt `HANDOFF_CP1_T1.md`**!
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off! Zero `VAULT_FINAL` outcome values read; ZERO positive `DEV` discovery outcomes read — only Suite 2 reads ENCODE PRO-cap `chr8` biological replicate counts with zero model predictions joined per `NULL_SUITES_SPEC.md` Suite 2; every script touching any `DEV` file was committed prior to execution per `AGENTS.md` §2.4.)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since Pass 5 (`6564426`) *(in-fold nested-CV Booster + NB `ΔLL`, Floor-2 `C_12df` QR projection, `c_eff` `MDE_80%`, block-grouped ridge CV)* | `1` *(remediation)* | `2` |
| Core statistical / evaluation LOC added since Pass 5 (`6564426`) *(`src/weft_audit/*.py`: `942` total lines, `+165` LOC since `6564426`)* | `165` | `500` |
| Distinct real-data discovery / benchmark tables since last audit *(ZERO `DEV` positive discovery runs!)* | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers *(Pass 5 Steers `23–27` fixed, pending Fable Pass 6 verification)* | `5` *(HALT)* | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | Scope, Splits, Provenance, Estimands, Formal 4-Floor & Null Specs, Gates | `CLEARED TO CP0a (Pass 2 + O.J.R.)` | `d8c32a3` *(Pass 2)* | `docs/audit/HANDOFF_PRE_CP0.md` |
| **`CP0a`** | Live downloads, 24 SHA256 split manifests, `CAL`-only ACF/ICC & `MDE_80%` + Steers 16–20 + Option 2A | `CLEARED TO CP0b (Pass 4 + O.J.R.)` | `9db2bff` *(Pass 4)* | `docs/audit/HANDOFF_CP0A_R2.md` |
| **`CP0b`** | Stage-1 Python prototype (`Gaussian`/`Bernoulli`/`NB`), 7+1 hostile null suites, Steer 21(b) `CAL` DEFF, & Steers 23–27 remediation | **`REMEDIATED — HALTED FOR PASS 6`** | `6564426` *(Pass 5)* | `docs/audit/HANDOFF_CP0B_R2.md` |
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
| 21 | 4 | `[BLOCKING]` | Habitat #1 SpliceMap null spec (`21(a)`, replacement carried in Steer 25) & `CAL (chr1)` post-Floor-0 score-level DEFF (`21(b)`, reproduced by Fable: `N_eff > 2,000` even at max DEFF). | `VERIFIED_CLOSED (Fable)` | `6564426` |
| 22 | 4 | `[WORDING]` | All 8 wording/governance items (Ensembl release 116, `FOUR_FLOOR_SPEC`, Habitat #1 disclosures, `W_eff` label, Suite 3 note, MFASS header, standing rule in `AGENTS.md`). | `VERIFIED_CLOSED (Fable)` | `df5ad33` |
| 23 | 5 | `[BLOCKING]` | (i) O.J.R. ratified continuation + `2-Mb` unit (`AUDIT_LOG.md:622–626`) and approved Option A Floor-2 `C_12df` QR fix after committed `r2-confirm-v1` `suite1_bernoulli=21/200` (`822b02f`); (ii) Committed full run ledger (`docs/audit/CP0B_RUN_LEDGER.md`); (iii) Amended `NULL_SUITES_SPEC.md` §1.4 with O.J.R.-confirmed escalation wording. | `FIXED_PENDING_VERIFICATION` | — |
| 24 | 5 | `[BLOCKING]` | Registered Check 8 `R8=200` + `R8=500` expansion rule (`NULL_SUITES_SPEC.md` §3); ran Check 8 across ALL 3 Primary habitats' real `CAL` block structures (`6/6 PASS`, zero expansions); single committed confirmation file (`results/cp0b_null_suites_final.json`) reads **`"GATE_A_PASS": true`**. | `FIXED_PENDING_VERIFICATION` | — |
| 25 | 5 | `[BLOCKING]` | Removed hard-coded `oracle_failed=True` branch (every oracle reported strictly as measured; 4 low-ICC arms explicitly `reference_only`); switched SpliceMap Suites 3a/4a to dependence-preserving genomic circular shift; dropped Suite 7a linear adjustment in primary `REAL` cell (reporting adjusted diagnostic alongside); reported Suite 2 with & without GC adjustment; aligned Suite 4 broken oracle to Floor-3 order-2 without order-1 re-projection. | `FIXED_PENDING_VERIFICATION` | — |
| 26 | 5 | `[BLOCKING]` | Closed all 4 `CP1-T1` path gaps: (a) true inside-fold nested-CV Booster + exact NB `ΔLL` + null check (`dR2=-0.00010`, `dLL=-0.00058`); (b) `src/` `block_local_center=True` parity vs Suite 3b (`max|G|=1.69e-14`, `max|T|=1.56e-13`); (c) Suite 4c continuous informative `Pangolin` Floor-0 + real `1-Mb` GC% Floor-1B refit (`F2 9/200`, `F3 6/200`). | `FIXED_PENDING_VERIFICATION` | — |
| 27 | 5 | `[WORDING]` | All 10 items fixed: runner writes `results/cp0b_null_suites_final.json` directly + logs CLI; max DEFF (`2.82/3.14`) & `5-Mb` median note reported; unified gene-wide `blk2mb` (`101` `CAL`, `128` `DEV` logged in `cp0b_stage_assets.py`); Pangolin commit `5cf94b8d` logged; PRO-cap 17× depth ratio explained; stale spec text & `FOUR_FLOOR_SPEC.md` §4 aligned; pooled median `λ̂` implemented; block-grouped ridge CV in `glm_floors.py`. | `FIXED_PENDING_VERIFICATION` | — |
