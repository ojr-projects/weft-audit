# Audit State & Debt Ledger — `WEFT-Audit`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, stage data, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-audit` (`WEFT-Audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA/RNA Sequence Models)
- **Current Checkpoint:** **`CP0a` Pass-3 Remediation Complete → HALT (`AUDIT_DEBT = RED`) Awaiting Claude Fable Pass 4 Verification & O.J.R. Decision on Habitat #1 MFASS**
- **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** *(Pass 2 Steers 3, 6, 13, 14, 15 `VERIFIED_CLOSED` in Pass 3 @ `e2e102c`. Pass 3 Steers 16–20 remediated: Suite 2 & Suite 7a switched to `10-Mb` coarse super-block flips; Habitat #2 locked to single `100-kb` block unit [`353` `DEV` blocks] + block-local centering on exact `site × alt_allele` unit [`W_eff = 458,175.5`]; MFASS strict Ensembl BioMart paralog exclusion + valid-outcome recount applied [`N_dev = 638`, `50` exons, `N_eff = 161.2` → **FAILS Gate B Condition 2, escalated to O.J.R.**]; HARPE upgraded to 100% exact Hamming `<= 3` clustering + reader guard ordering fixed; `results/cp0a_downloads.json` committed. ZERO `CP0b` estimator/null code written. Halted awaiting Fable Pass 4 via `docs/audit/HANDOFF_CP0A_R2.md`.)*
- **Last Audited Commit:** `e2e102c` *(Pass 3, `CP0a` audit, 2026-12-02; read at `6b809b9`; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Stage 1 (`CP0a` → `CP0b` → `CP1-T1`) **100% Local WSL2 (`<= 12T / 1h`, `< 10 GB` VRAM, `< 15 GB` scratch)**; Tier-2 AWS GPU (`CP0a-T2` / `CP1-T2`) **LOCKED behind mandatory audited halt `HANDOFF_CP1_T1.md`**!
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off! Zero `VAULT_FINAL` outcomes read in `CP0a`.)*

## Open Decision Required from O.J.R. (Steer 18 — Habitat #1 MFASS)
Under strict Ensembl BioMart training-chromosome paralog exclusion (`SpliceAI`/`Pangolin` protocol, Steer 19) + valid-outcome recount (Steer 18), Habitat #1 MFASS collapses to **`N_dev = 638` variants (`50` exons, `CAL ICC = 0.196`, `DEFF = 3.957`, `N_eff = 161.2`, Floor-2 order-1 `MDE_80% = 0.721σ` / single-cell `ΔR² = 0.130`)**. Per Fable's binding default in Steer 18, the post-hoc `N_eff = 1,000` band was withdrawn from Gate B Condition 2 (`N_eff >= 2,000` restored), so **Habitat #1 MFASS FAILS Gate B Condition 2**. Whether Habitat #1 is (a) demoted to non-gating (leaving a 2-of-2 gating Tier-1 on Habitats #2 & #3, or replacing #1 with a higher-$N$ synthetic splicing library such as Rosenberg 2015 A5SS MPSA), or (b) overridden to stay gating, is **O.J.R.'s explicit decision** (to be recorded here before `CP0b`/`CP1-T1`).

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` | `2` |
| Core statistical / evaluation LOC added since last audit *(CP0a manifest/paralog/power scripts only; ZERO estimator/null LOC)* | `0` | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers *(Pass 3 Steers 16–20 fixed pending Fable Pass 4 verification; Steer 18 also awaits O.J.R. decision)* | `5` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | Scope, Splits, Provenance, Estimands, Formal 4-Floor & Null Specs, Gates | `CLEARED TO CP0a (Pass 2 + O.J.R.)` | `d8c32a3` *(Pass 2)* | `docs/audit/HANDOFF_PRE_CP0.md` |
| **`CP0a`** | Live downloads, 20 SHA256 split manifests, `CAL`-only ACF/ICC & `MDE_80%` *(ZERO estimator code; zero `GSE296340`)* + Pass 3 Steers 16–20 remediation | **`PASS-3 REMEDIATED — AWAITING FABLE PASS 4 & O.J.R.`** | `e2e102c` *(Pass 3)* | `docs/audit/HANDOFF_CP0A_R2.md` |
| **`CP0b`** | Stage-1 Python prototype (`Gaussian`/`Bernoulli`/`NB`) & 7+1 hostile null suites + fresh-seed confirmation | `LOCKED (needs Pass 4 clearance)` | — | — |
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
| 16 | 3 | `[BLOCKING]` | Suite 2 & Suite 7a (`dd-loss`) null-flip identity + Suite 3 circular shift & centering spec. Fixed in `docs/NULL_SUITES_SPEC.md`: Suite 2 flips at `10-Mb` super-blocks (`14` CAL + `15` DEV = `29` coarse units vs `228` `1-Mb` test blocks); Suite 7a `dd-loss` flips at `10-Mb` super-blocks (`14` coarse units vs `40` exons); Suite 3 shifts compressed `N_acc` `[ts, tv1, tv2]` array (zero masked/ref-mismatched bases); Suites 3 & 4 explicitly run Habitat #2's block-local centering. | `FIXED_PENDING_VERIFICATION` | — |
| 17 | 3 | `[BLOCKING]` | Habitat #2 clustering unit, `DEV`-side centering spec & exact `site × alt_allele` DEFF. Fixed in `pilot/cp0a_habitat2_germline.py`, `FOUR_FLOOR_SPEC.md` §§2–3, `NULL_SUITES_SPEC.md`, `PROVENANCE_AND_ESTIMANDS.md`, `SPLIT_PROTOCOL.md`, `ROADMAP.md`: locked single unit **`100-kb` blocks (`353` `DEV` blocks)** + block-local within-`(100-kb block × alt_slot)` centering (zero cross-block coupling; §2 explicitly amended); exact `site × alt_allele` `CAL` Floor-2 score DEFF p90 `= 1.4267` → **`W_eff = 458,175.5 >> 2,000`** (`scalar DEFF = 51.61` → `W_eff = 12,666.9 >> 2,000`; `ΔLL_CAL = +0.00657 bits/(site×allele)`). | `FIXED_PENDING_VERIFICATION` | — |
| 18 | 3 | `[BLOCKING]` | Habitat #1 MFASS missed power bar & Gate B rewritten. Fixed in `ROADMAP.md`, `pilot/cp0a_habitat1_mfass.py`, `SPLIT_PROTOCOL.md`: withdrew post-hoc `1,000` floor (restored `N_eff >= 2,000`), logged order-1/targeted/`dd-loss` restriction as dated post-measurement amendment (2026-12-02), restored power falsifier & uninformative-null card note, recounted valid-outcome strict Ensembl paralog-free `N_eff = 161.2` (`N_dev = 638`, `50` exons) → **FAILS Gate B Condition 2; escalated to O.J.R.** | `FIXED_PENDING_VERIFICATION (O.J.R. DECISION NEEDED)` | — |
| 19 | 3 | `[BLOCKING]` | MFASS paralog exclusion, HARPE exact Hamming `<= 3` clustering & reader guard order. Fixed in `pilot/cp0a_fetch_mfass_paralogs.py` (`705/705` GRCh38 exons mapped via Ensembl BioMart), `pilot/cp0a_habitat1_mfass.py`, `pilot/cp0a_habitat3_harpe.py` (exact 4-block pigeonhole Hamming `<= 3`, `100%` recall; `CAL` guard strictly precedes score parse), `SPLIT_PROTOCOL.md`, `PROVENANCE_AND_ESTIMANDS.md`; all 20 manifests re-hashed (`splits/SHA256SUMS.txt` 20/20 `OK`). | `FIXED_PENDING_VERIFICATION` | — |
| 20 | 3 | `[WORDING]` | Committed `results/cp0a_downloads.json` (`14` files, `901.75 MiB`), programmatic `gse296340_files_on_disk_count: 0`, `declared_*` flag labels, Gate B cond. 1 wording for Habitat #2, `NULL_SUITES_SPEC.md` §1.4 exact binomial numbers + closed `(0.058, 0.065]` gap + `λ̂` definition, doc leftovers (`PROVENANCE_AND_ESTIMANDS.md:33`, `ROADMAP.md:5,92,97`, `README.md`), HARPE docstring cleanup, and factual explanation of `22:49:59` & `22:54:39–40` file `atime`s in `HANDOFF_CP0A_R2.md`. | `FIXED_PENDING_VERIFICATION` | — |
