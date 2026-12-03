# Audit State & Debt Ledger — `WEFT-Audit`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, stage data, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-audit` (`WEFT-Audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA/RNA Sequence Models)
- **Current Checkpoint:** **`CP0a` Pass-3 Remediation (+ O.J.R. Option 2A Habitat #1 Replacement) Complete → HALT (`AUDIT_DEBT = RED`) Awaiting Claude Fable Pass 4 Verification**
- **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** *(Pass 2 Steers 3, 6, 13, 14, 15 `VERIFIED_CLOSED` in Pass 3 @ `e2e102c`. Pass 3 Steers 16–20 remediated + O.J.R. 2026-12-03 Option 2A executed: Suite 2 & Suite 7a switched to `10-Mb` coarse super-block flips [`29` units Suite 2; `24` units on GTEx SpliceMap `CAL` Suite 7a]; Habitat #2 locked to single `100-kb` block unit [`353` `DEV` blocks] + block-local centering on exact `site × alt_allele` unit [`W_eff = 458,175.5`]; MFASS strict Ensembl paralog filter collapsed `DEV` to `N_eff = 161.2`, so O.J.R. demoted MFASS to non-gating and adopted **GTEx v8 4-Tissue SpliceMap** [`1,792` strict paralog-free genes, `DEV` `N_eff = 6,403` `5'ss` / `7,716` `3'ss` across `502` genes] as Habitat #1 Primary; HARPE upgraded to 100% exact Hamming `<= 3` clustering + reader guard ordering fixed; 24/24 manifests SHA256-verified `OK`; `results/cp0a_downloads.json` committed [`1,014.4 MiB`, `0` `GSE296340` files]. ZERO `CP0b` estimator/null code written. Halted awaiting Fable Pass 4 via `docs/audit/HANDOFF_CP0A_R2.md`.)*
- **Last Audited Commit:** `e2e102c` *(Pass 3, `CP0a` audit, 2026-12-02; read at `6b809b9`; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Stage 1 (`CP0a` → `CP0b` → `CP1-T1`) **100% Local WSL2 (`<= 12T / 1h`, `< 10 GB` VRAM, `< 15 GB` scratch)**; Tier-2 AWS GPU (`CP0a-T2` / `CP1-T2`) **LOCKED behind mandatory audited halt `HANDOFF_CP1_T1.md`**!
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off! Zero `VAULT_FINAL` outcomes read in `CP0a`.)*

## O.J.R. Decision Recorded — Steer 18 / Habitat #1 Replacement (2026-12-03, Option 2A)
Under strict Ensembl BioMart training-chromosome paralog exclusion (Steer 19) + valid-outcome recount (Steer 18), MFASS collapsed to `N_dev = 638` (`50` exons, `N_eff = 161.2 << 2,000`), failing Gate B Condition 2 after withdrawal of the post-hoc `1,000` floor. **O.J.R. decided (2026-12-03):** (1) demote strict paralog-free MFASS to **`SECONDARY — NON-GATING`**, and (2) replace Habitat #1's primary splicing arm with **GTEx v8 4-Tissue SpliceMap** (Option 2A — Wagner et al. *Nat. Genet.* 2023, Zenodo `10.5281/zenodo.6408906`; `Brain_Cortex`, `Heart_Left_Ventricle`, `Liver`, `Testis`) on the `1,792` strictly Ensembl BioMart paralog-free protein-coding genes across `chr1,3,5,7,9`, folded into `CP0a` Pass 4 before entering `CP0b`. Result: `DEV (chr3, chr5)` has **`17,103` sites** (`8,511` `5'ss` / `8,592` `3'ss`) across **`502` independent genes**, yielding **`N_eff = 6,403` (`5'ss`) and `7,716` (`3'ss`)** (`>= 2,146` even at conservative `ICC = 0.10`), cleanly clearing the restored `N_eff >= 2,000` bar!

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` | `2` |
| Core statistical / evaluation LOC added since last audit *(CP0a manifest/paralog/power scripts only; ZERO estimator/null LOC)* | `0` | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers *(Pass 3 Steers 16–20 fixed + O.J.R. Option 2A executed, pending Fable Pass 4 verification)* | `5` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | Scope, Splits, Provenance, Estimands, Formal 4-Floor & Null Specs, Gates | `CLEARED TO CP0a (Pass 2 + O.J.R.)` | `d8c32a3` *(Pass 2)* | `docs/audit/HANDOFF_PRE_CP0.md` |
| **`CP0a`** | Live downloads, 24 SHA256 split manifests, `CAL`-only ACF/ICC & `MDE_80%` *(ZERO estimator code; zero `GSE296340`)* + Pass 3 Steers 16–20 remediation + O.J.R. Option 2A | **`PASS-3 REMEDIATED — AWAITING FABLE PASS 4`** | `e2e102c` *(Pass 3)* | `docs/audit/HANDOFF_CP0A_R2.md` |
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
| 16 | 3 | `[BLOCKING]` | Suite 2 & Suite 7a (`dd-loss`) null-flip identity + Suite 3 circular shift & centering spec. Fixed in `docs/NULL_SUITES_SPEC.md`: Suite 2 flips at `10-Mb` super-blocks (`14` CAL + `15` DEV = `29` coarse units vs `228` `1-Mb` test blocks); Suite 7a `dd-loss` flips at `10-Mb` super-blocks (`24` coarse units across `501` GTEx SpliceMap `CAL` genes, $2^{24}$ states); Suite 3 shifts compressed `N_acc` `[ts, tv1, tv2]` array (zero masked/ref-mismatched bases); Suites 3 & 4 explicitly run Habitat #2's block-local centering. | `FIXED_PENDING_VERIFICATION` | — |
| 17 | 3 | `[BLOCKING]` | Habitat #2 clustering unit, `DEV`-side centering spec & exact `site × alt_allele` DEFF. Fixed in `pilot/cp0a_habitat2_germline.py`, `FOUR_FLOOR_SPEC.md` §§2–3, `NULL_SUITES_SPEC.md`, `PROVENANCE_AND_ESTIMANDS.md`, `SPLIT_PROTOCOL.md`, `ROADMAP.md`: locked single unit **`100-kb` blocks (`353` `DEV` blocks)** + block-local within-`(100-kb block × alt_slot)` centering (zero cross-block coupling; §2 explicitly amended); exact `site × alt_allele` `CAL` Floor-2 score DEFF p90 `= 1.4267` → **`W_eff = 458,175.5 >> 2,000`** (`scalar DEFF = 51.61` → `W_eff = 12,666.9 >> 2,000`; `ΔLL_CAL = +0.00657 bits/(site×allele)`). | `FIXED_PENDING_VERIFICATION` | — |
| 18 | 3 | `[BLOCKING]` | Habitat #1 MFASS missed power bar & Gate B rewritten. Fixed in `ROADMAP.md`, `pilot/cp0a_habitat1_mfass.py`, `pilot/cp0a_habitat1_gtex_splicemap.py`, `SPLIT_PROTOCOL.md`: withdrew post-hoc `1,000` floor (restored `N_eff >= 2,000`); recounted valid-outcome strict paralog-free MFASS `N_eff = 161.2` (fails Gate B cond. 2); per **O.J.R. 2026-12-03 Option 2A decision**, demoted MFASS to non-gating secondary and adopted **GTEx v8 4-Tissue SpliceMap** (`1,792` strict paralog-free genes; `DEV` `N_eff = 6,403` `5'ss` / `7,716` `3'ss` across `502` genes, clearing `>= 2,000` even at `ICC = 0.10`). | `FIXED_PENDING_VERIFICATION` | — |
| 19 | 3 | `[BLOCKING]` | Paralog exclusion (MFASS & GTEx SpliceMap), HARPE exact Hamming `<= 3` clustering & reader guard order. Fixed in `pilot/cp0a_fetch_gtex_splicemap_paralogs.py` (`5,756` GRCh38 PC genes queried → `1,792` strict paralog-free), `pilot/cp0a_habitat1_gtex_splicemap.py`, `pilot/cp0a_fetch_mfass_paralogs.py` (`705/705` exons), `pilot/cp0a_habitat1_mfass.py`, `pilot/cp0a_habitat3_harpe.py` (exact 4-block pigeonhole Hamming `<= 3`, `100%` recall; `CAL` guard strictly precedes score parse); all **24/24** manifests re-hashed (`splits/SHA256SUMS.txt` `24/24 OK`). | `FIXED_PENDING_VERIFICATION` | — |
| 20 | 3 | `[WORDING]` | Committed `results/cp0a_downloads.json` (`23` files, `1,014.4 MiB`), programmatic `gse296340_files_on_disk_count: 0`, `declared_*` flag labels, Gate B cond. 1 wording for Habitat #2, `NULL_SUITES_SPEC.md` §1.4 exact binomial numbers + closed `(0.058, 0.065]` gap + `λ̂` definition, doc leftovers (`PROVENANCE_AND_ESTIMANDS.md:33`, `ROADMAP.md:5,92,97`, `README.md`), HARPE docstring cleanup, and factual explanation of `22:49:59` & `22:54:39–40` file `atime`s in `HANDOFF_CP0A_R2.md`. | `FIXED_PENDING_VERIFICATION` | — |
