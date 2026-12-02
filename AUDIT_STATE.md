# Audit State & Debt Ledger — `WEFT-Audit`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, stage data, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-audit` (`WEFT-Audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA/RNA Sequence Models)
- **Current Checkpoint:** **`CP0a` Complete → HALT (`AUDIT_DEBT = RED`) Awaiting Claude Fable Pass 3 Verification**
- **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** *(CP0a boundary reached per O.J.R. 2026-12-02 scoped decision item 4! All 20 Tier-1 manifests SHA256-locked, `CAL`-only ACF/ICC/power checks completed with zero estimator/null code and zero `GSE296340` staging, and Pass 2 Steers 3, 6, 13, 14, 15 remediated. Halted awaiting Fable Pass 3 via `docs/audit/HANDOFF_CP0A.md` before entering `CP0b`.)*
- **Last Audited Commit:** `d8c32a3` *(Pass 2, `Pre-CP0` verification, 2026-12-02; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Stage 1 (`CP0a` → `CP0b` → `CP1-T1`) **100% Local WSL2 (`<= 12T / 1h`, `< 10 GB` VRAM, `< 15 GB` scratch)**; Tier-2 AWS GPU (`CP0a-T2` / `CP1-T2`) **LOCKED behind mandatory audited halt `HANDOFF_CP1_T1.md`**!
- **VAULT_FINAL Status:** `SEALED` *(Must remain untouched until `CP3` is signed off! Zero `VAULT_FINAL` outcomes read in `CP0a`.)*

## O.J.R. Decision — Scoped `CP0a` Entry (2026-12-02) — Executed & Returned to `RED`
All 4 conditions of O.J.R.'s 2026-12-02 scoped `CP0a` entry were strictly obeyed:
1. **Steer 3:** Zero `GSE296340` / Arm 5A download, manifest, or staging occurred; split copied verbatim from `weft-phase @ 781a0b7` and Arm 5A deferred to Stage 2 matching `weft-phase`.
2. **Steers 6 & 13:** Fixed in `docs/NULL_SUITES_SPEC.md`, `docs/FOUR_FLOOR_SPEC.md`, `docs/PROVENANCE_AND_ESTIMANDS.md`, and `ROADMAP.md`; zero `CP0b` estimator/null code written; zero HARPE outcome-vs-model comparison performed.
3. **Steers 14 & 15:** Delivered `docs/PROVENANCE_SOURCE_LEDGER.md` (DOIs, verified ENCODE `ProCapNet fold_3` JSON, corrected `Puffin` aggregated tracks & `nuCpos` Kato 2021), enforced `DEV`-outcome guard (`CAL`-only variance/ACF/ICC), trimmed Suite 1 to Tier-1 GLM families, cleaned wording/restated chroms, and reported MFASS `CAL` $\Delta\text{PSI}$ distribution.
4. **Halt Restored:** `AUDIT_DEBT` returned to **`RED`** at `CP0a` completion for Fable Pass 3 (`docs/audit/HANDOFF_CP0A.md`).

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` | `2` |
| Core statistical / evaluation LOC added since last audit *(data-staging / manifest / power-check scripts only; ZERO estimator/null LOC)* | `0` | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers *(Steers 3, 6, 13, 14, 15 fixed pending Fable Pass 3 verification)* | `5` | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pre-CP0`** | Scope, Splits, Provenance, Estimands, Formal 4-Floor & Null Specs, Gates | `CLEARED TO CP0a (Pass 2 + O.J.R.)` | `d8c32a3` *(Pass 2)* | `docs/audit/HANDOFF_PRE_CP0.md` |
| **`CP0a`** | Live downloads, 20 SHA256 split manifests, `CAL`-only ACF/ICC & `MDE_80%` *(ZERO estimator code; zero `GSE296340`)* + Pass 2 Steers 3, 6, 13, 14, 15 | **`COMPLETE — AWAITING FABLE PASS 3`** | — | `docs/audit/HANDOFF_CP0A.md` |
| **`CP0b`** | Stage-1 Python prototype (`Gaussian`/`Bernoulli`/`NB`) & 7+1 hostile null suites + fresh-seed confirmation | `LOCKED (needs CP0a Pass 3 clearance)` | — | — |
| **`CP1-T1`** | Tier-1 100%-Local Smoke (`DEV` only: #1, #2, #3 Primary + #5B Control) → **MANDATORY AUDITED HALT BEFORE AWS** | `LOCKED (needs CP0b)` | — | — |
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
| 3 | 1/2 | `[BLOCKING]` | Habitat #5A (`GSE296340`) split mismatch with `weft-phase @ 781a0b7`. Fixed: copied `weft-phase @ 781a0b7` split verbatim into `splits/SPLIT_PROTOCOL.md`, deferred Arm 5A to Stage 2 matching `weft-phase`, zero `GSE296340` files touched; `CAL` subset will be recorded in `weft-phase` before Stage 2. | `FIXED_PENDING_VERIFICATION` | — |
| 4 | 1 | `[BLOCKING]` | Held-out provenance table & intersections. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 5 | 1 | `[BLOCKING]` | Tier-1 gate, kill criteria, prediction registry. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 6 | 1/2 | `[BLOCKING]` | Pass 2 items (a)–(h) in `docs/NULL_SUITES_SPEC.md` & `docs/FOUR_FLOOR_SPEC.md`: (a) Suite 2 rebuilt as exact orientation-flipped replicate difference; (b–c) Suites 3–4 rebuilt as 100% real circular-shift/block-paired nulls (zero planted $b_c$); (d) Suite 6 variance spike attached to unbalanced CpG cell `(10,11)`; (e) Suite 1 driven by non-composition positional contrast + oracle disables Floor 0 & centering; (f) unified oracle rule covering conservative Suite 7; (g) locked single primary procedure (cluster-sandwich Rademacher wild cluster bootstrap handling unequal block sizes) + fresh-seed confirmation; (h) family-calibrated binomial rule (`k<=16/200`, pooled `<=0.058`, kill `>=21/200`, false-kill `<1.5%`). | `FIXED_PENDING_VERIFICATION` | — |
| 7 | 1 | `[BLOCKING]` | Formal 4-Floor spec & jitter rules. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 8 | 1 | `[BLOCKING]` | Per-habitat single-estimand sheets & controls. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 9 | 1 | `[BLOCKING]` | Split `CP0` → `CP0a`/`CP0b` + Tier-1 halt before AWS. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 10–12 | 1 | `[WORDING]` | Primary/secondary habitats, claim language, consistency. | `VERIFIED_CLOSED (Fable)` | `d8c32a3` |
| 13 | 2 | `[BLOCKING]` | HARPE transfer bar, Gate B Floor-2 consistency, 90% rule denominator. Fixed in `ROADMAP.md` §§2–3 & `PROVENANCE_AND_ESTIMANDS.md`: pre-registered `CAL` transfer bar ($R^2_{\text{CAL}} \ge 0.15$ continuous / $\Delta\text{LL}_{\text{CAL}} \ge 0.002$ binary); unified Floor-2 rule (allowed on #1/#2, prohibited on synthetic plasmid #3); defined 90% denominator using fitted $\text{Booster}_{\text{CV}}$. | `FIXED_PENDING_VERIFICATION` | — |
| 14 | 2 | `[WORDING]` | Primary-source provenance evidence trail. Fixed: committed `docs/PROVENANCE_SOURCE_LEDGER.md` with DOIs, on-disk paths, verbatim ENCODE `ProCapNet fold_3` split (`results/cp0a_procapnet_folds.json`), corrected `Puffin` cell-type-aggregated tracks, `nuCpos` Kato et al. 2021 citation, MFASS benchmark citation, and matched mouse species in deferred Arm 5A. | `FIXED_PENDING_VERIFICATION` | — |
| 15 | 2 | `[WORDING]` | `DEV`-outcome guard in `CP0a`, Tier-1 GLM scope in Suite 1 (`Gaussian`, `Bernoulli`, `NB`), removed restated split chroms & leftover wording (`META_PLAN.md:13`, `ROADMAP.md:4`), and reported MFASS `CAL` $\Delta\text{PSI}$ distribution (`results/cp0a_habitat1_mfass.json`). | `FIXED_PENDING_VERIFICATION` | — |
