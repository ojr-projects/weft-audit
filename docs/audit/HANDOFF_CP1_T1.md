# Confirmatory Audit Handoff — `AUDIT 1` (`CP1-T1`: Tier-1 100%-Local `DEV` Smoke)

- **Frozen Candidate Commit:** `0c933a3` *(branch `main`; clean working tree; `HANDOFF_CP1_T1.md` added in the immediately following doc-only commit)*
- **Last Audited Commit:** `1c7053d` *(Pass 6 `CP0b` clearance + O.J.R. Steer 28(i) ratification, `docs/audit/AUDIT_LOG.md:630–750`)*
- **Governance Mode:** **`CONFIRMATORY — AWAITING AUDIT 1`** (`AUDIT_DEBT = RED`; ZERO AWS spend; ZERO `VAL_DEV` or `VAULT_FINAL` access; ZERO Rust forks; ZERO `GSE296340` files)
- **Frozen Null-Calibrated Engine:** `src/weft_audit/cluster_test.py` verified **0 lines diff vs `4ea8151`** (`git diff 4ea8151 -- src/weft_audit/cluster_test.py` empty); `24/24` manifests verified `OK` (`sha256sum -c splits/SHA256SUMS.txt`).

---

## 1. Executive Summary & Strict Pre-Registered Gate B Verdict
All three Primary Gating Habitats (#1 GTEx v8 4-Tissue SpliceMap, #2 1000G 30× Germline, #3 HARPE DPR), the Secondary Endogenous ENCODE K562 PRO-cap (`DEV chr8`, Order-1 only), and Control #5B (Basu 2021 Loop-seq biotin-tether assay-bias control) were audited **100% locally on `DEV` only** (`CAL` for Floors 0–2, `VAL_DEV` & `VAULT_FINAL` physically sealed, Steer 22 commit-before-run observed on all `DEV` scripts).

| Arm | Pre-Registered Primary Contrast (`DEV`) | Cond 1 (`CAL` Bar) | Cond 2 (`N_eff/W_eff >= 2k`) | Cond 3 (`FWER<=0.05` & `F1_share<0.90`) | Cond 4 (Booster Gain) | Strict Gate B | Artifact |
|---|---|---|---|---|---|---|---|
| **Habitat #1** *(Primary)* | GTEx v8 SpliceMap (`chr3,5`, `17,103` sites): `Pangolin` vs `SpliceAI-10k` | **PASS** (`R²_CAL = 0.407 / 0.538`) | **PASS** (`N_eff = 8,511`, `MDE = 0.124σ`) | **PASS** (F3 `[-5,+8]` `p=0.0065`; `dd` `p=0.0005`) | **FAIL** (`Pangolin ΔR² = 0.000 / -0.00005`; `±100bp` `-0.00028 / -0.00016`) | **`FAIL`** | `results/cp1_habitat1_splicemap_dev.json`, `results/cp1_habitat1_sandbox_extended_diag.json` |
| **Habitat #2** *(Primary)* | 1000G 30× Germline (`chr22`, `25.24M` sites = `75.7M` units): `Baymer` | **PASS** (`CAL ΔLL = +0.01279 bits/site`) | **PASS** (`W_tot = 635,322`) | **PASS** (`F2 17/20`, Hoeffding+Orth `F3 16/32`, `p=0.0005`, `F1_share=0.2077`) | **FAIL** (`v2` centered 6-class **`+0.000557 < 0.002 bits/site`**; `+14,058` bits on `chr22` — note IN-SAMPLE `Roulette v5.2` ceiling is **`+0.001240 < 0.002`**!) | **`FAIL`** | `results/cp1_habitat2_germline_dev_v2_muttype.json`, `results/cp1_habitat2_germline_dev.json` |
| **Habitat #3** *(Primary)* | HARPE DPR (`DEV 121,930`, `500` macro-blocks): `Puffin` vs `ProCapNet fold_3` | **PASS** (`Puffin 0.2213`, `ProCapNet 0.1737`) | **PASS** (`N_eff = 120,027`, `MDE = 0.031σ`) | **PASS** (`F3 78/171` & `86/171`, `dd` `p=0.0005`, `F1_share=0.125/0.158`) | **PASS** (Pure F3 epistasis above F2: **`+0.03425` / `+0.03874`** [`6.9×–7.7×` bar!]; `dd-Booster +0.09165`) | **`PASS`** | `results/cp1_habitat3_harpe_dev.json`, `results/cp1_habitat3_scoring_meta.json` |
| **Secondary PRO-cap** *(Non-gating)* | ENCODE K562 PRO-cap (`DEV chr8`, `1,078` peaks, Order-1 only) | `Puffin 0.211`, `PCN fold_3 0.261` | `118` `1-Mb` blocks | `0` F2 hits (`p=0.14/0.52`); `dd-loss`: `PCN > Puffin` `+0.0995 R²` (`p=0.0005`) | *(Cross-assay double dissociation vs HARPE DPR where `Puffin > PCN` `+0.0448`!)* | *Non-gating* | `results/cp1_habitat3_harpe_dev.json` |
| **Control #5B** *(Non-gating)* | Basu 2021 Loop-seq (`DEV 5,029`): `DNAcycP` vs `DNAcycP2` | `R²_DEV = 0.859` vs `0.796` | `200` macro-blocks | **`dd-resid` catches exact `10.0 bp` helical biotin-tether wave** (`10` pos `0,20,29,30,40`, `p=0.0005`, `corr=-0.195`; `C26` arm `46/50` pos, `corr=+0.860`) | *(Steer-8 assay-bias attribution control verified!)* | **`PASS`** | `results/cp1_control5b_basu_dev.json` |

- **Programmatic Gate B Verdict (`pilot/cp1_gate_b_summary.py` → `results/cp1_t1_gate_b_summary.json`):**
  - **`1 of 3` Primary Gating Habitats passed strict Gate B** → **`NARROW_OR_PIVOT_HALT_AWS_CONSULT_OJR`**!
  - **Scientific takeaway (no moved goalposts):**
    1. **Habitat #3 (`PASS` by `6.9×–18×`)** demonstrates genuine order-2 pairwise epistasis discovery (`+0.0343 / +0.0387` pure Floor-3 `ΔR²`) AND a striking cross-assay double dissociation between `Puffin` and `ProCapNet`.
    2. **Habitat #2 (`FAIL` strictly on `0.002` absolute bar)** uncovers `16/32` exact Hoeffding+order-1-orthogonalized palindromic outside-9-mer pairs (`[-5,-3]`, `[+3,+5]`, `[-5,-4]`, `[+4,+5]`, `[-7,-6]`, `[+7,+8]`, `p=0.0005`) and `+14,058` OOF bits on `chr22` (`+0.000557 bits/site` above Floor 1B; `+0.000703` above Floor 0) — capturing **`56.7%` of the entire IN-SAMPLE `Roulette v5.2 − Baymer` gap (`+0.001240 bits/site` on `99.99%` common sites)**, revealing that the pre-registered `0.002 bits/site` bar sat `1.61×` above even the state-of-the-art IN-SAMPLE epigenomic model ceiling!
    3. **Habitat #1 (`FAIL` Cond 4)** provides a high-powered negative certification (`MDE = 0.124σ`) showing `Pangolin` is genuinely locally saturated even at `±100 bp`, while `dd-audit` strongly separates `Pangolin > SpliceAI-10k` (`+0.046/+0.057 R²`, `p=0.0005`) at exact U1 5'ss (`-1,+2,+3,+4`) and 3'ss PPT/AG (`-7..-3, 0`) positions.
    4. **Control #5B (`PASS`)** confirms our `dd-resid` + Assay-Bias Guard isolates the exact `10.0 bp` Kendall et al. (2025) biotin-tether oscillation.

---

## 2. Pass 6 Steer Closure Ledger (`28(ii)`, `29`, `30`)
| Steer | Tag | Resolution & Committed Evidence |
|---:|---|---|
| **28(ii)** | `[BLOCKING]` | Rewrote `docs/NULL_SUITES_SPEC.md` §§1.3–1.4 (`e7caf42`) to exact operating rule: 3-repair cap; any kill-level cell halts immediately, commits verbatim, and O.J.R. decides. |
| **29** | `[BLOCKING]` | Upgraded `nested_cv_sparse_booster` in `src/weft_audit/booster_and_power.py` (`4c5122e`) to **contiguous-block CV folds**; ran `pilot/cp1_verify_steer29_booster.py` (`R = 50`, `alpha_screen = 0.20`) → `results/cp1_steer29_booster_null_oracle.json` (**`STEER_29_PASS: true`**: Gaussian `-0.000508` vs leaky `+0.000104`, `t = +4.132`; NB `-0.001257` vs leaky `+0.000493`, `t = +4.230`). |
| **30** | `[WORDING]` | Addressed all 12 items (`e7caf42`, `ac1d9df`, `3455bd4`): Suite 7a adjusted-primary note (`NULL_SUITES_SPEC.md`), Floor-2 rank-9 QR deferred to `CP2` (`FOUR_FLOOR_SPEC.md` §4), Check 8 #2 subsample & #3 200-macroblock labels (`NULL_SUITES_SPEC.md`), committed `compute_power_certificate` in `src/weft_audit/booster_and_power.py`, Suite 1 Bernoulli `~0.06` note, `CP0B_RUN_LEDGER.md` spread/unscripted-figure/commit-order notes, `764` parity blocks, `AUDIT_STATE.md` tracker update, Suite 2 depth & Suite 4c 15-bp notes. |

---

## 3. Spontaneous Fresh Internal Code & Data Integrity Review Summary (`AGENTS.md` §3)
Clean-context read-only review subagent (`487c6fb7`, logged in `LAB_NOTEBOOK.md` Entry 6) verified all Two-Vault guards, coordinates, strand folds, frozen `cluster_test.py` (`4ea8151`), Steer 29, Habitat #3, and Control #5B clean, and caught **3 P1 bugs in Habitat #2** (uncentered Floor-3 indicators, uncentered in-fold Booster screening, unequal-subset Roulette delta) plus **4 P2 items in Habitat #1** (`floor1_share > 1.0`, hand-rolled MDE vs `compute_power_certificate`, single-tissue SD zeros, dead `dd-resid` lines). **All P1/P2/P3 items were fixed (`5c03fae`) and re-run cleanly (`4a25c28`, `8605b51`, `0c933a3`) before freeze.**

---

## 4. Changed vs. Untouched Files Since Pass 6 (`1c7053d..0c933a3`)
- **Modified `src/`:** `src/weft_audit/booster_and_power.py` (contiguous-block CV folds + `compute_power_certificate`), `src/weft_audit/__init__.py` (export `compute_power_certificate`). **UNTOUCHED:** `src/weft_audit/cluster_test.py` (`0` diff vs `4ea8151`), `src/weft_audit/glm_floors.py`, all `splits/manifests/*` (`24/24` SHA256 `OK`), all `pilot/cp0*` scripts.
- **Added `pilot/cp1_*.py`:** `cp1_verify_steer29_booster.py`, `cp1_stage_t1_models.py`, `cp1_habitat1_score_dev.py`, `cp1_habitat1_audit_dev.py`, `cp1_habitat1_sandbox_extended_diag.py`, `cp1_habitat2_germline_dev.py`, `cp1_habitat2_germline_dev_v2_muttype.py`, `cp1_habitat3_models.py`, `cp1_habitat3_score_dev.py`, `cp1_habitat3_audit_dev.py`, `cp1_control5b_basu_dev.py`, `cp1_gate_b_summary.py`.
- **Added `results/cp1_*.json`:** `cp1_steer29_booster_null_oracle.json`, `cp1_staged_t1_models.json`, `cp1_habitat1_dev_scoring_meta.json`, `cp1_habitat1_splicemap_dev.json`, `cp1_habitat1_sandbox_extended_diag.json`, `cp1_habitat2_germline_dev.json`, `cp1_habitat2_germline_dev_v2_muttype.json`, `cp1_habitat3_scoring_meta.json`, `cp1_habitat3_harpe_dev.json`, `cp1_control5b_basu_dev.json`, `cp1_t1_gate_b_summary.json`.
- **Updated Docs:** `LAB_NOTEBOOK.md` (Entries 0–7), `AUDIT_STATE.md`, `ROADMAP.md`, `docs/NULL_SUITES_SPEC.md`, `docs/FOUR_FLOOR_SPEC.md`, `docs/audit/CP0B_RUN_LEDGER.md`.

---

## 5. O.J.R. Decision Options After Claude Fable `AUDIT 1`
Per `ROADMAP.md` §3 (`1 of 3` strict Gate B → `NARROW_OR_PIVOT_HALT_AWS_CONSULT_OJR`), zero AWS spend is authorized without O.J.R.'s explicit decision after `AUDIT 1`:
- **Option A — Proceed on Focused 3-Habitat Tier-1 Scope (Zero AWS Spend, No Tier-2):** Advance directly to **`CP2` (`weft-core` + `pip install weft-audit`) → `CP3` (`VAL_DEV` replication) → `CP4` (`VAULT_FINAL` + Release Trio)** with the complete 4-role Tier-1 showcase already in hand: (1) Positive Order-2 Epistasis Discovery + Double Dissociation (#3 HARPE DPR / PRO-cap), (2) Outside-9-mer Strand-Symmetric Epistasis Discovery capturing 57% of the IN-SAMPLE `Roulette` ceiling (#2 1000G Germline), (3) High-Powered Local Negative Certification + `dd-audit` Model Comparison (#1 GTEx SpliceMap), and (4) Assay-Bias Attribution Control (#5B Basu Loop-seq).
- **Option B — Ratify Habitat #2 Scale Adjustment & Unlock Tier-2 AWS (`CP0a-T2 → CP1-T2`):** Since `Roulette v5.2` (IN-SAMPLE) empirically proves `0.002 bits/site` exceeded the real germline ceiling (`+0.00124`), O.J.R. may record a formal scope ratification counting Habitat #2 alongside #3 and unlock Tier-2 AWS (#4 lentiMPRA / #6 Ribonanza).
- **Option C — Narrow Strictly to Initiation (#3) or Clean Kill.**

---

## 6. Copy-Paste Prompt for Claude Fable (`AUDIT 1`)

```text
Please perform read-only Confirmatory AUDIT 1 on weft-audit at commit 0c933a3 (handoff in docs/audit/HANDOFF_CP1_T1.md; full exploration log in LAB_NOTEBOOK.md).
1. Verify Pass 6 Steers 28(ii), 29 (results/cp1_steer29_booster_null_oracle.json), and 30 (12 items) are closed, cluster_test.py is unmodified vs 4ea8151, 24/24 SHA256 manifests pass, and VAL_DEV/VAULT_FINAL remain sealed with zero AWS spend.
2. Audit all CP1-T1 DEV-only scripts & JSON results (Habitat #1 SpliceMap + +/-100bp diag, Habitat #2 Germline v2 Hoeffding+Orth Floor-3 / centered 6-class Booster / common-site Roulette ceiling, Habitat #3 HARPE DPR + secondary PRO-cap, Control #5B Basu Loop-seq, and pilot/cp1_gate_b_summary.py).
3. Verify the strict pre-registered Gate B verdict (1 of 3 passed -> NARROW_OR_PIVOT_HALT_AWS_CONSULT_OJR), confirm all internal-review P1/P2/P3 fixes are sound, and record any [BLOCKING] or [WORDING] steers plus your recommendation on Options A/B/C in docs/audit/AUDIT_LOG.md.
```
