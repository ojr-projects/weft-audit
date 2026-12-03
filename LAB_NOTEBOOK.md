# Lab Notebook — `WEFT-Audit` (`SANDBOX` Exploration on `DEV` Only)

> **Governance Rule (`AGENTS.md` §3):** `VAL_DEV` and `VAULT_FINAL` remain physically **SEALED** and untouched throughout `SANDBOX`. Every `CP1-T1` iteration, diagnostic, failure mode, internal review fix, and Gate B measurement on `DEV` is logged here chronologically with exact script paths and committed JSON artifacts. `src/weft_audit/cluster_test.py` remains **frozen at `4ea8151`** through `CP1-T1` per Claude Fable Pass 6.

---

## Entry 0 — Entry to `CP1-T1` (`2026-12-03`, Post-Pass 6 Clearance)
- **Baseline:** `CP0b` cleared Gate A at commit `1c7053d` (`weft-audit-cp0b-r2-confirm-v2` on frozen `4ea8151`: 23/23 null cells PASS at `R=200` with zero expansions, `REAL` `102/2,200 = 0.0464`, `SEMI-SYNTHETIC` `101/2,400 = 0.0421`, 6/6 multi-habitat Check 8 arms PASS, `1.69e-14` `block_local` parity).
- **Immediate Pre-`DEV` Action (Steer 29):** Upgraded `nested_cv_sparse_booster` in `src/weft_audit/booster_and_power.py` to contiguous-block CV folds and wrote `pilot/cp1_verify_steer29_booster.py` (`R=50` replicates, Gaussian & NB, comparing true in-fold selection vs leaky full-data-screen broken oracle).
- **Target `CP1-T1` Sequence (100% Local WSL2, `DEV` only, zero AWS):**
  1. **Habitat #1 Primary:** GTEx v8 4-Tissue SpliceMap (`DEV chr3, chr5`, `17,103` sites, `128` `blk2mb` blocks) — `Pangolin` 4-Floor Audit Card + `Pangolin` vs `SpliceAI-10k` paired `dd-loss`/`dd-resid` + nested-CV Booster + mappability/repeat guard.
  2. **Habitat #2 Primary:** 1000G 30× Germline (`DEV chr22`, `25.24M` accessible bases = `75.7M` site×allele units, `353` `blk100kb` blocks) — `Baymer (ODD.nfe_min_ac_2)` 4-Floor Audit Card + Floor-1B (`1-Mb` GC%, CpG density, mappability/repeat) + nested-CV Booster.
  3. **Habitat #3 Primary + Secondary:** HARPE DPR (`CAL 30,250 + DEV 121,930`, `seq_cluster`) — `Puffin` vs `ProCapNet fold_3` (`R²_CAL >= 0.15` check, Floor-3 single-model cards + paired `dd-loss`/`dd-resid` + nested-CV Booster), plus secondary ENCODE K562 PRO-cap (`DEV chr8`, `1,078` peaks, order-1 only).
  4. **Control #5B:** Basu 2021 Loop-seq Random Library (`DEV 5,029`) — `DNAcycP` vs `DNAcycP2` biotin-tether assay-bias control.
