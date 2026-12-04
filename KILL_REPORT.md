# Kill Report — `WEFT-Audit` (`CP1-T1` Falsification & Clean Stop)

- **Date:** 2026-12-04
- **Track:** `weft-audit` — Calibrated Sequential 4-Floor Residual Auditor & Audit Card Registry for DNA & RNA Sequence Models
- **Decision:** **CLEAN KILL (O.J.R. decision following `CP1-T1` Tier-1 Gate B `1 of 3` halt, Claude Fable Pass 7 `AUDIT 1`, and Steer 31 Habitat #3 attribution)**
- **Final Pre-Kill Commits:** `0c933a3` (`CP1-T1` freeze) · `ea8804c` (Pass 7 `AUDIT_LOG.md`) · `ed595dc` (Steer 31 attribution)
- **Resource & Seal Accounting:** **\$0.00 AWS spend** (100% local WSL2 execution) · **0 lines of Stage-2 Rust code** · **`VAL_DEV` and `VAULT_FINAL` permanently sealed and untouched** (`24/24` SHA256 manifests intact in `splits/SHA256SUMS.txt`) · **`/home/oliver/code/WEFT` untouched** · **0 `GSE296340` or Tier-2 files staged**.

---

## 1. Executive Summary: Why We Killed `WEFT-Audit`

`WEFT-Audit` passed its Stage-1 calibration gate cleanly (`CP0b` Gate A: `23/23` real and semi-synthetic hostile null cells calibrated, `19/19` broken oracles failed, `6/6` `MDE_80%` power certificates verified, Steer 29 contiguous-block nested-CV Booster verified against a failing leaky oracle). The statistical engine worked as designed.

The **empirical premise** — that fixed-offset 4-Floor residual scanning routinely uncovers practical (`ΔR² ≥ 0.005` or `ΔLL ≥ 0.002 bits/site`), transferable sequence blind spots inside modern held-out DNA/RNA models — **was cleanly falsified at `CP1-T1` on `DEV`:**

1. **Pre-registered Tier-1 Gate B failed (`1 of 3` Primary Habitats passed → `NARROW / PIVOT`, Tier-2 AWS locked; verified by Claude Fable in Pass 7 `AUDIT 1`, `docs/audit/AUDIT_LOG.md`).**
2. **Steer 31 attribution (`results/cp1_habitat3_steer31_attribution_dev.json`) showed that the lone passing habitat (#3 HARPE DPR) is a shared synthetic-plasmid domain-shift + junction residual, not a transferable endogenous model bug:** ~40% of its post-dinucleotide pair gain sits on the fixed-backbone/randomized-region junctions (`+17`/`+35`), 96% of its strictly-interior pair structure is shared identically by both endogenous-trained models (`Puffin` and `ProCapNet`, `r = 0.959`), and a frozen 1-df `CAL`-fitted interior pair predictor shows **zero positive transfer (`r = -0.062 / -0.045`, `ΔR² < 0`)** to endogenous human K562 PRO-cap on `chr8`.
3. **Structural lesson across habitats (Standing Rule 10 scope bar):** Modern in-domain deep sequence models (`Pangolin`, and by structural analogy convolutional-stem regulatory models like `Enformer`, `Borzoi`, `ChromBPNet`, `Malinois`) already absorb local fixed-offset nucleotide and short-range pair syntax near the noise floor when trained on large endogenous datasets. Where fixed-offset residual scanning fires strongly is on constrained-window lookup models (`Baymer`, where rare germline SNV base rates cap sequence-only gains below `0.002 bits/site`), cross-domain synthetic plasmid assays (`HARPE`), or head-to-head model contrasts (`dd-audit`). That narrow residual niche does not justify Tier-2 AWS spend, a Stage-2 Rust/PyO3 package, or a full Release Trio.

---

## 2. Exact `CP1-T1` Gate B Ledger (`DEV` Only; `VAL_DEV` & `VAULT_FINAL` Sealed)

All figures below are read directly from committed JSON artifacts and incorporate all Pass 7 (`AUDIT 1`) corrections (Steers 31–36).

| Arm | Dataset & Split (`DEV` only) | Models | Key Metric (`DEV`) | Pre-Registered Bar | Gate B Verdict | Primary Reason |
|---|---|---|---|---|---|---|
| **#1 Splicing** *(Primary)* | GTEx v8 4-Tissue SpliceMap (`chr3,5`, `127` `blk2mb` blocks; `N=8,511` `5'ss`, `8,592` `3'ss`; `CAL` p90-DEFF restated `N_eff = 4,877 / 4,644`) | `Pangolin` (4-tissue SSU) vs `SpliceAI-10k` | `Pangolin` `R²_CAL = 0.407 / 0.538`, `R²_DEV = 0.432 / 0.516`; Booster `ΔR² = 0.00000 / -0.00005` (`±20 bp`), `-0.00028 / -0.00016` (`±100 bp`); `cond3_floor1_share_lt_090 = false`. Paired `dd-loss`: `Pangolin > SpliceAI` `+0.0457 / +0.0569` (`p = 0.0005`, partially training-target match); `dd-resid` flags `4` (`5'ss`) & `7` (`3'ss`) positions | `ΔR² ≥ 0.005` & `Floor1_share < 0.90` | **`FAIL`** | `Pangolin` leaves no locally boostable single-model residual on `±20 bp` or `±100 bp` (`results/cp1_habitat1_splicemap_dev.json`, `results/cp1_habitat1_sandbox_extended_diag.json`) |
| **#2 Germline Mutation** *(Primary)* | 1000G 30× rare non-coding accessible SNVs (`AC=1..2`, `chr22`, `25.24M` sites, `353` `100-kb` blocks; `CAL` DEFF-adjusted `W_eff = 458,176`) | `Baymer (ODD.nfe_min_ac_2)` (+ `IN-SAMPLE` ref `Roulette v5.2`) | `CAL ΔLL = +0.012786 bits/site` (`DEV +0.012986`); `v2` centered 6-class Booster (`KEY_PAIRS` `DEV`-selected from `v1`): **`+0.000557 bits/site`** (`+14,057.8` OOF bits, `floor1_share = 0.2077`; `v1` scalar `+0.000329`). Unequally calibrated `IN-SAMPLE` `Roulette v5.2` ref: `+0.001240 bits/site` over `Baymer` on `99.99%` common sites | `ΔLL ≥ 0.002 bits/site` | **`FAIL`** | Fails Condition 4 (`0.000557 < 0.002`). Streaming Floor-2/3 tests were outside `cluster_test.py` and uncalibrated (Steer 32); not cited as findings (`results/cp1_habitat2_germline_dev_v2_muttype.json`) |
| **#3 Core Promoters** *(Primary)* | HARPE DPR synthetic plasmid library (`N=121,930`, `500` macro-blocks) + Secondary ENCODE K562 PRO-cap (`chr8`, `N=1,078`, `118` `1-Mb` blocks) | `Puffin` (agg. PRO-cap) vs `ProCapNet fold_3` (K562) | `R²_CAL = 0.2213 / 0.1737`; `R²_DEV = 0.2154 / 0.1706`; Floor-3 flags `78/171` & `86/171` pairs; pair Booster above `B0` (`F0+1A+2`): `+0.03425 / +0.03874`; `floor1_share = 0.125 / 0.158`. Secondary `chr8` PRO-cap: `ProCapNet` (`0.2866`) > `Puffin` (`0.1871`, `+0.0995`, `p=0.0005`; `ProCapNet` trained on this assay on other chroms), `0` Floor-2 hits | `R²_CAL ≥ 0.15`, Floor-3/`dd` FWER sig, `ΔR² ≥ 0.005` | **`PASS` as written, FAILS attribution (Steer 31)** | See Section 3: shared synthetic-plasmid domain-shift + junction residual with zero endogenous transfer (`results/cp1_habitat3_harpe_dev.json`, `results/cp1_habitat3_steer31_attribution_dev.json`) |
| **#5B Loop-seq** *(Non-Gating Control)* | Basu 2021 Random Library (`N=5,029`) | `DNAcycP` vs `DNAcycP2` | `DNAcycP2` Floor-2 vs raw `C0` flags `2` positions (`0, 20`; dominant bin `3.33 bp`, `11.9%` at 10-bp); paired `dd-resid` flags `10` positions (`p=0.0005`; `16.6%` power in 10-bp bin — suggestive, not formally periodicity-tested) | Non-gating assay-bias control | **Inconclusive / suggestive** | Paired residual scan flags `10` positions; 10-bp periodicity not formally tested (Steer 34; `results/cp1_control5b_basu_dev.json`) |

---

## 3. Decisive Falsification Evidence: Steer 31 Attribution on Habitat #3 (`HARPE DPR`)

Because Habitat #3 was the sole Gate B pass (`1 of 3`), we ran the full committed Steer 31 attribution script (`pilot/cp1_habitat3_steer31_attribution.py` → `results/cp1_habitat3_steer31_attribution_dev.json`, fitted strictly on `CAL` → evaluated on `DEV`) before deciding whether to narrow or kill:

| Decomposition Component (`HARPE DPR DEV`, `N = 121,930`) | `Puffin` | `ProCapNet fold_3` | `Ensemble (Puffin + ProCapNet)` | Interpretation |
|---|---:|---:|---:|---|
| `R²_DEV` at `B0` (Committed Floors `0 + 1A + 2`) | `0.26558` | `0.25385` | `0.27555` | Baseline before dinucleotides & cubic link |
| `R²_DEV` at `B4` (`Order-1 + 15 position-indep. dinucleotides + single-index cubic link`) | `0.29040` | `0.28220` | `0.29174` | ~22–25% of raw pair residual is bulk dinucleotide composition + link nonlinearity |
| Pair Booster above `B4`: **All `sep ≤ 4` (`66` pairs)** | `+0.02681` | `+0.03199` | `+0.02652` | Reproduces Fable's Pass 7 check (`+0.0273 / +0.0327`) |
| Pair Booster above `B4`: **Junction ONLY (`+17` or `+35`, `8` pairs)** | `+0.01172` | `+0.01096` | `+0.01193` | ~40% of post-`B4` pair gain sits at plasmid junctions (`[+17,+18]` `T=2,332` after fixed `+16=C`) |
| Pair Booster above `B4`: **Strictly Interior ONLY (`+18..+34`, `58` pairs)** | `+0.01591` | `+0.02121` | `+0.01548` | Real interior MTE/DPE pair structure (`+0.01765 / +0.02211` marginally above `B4 + junction`; `+0.01322 / +0.01752` in deep interior `+19..+33`) |
| Pair Booster above `B4`: **Non-adjacent Interior (`sep 2..4`, `42` pairs)** | `+0.00499` | `+0.00806` | `+0.00491` | Smaller non-adjacent component |
| Clean 1-feature `dd-pred` (other model's `eta0` added above `B4`) | `+0.00021` *(+PCN)* | `+0.00095` *(+Puffin)* | — | Fixes original `dd-Booster` pool leak; virtually no model-specific pair rescue |
| **Model-vs-Model Pair Alignment above `B4`** | `corr(T_obs_int) = 0.9715` | `corr(T_obs_junc) = 0.9997` | `corr(pair_cov_int) = 0.9588` | **96%+ of the interior pair residual is shared identically by both models** |
| **Endogenous 1-df Cross-Check (`ENCODE K562 PRO-cap chr8`, `N=1,078`)** | `r = -0.0620` (`p_pos = 0.953`, `ΔR² = -0.00066`) | `r = -0.0449` (`p_pos = 0.906`, `ΔR² = -0.00040`) | — | Frozen 1-df HARPE `CAL` interior score predicts HARPE `DEV` (`r = +0.187 / +0.204`) cleanly, but shows **zero positive transfer** to endogenous `chr8` PRO-cap |
| **Outcome Reconciliation (strict positive `log2(RNA/DNA)`, `N=96,363`, no pseudocount)** | `int = +0.00832`, `junc = +0.00812` | `int = +0.01037`, `junc = +0.00704` | — | `20.97%` of `DEV` rows have `score=0` in ≥1 replicate; decomposition holds across all 4 transforms |

**Conclusion from Steer 31:** Habitat #3's residual is statistically real and reproducible on HARPE, and our Attribution Guard did its job by decomposing it cleanly — proving it is a **synthetic mutated-TATA plasmid domain-shift and junction-boundary effect** shared by both endogenous-trained models, rather than an actionable endogenous model bug.

---

## 4. What Worked & What Transfers Forward

Although `WEFT-Audit` is cleanly killed as a standalone package/paper track, three concrete engineering and scientific findings are preserved in this repository:

1. **Calibrated Stage-1 Prototype (`src/weft_audit/`, frozen `cluster_test.py` at `4ea8151`):** Verified calibrated across `23/23` real-genome and semi-synthetic hostile null cells (`CP0b` `results/cp0b_null_suites_final.json`, `GATE_A_PASS: true`), `6/6` planted-effect `MDE_80%` checks, and `R = 50` contiguous-block nested-CV Booster null/oracle verification (`results/cp1_steer29_booster_null_oracle.json`).
2. **Design Lesson for Sequence-Model Auditing:** Fixed-offset `(pos_i, pos_j)` residual scanning is poorly matched to modern in-domain deep neural sequence models (`Pangolin` and analogous convolutional regulatory models already saturate local base-pair syntax). Future sequence-model auditing work should focus instead on **translation-invariant motif/cooperativity syntax**, **long-range distal attenuation**, **allelic variant directionality**, or **cross-assay / cross-cell-type domain-shift attribution**, rather than fixed-offset pair boosting.
3. **Process Discipline Verified:** The fast-kill funnel (`Pre-CP0 → CP0a → CP0b → CP1-T1 → AUDIT 1 → Steer 31`) falsified the premise locally for **\$0 AWS spend**, before any Tier-2 GPU sweep, Stage-2 Rust engineering, or held-out `VAL_DEV`/`VAULT_FINAL` unsealing occurred.
