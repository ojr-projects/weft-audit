# Model Provenance & Per-Habitat Estimand Sheets — `WEFT-Audit`

*Pre-CP0 Lock (2026-12-02) addressing Fable Pass 1 Steers 4 and 8. Every training/held-out partition below is verified against primary publications or on-disk model metadata (`README.txt`), not guessed from memory. Any model × dataset pair that is not strictly held out is stamped `IN-SAMPLE` or `HYBRID` and **excluded from every pass/kill gate**.*

---

## 1. Verified Model × Dataset Training & Held-Out Provenance Table

| Habitat | Model | Primary Citation / Artifact | Training Data & Partition | Official Held-Out Partition | Target Dataset in `weft-audit` | Held-Out Status & Gate Eligibility |
|---|---|---|---|---|---|---|
| **#1 Splicing** *(Primary)* | `SpliceAI-10k` | Jaganathan et al. (*Cell* 2019); local `models/spliceai` | GENCODE v24 genes on `chr2,4,6,8,10–22,X,Y` | **`chr1, chr3, chr5, chr7, chr9`** (paralogs excluded) | MFASS (Cheung et al. *Mol. Cell* 2019) restricted to `chr1,3,5,7,9` (non-paralog genes) | **`HELD-OUT — GATING`** |
| **#1 Splicing** *(Primary)* | `Pangolin` | Zeng & Li (*Genome Biol.* 2022) | Human `chr2,4,6,8,10–22,X,Y` + macaque/rat/mouse genes excluding orthologs/paralogs of human `chr1,3,5,7,9` | **`chr1, chr3, chr5, chr7, chr9`** (paralogs excluded) | MFASS restricted to `chr1,3,5,7,9` (non-paralog genes) | **`HELD-OUT — GATING`** |
| **#1 Splicing** *(Secondary)* | `SpliceAI-10k` & `Pangolin` | Same as above | Same as above | **`chr1, chr3, chr5, chr7, chr9`** | GENCODE Hard Decoys on `chr1,3,5,7,9` | **`HELD-OUT — NON-GATING`** *(secondary; binary saturation risk $W \approx 200\text{--}255$)* |
| **#1 Splicing** *(Secondary)* | `SpliceAI-10k` & `Pangolin` | Same as above | Same as above (`chr13` is a training chrom) | Synthetic 9-mer variants inside `chr13` *BRCA2* ex17 minigene | Wong et al. (2018) *BRCA2* ex17 MPSA (32,768 randomized 9-mers) | **`HYBRID — NON-GATING`** *(backbone `chr13` in-sample; 32,767/32,768 9-mers synthetic)* |
| **#1 Splicing** *(Secondary)* | `MaxEntScan` | Yeo & Burge (*J. Comput. Biol.* 2004); local `models/maxent` | ~8,415 human 5'ss / ~12,715 3'ss (RefSeq genome-wide; no chrom holdout) | None on human genomic exons | MFASS / GENCODE Hard Decoys | **`IN-SAMPLE — NON-GATING`** *(low-df 9-mer reference baseline only)* |
| **#1 Splicing** *(Control)* | `SpliceAI-10k`, `Pangolin` | Same as above | Trained on untreated splicing (no drug input) | Drug-response residual is an external perturbation | Ishigami et al. (*Nat. Commun.* 2024) risdiplam/branaplam MPSA | **`POSITIVE CONTROL — NON-GATING`** *(drug effect already modeled by Ishigami et al.; verifies `weft-audit` detects known `ANGA/GU` motif)* |
| **#2 Mutation** *(Primary)* | `Baymer` (`ODD.nfe_min_ac_2`) | Adams et al. (*PLOS Genet.* 2023); local `AdamsEA_Bayer_model_data/NFE_min_ac_2/ODD...csv` | gnomAD NFE AC $\ge 2$ non-coding accessible sites on **odd autosomes** (`chr1,3,...,21`) | **Even autosomes** (`chr2,4,6,8,10,12,14,16,18,20,22`) | 1000G 30× rare non-coding accessible SNVs (`AC = 1..2`) on `chr16, chr18, chr20, chr22` | **`HELD-OUT — GATING`** *(must use `ODD.nfe_min_ac_2`, NEVER `ALL_bp`!)* |
| **#2 Mutation** *(Reference)* | `Roulette v5.2` | Seplyarskiy et al. (*Nat. Genet.* 2023); local `roulette_chr22.tsv.gz` | Trained genome-wide on gnomAD v3 noncoding variants (gnomAD v3.1 includes the 3,202 NYGC 1000G samples) | **None on 1000G / gnomAD** | 1000G 30× rare SNVs on `chr16,18,20,22` | **`IN-SAMPLE REFERENCE — NON-GATING`** *(stamped `IN-SAMPLE` on card; excluded from every gate)* |
| **#3 Core Promoters** *(Primary)* | `Puffin` / `Puffin-D` | Dudnyk et al. (*Science* 2024) | Human genome excluding `chr8, chr9, chr10` (val `chr10`); CAGE, GRO-cap, PRO-cap (incl. K562), RAMPAGE | Human **`chr8, chr9`**; 100% unseen on synthetic HARPE library | HARPE DPR synthetic library (Vo Ngoc et al. *Nature* 2020; ~500k randomized core promoters) | **`HELD-OUT — GATING`** |
| **#3 Core Promoters** *(Primary)* | `ProCapNet` | Cochran et al. (2024); `kundajelab/ProCapNet` | 7-fold chromosome CV on ENCODE K562 PRO-cap (`ENCSR261KBX` / `ENCSR740IPL`) | Matching held-out fold per human chrom; 100% unseen on synthetic HARPE library | HARPE DPR synthetic library (~500k randomized core promoters) | **`HELD-OUT — GATING`** |
| **#3 Core Promoters** *(Secondary)* | `Puffin` vs fold-matched `ProCapNet` | Same as above | Same as above (`ProCapNet` scored strictly with the single fold holding out each test chrom—never 7-fold avg!) | Intersection: **`chr8, chr9`** (`chr10` is `Puffin` val, usable for `CAL` only) | ENCODE K562 PRO-cap (`ENCSR261KBX`; ~30k genome-wide → ~2.8k on `chr8+chr9`) | **`HELD-OUT — NON-GATING`** *(order-1 + targeted low-df TATA/Inr/DPR only unless `CP0a` measures $N_{\text{dev}} \ge 2{,}000$)* |
| **#5 Chromatin / Mechanics** *(Secondary)* | `NuPoP v2` (mouse chem dHMM) & `nuCpos` (yeast chem HBA) | Xi et al. (2010); Awazu (2017); `NuPoP` v2 Bioconductor | Mouse chem model trained on Voong 2016 (`GSE82127`); yeast chem model trained on Brogaard 2012 (`GSE36063`) | Human genome (`GSE296340`, 2025 HeLa chemical dyads) is external to both | Human HeLa chemical dyads (`GSE296340`) using `weft-phase` split | **`HELD-OUT (CROSS-SPECIES) — NON-GATING`** *(bridge to `weft-phase`; `GSE36063`/`GSE82127` stamped `IN-SAMPLE SANITY ONLY`)* |
| **#5 Chromatin / Mechanics** *(Control)* | `DNAcycP` vs `DNAcycP2` | Li et al. (*NAR* 2022); Kendall et al. (*NAR* 2025) | `DNAcycP`: raw Basu 2021 Tiling Loop-seq; `DNAcycP2`: biotin-bias-debiased Basu Tiling Loop-seq | Held-out Basu 2021 Random Library ($N = 12,472$, verified at `CP0a`) | Basu 2021 Random Library raw `C0` | **`ASSAY-BIAS CONTROL — NON-GATING`** *(verifies Steer-8 biotin-tether bias attribution; NEVER compared head-to-head against `NuPoP`/`nuCpos`!)* |
| **#4 Cis-Reg** *(Tier-2, LOCKED)* | `Enformer`, `Borzoi`, `ChromBPNet`, `Malinois` | Avsec 2021; Linder 2025; Pampari 2024; Gosai 2024 | Region-fold splits (`Enformer`/`Borzoi`), chrom-fold splits (`ChromBPNet`), `Malinois` test `chr7,13` (val `chr19,21,X`) | **Exact held-out region intersection locked in `CP0a-T2` before any Tier-2 data is touched** | Agarwal 2025 lentiMPRA / TraitGym eQTLs | **`LOCKED (TIER-2)`** |
| **#6 RNA/Ribo** *(Tier-2, LOCKED)* | `RNAfold`, `RibonanzaNet`, `RiNALMo`, `choros`, `iXnos`, `Riboformer` | Respective primary papers | Family-held-out RNA splits; transcript-held-out Ribo-seq splits | **Exact held-out intersection locked in `CP0a-T2` before any Tier-2 data is touched** | Ribonanza DMS/2A3; yeast/human Ribo-seq | **`LOCKED (TIER-2)`** |

### Per-Habitat Held-Out Intersection Summary (Tier-1)
- **Habitat #1 (`SpliceAI-10k` ∩ `Pangolin`):** `chr1, chr3, chr5, chr7, chr9` (excluding genes flagged as paralogs of training chromosomes by either model).
- **Habitat #2 (`Baymer ODD.nfe_min_ac_2`):** Even autosomes `chr2,4,6,8,10,12,14,16,18,20,22` (allocated subset: `chr16, chr18, chr20, chr22`; `Roulette v5.2` excluded from held-out intersection and stamped `IN-SAMPLE REFERENCE`).
- **Habitat #3 (`Puffin` ∩ `ProCapNet`):**
  - Primary synthetic arm (HARPE DPR): 100% of library (unseen by both models).
  - Secondary endogenous arm (ENCODE K562 PRO-cap): `chr8, chr9` (using the exact matching `ProCapNet` held-out fold per chromosome; `chr10` reserved strictly for `CAL` if verified disjoint from training folds).
- **Habitat #5 (`NuPoP v2` mouse chem ∩ `nuCpos` yeast chem):** Human `GSE296340` autosomes (`weft-phase` split owner); `GSE36063` and `GSE82127` excluded from held-out intersection (`IN-SAMPLE`).

*Exact post-filter `N_dev`, Fisher weight `W`, spatial/block ACF, and analytical `MDE_80%` on each held-out intersection will be measured and committed by script during **`CP0a`** (zero estimator code) before `CP0b`.*

---

## 2. Per-Habitat Estimand Sheets (Tier-1)

### Habitat #1 — RNA Splicing (`PRIMARY / GATING`)
- **Primary Arm:** `SpliceAI-10k` vs `Pangolin` on **MFASS** (`chr1,3,5,7,9` non-paralog intersection).
- **Target $y_i$:** Experimentally measured exon-inclusion change $\Delta\text{PSI}_i = \text{PSI}_{\text{alt}} - \text{PSI}_{\text{ref}} \in [-1, +1]$ from Sort-seq minigene replicates (Cheung et al. 2019).
- **Model Outputs & Floor-0 Mapping (Same Estimand):**
  - `SpliceAI-10k`: Signed acceptor/donor splice-site probability change $\Delta S_i^{\text{SpliceAI}}$ at the assayed exon's annotated 3'ss and 5'ss (specifically $\min(\Delta S_{\text{3'ss}}, \Delta S_{\text{5'ss}})$ or signed sum/max-magnitude score — **single formula locked at `CP0a` on `CAL` only**, [`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md)), mapped monotonically on `CAL` to $\widehat{\Delta\text{PSI}}_i^{(0)}$.
  - `Pangolin`: Signed splice-usage probability change $\Delta S_i^{\text{Pangolin}}$ computed with the **exact same junction aggregation formula** at the assayed exon's 3'ss and 5'ss, mapped monotonically on `CAL` to $\widehat{\Delta\text{PSI}}_i^{(0)}$.
- **Likelihood Family & Fisher Weight:** Gaussian (+ replicate SE $s_i$ if per-variant SE is published in MFASS supplementary table, else empirical homoscedastic/HC3 variance $\hat\sigma^2$ verified at `CP0a`), weight $w_i = 1 / (\hat\sigma^2 + s_i^2)$.
- **Anchor & Window Length:** Variant-centered (`offset 0` = SNV position, $L = 41$ bp, $\pm 20$ bp; plus targeted canonical splice-junction-anchored sub-view at 5'ss `[-3, +6]` / 3'ss `[-20, +3]` for variants inside splice sites).
- **Negatives & Controls:** Continuous within-cohort regression (`N/A` for vs-background controls). Clustering unit: **gene/exon ID** (`--block-col exon_id`, since multiple variants share an exon!).
- **Input-Window Construction (Genomic Context Rule):** MFASS assays native human exons cloned with endogenous flanking intronic sequence into a fixed reporter backbone. Both `SpliceAI-10k` (10 kb flank) and `Pangolin` (10 kb flank) are queried on the **exact native GRCh38 genomic window** centered on the variant (matching their native genomic training domain and standard MFASS evaluation in Jaganathan 2019 / Zeng & Li 2022). *(Any minigene-backbone truncation difference between the 170-nt MFASS oligo insert and the 10-kb native genomic window is explicitly logged as a potential **assay-context confounder** and checked via insert-boundary distance sensitivity!)*
- **Assay-Bias Attribution Guard:** MFASS uses a GFP/mCherry Sort-seq minigene with fixed short flanking introns (~170-nt synthetic oligo library); variants disrupting exon-length/minigene-vector boundaries or cryptic vector sites can create residuals that reflect minigene context rather than native splicing failure. Audit Cards explicitly stratify/check distance-to-oligo-edge and exon length before attributing Floor-3 hits to a model blind spot.
- **Non-Gating Secondary / Control Arms:**
  - *GENCODE Hard Decoys (`chr1,3,5,7,9`):* Binary Bernoulli logit ($y_i \in \{0, 1\}$, canonical splice site vs high-scoring decoy), anchored at junction ($L = 40$ bp), clustered by gene ID. Non-gating due to saturation risk ($W \approx 200\text{--}255$).
  - *Wong 2018 BRCA2 Exon 17 MPSA:* Continuous PSI, `HYBRID` (`chr13` genomic flank padded to 10 kb with synthetic 9-mer substituted at exon 17 5'ss), non-gating.
  - *Ishigami/Kinney 2024 risdiplam/branaplam MPSA:* `POSITIVE CONTROL (NON-GATING)`. Target $y_i = \Delta\text{PSI}_{\text{drug} - \text{DMSO}}$; untreated model residuals MUST recover the known `ANGA/GU` drug-interaction motif (verifying pipeline sensitivity, excluded from Go Gate).

---

### Habitat #2 — Germline Mutation Rates (`PRIMARY / GATING`)
- **Primary Arm:** Strictly held-out **`Baymer (ODD.nfe_min_ac_2)`** 4-Floor single-model audit on **1000G 30× rare non-coding accessible SNVs (`AC = 1..2`)** across disjoint held-out even chromosomes (exact `CAL`/`DEV`/`VAL_DEV`/`VAULT_FINAL` assignment in [`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md)).
- **Target $y_i$:** Binary polymorphism indicator $y_i \in \{0, 1\}$ for each accessible non-coding reference base × specific alternate allele (strictly filtered by 1000G accessibility mask, `umap k50 == 1.0`, excluding coding exons and low-complexity/centromeric masked regions).
- **Model Output & Floor-0 Mapping:**
  - `Baymer (ODD.nfe_min_ac_2)`: Posterior 9-mer substitution probability $\hat p_i^{\text{Baymer}}$ for the exact `(context, ref>alt)` mutation class, recalibrated monotonically on `CAL` (`splits/SPLIT_PROTOCOL.md`) on the logit link scale ($\hat\eta^{(0)} = \phi_{\text{CAL}}(\text{logit}(\hat p_i))$).
  - *Non-Gating Reference:* `Roulette v5.2` calibrated identically on `CAL` and explicitly stamped **`IN-SAMPLE REFERENCE (gnomAD v3 includes 1000G) — NON-GATING`**.
- **Likelihood Family & Fisher Weight:** Bernoulli (logit link), score residual $u_i = y_i - \hat p_i$, Fisher weight $w_i = \hat p_i (1 - \hat p_i)$, clipped to $\hat p_i \in [10^{-6}, 1 - 10^{-6}]$. Stratified jointly by `(ref>alt substitution class, logit-p quantile bin)`.
- **Anchor & Window Length:** Anchored at mutated base `offset 0`, window length $L = 21$ bp (`[-10, +10]`, spanning Baymer's `[-4, +4]` 9-mer plus outer `[-10,-5]` and `[+5,+10]` flanks).
- **Negatives & Controls:** All non-mutated accessible reference bases on the same chromosome (`y_i = 0`), already matched by `(ref>alt class, Baymer p-hat stratum)` and restricted to `umap k50 == 1.0` + 1000G strict accessibility mask. Clustering unit: **1-Mb genomic blocks** (`--block-col mb_block`).
- **Input-Window Construction:** Native GRCh38 reference genome sequence around each site (exact match to training domain).
- **Assay-Bias Attribution Guard:** 1000G 30× short-read WGS callability varies with local GC, mappability, and tandem repeats (sequencing/mapping dropout mimics lower mutation rate). Enforcing 1000G strict mask + `umap k50 == 1.0` + Floor 1A (window GC/3-mer) + Floor 1B (1-Mb GC, replication timing, RepeatMasker, CpG island/methylation proxy) prevents mapping/callability bias from masquerading as Floor-2/3 biological sequence epistasis.

---

### Habitat #3 — 1-bp Core Promoters (`PRIMARY / GATING`)
- **Primary Arm:** **`Puffin`** (additive motif architecture) vs **`ProCapNet`** (epistatic CNN) on **HARPE DPR synthetic human core promoters** (Vo Ngoc et al. 2020 *Nature*, ~500k randomized sequences, 100% unseen by both models).
- **Target $y_i$:** Quantitative HARPE transcriptional activity score $y_i = \log_2(\text{RNA}_i / \text{DNA}_i)$ (normalized relative promoter strength at the fixed `+1` TSS).
- **Model Outputs & Floor-0 Mapping (Same Estimand):**
  - `Puffin`: Log total predicted K562 PRO-cap initiation signal summed over `[-5, +5]` bp around the fixed `+1` TSS on the sense strand, monotonically recalibrated on `CAL` to $\hat y_i^{(0)}$.
  - `ProCapNet`: Log predicted K562 PRO-cap total counts head (weighted by sense-strand profile mass in `[-5, +5]` bp around `+1` TSS — **exact scalar head locked on `CAL` at `CP0a`**), monotonically recalibrated on `CAL` to $\hat y_i^{(0)}$.
  - *Cross-check for `ProCapNet` fold selection on synthetic HARPE:* Because HARPE is 100% synthetic (not on any human chromosome), evaluate **Fold 0** as the pre-registered single primary `ProCapNet` model (matching single-model variance with `Puffin`; report 7-fold ensemble only as a secondary sensitivity row).
- **Likelihood Family & Fisher Weight:** Gaussian (+ replicate SE $s_i$ if reported across HARPE biological replicates, else HC3-robust variance $\hat\sigma^2$ verified at `CP0a`).
- **Anchor & Window Length:** Anchored strictly at the exact `+1` TSS (`offset 0`), testing the randomized core-promoter window spanning `[-36, +40]` ($L \le 64$ bp focused on `[-20, +40]` covering Inr `[-2,+4]` and randomized DPR `[+17,+35]`, exact coordinates verified from Vo Ngoc et al. 2020 supplementary table at `CP0a`).
- **Negatives & Controls:** Continuous within-cohort assay (`N/A` for vs-background controls). Clustering unit: **sequence-similarity clusters** ($\ge 70\%$ identity / edit distance $\le 3$ nt in the randomized region, `--block-col seq_cluster`).
- **Input-Window Construction (Fixed Plasmid Context Rule):** Embed every randomized HARPE sequence into the **exact constant experimental core-promoter plasmid backbone** reported in Vo Ngoc et al. (2020 *Nature* Methods), padded symmetrically with constant plasmid vector sequence to `Puffin`'s 650-bp / 1,000-bp window and `ProCapNet`'s 2,114-bp window, centered identically on `+1` TSS.
- **Assay-Bias Attribution Guard:** HARPE measures *in vitro* / episomal Pol II transcription on a fixed plasmid template (lacking native chromatin and distal enhancers), and PCR/barcode amplification can introduce local GC/composition bias. Floor 1A (window GC/G-count/3-mer cubic) strips bulk PCR/composition bias before Floor 2/3, and any shared residual present identically in BOTH `Puffin` and `ProCapNet` is cross-checked against the **Secondary Endogenous Arm** (ENCODE K562 PRO-cap on `chr8, chr9`) to distinguish *in vitro* assay bias from endogenous promoter grammar!
- **Secondary Non-Gating Endogenous Arm (ENCODE K562 PRO-cap, `chr8, chr9`):**
  - Target $y_i$: Observed K562 PRO-cap log-counts (or raw integer counts with Negative Binomial likelihood, dispersion $\hat\alpha$ fitted on `CAL`, `splits/SPLIT_PROTOCOL.md`) at peak summits (`+1` TSS).
  - Models: `Puffin` (K562 PRO-cap head) vs **fold-matched `ProCapNet`** (using ONLY the fold model holding out `chr8` for `chr8`, and ONLY the fold model holding out `chr9` for `chr9`).
  - Scope fence: Restricted to order-1 + pre-registered low-df targeted contrasts (TATA/Inr/DPR) unless `CP0a` measures post-filter $N_{\text{dev}} \ge 2{,}000$.

---

### Habitat #5 — Chromatin & DNA Mechanics (`SECONDARY / NON-GATING`)
*Explicitly split into TWO separate single-estimand arms (NEVER comparing `DNAcycP2` cyclizability against `NuPoP`/`nuCpos` nucleosome occupancy!). Both arms are **non-gating** in Tier-1.*

- **Arm 5A — Nucleosome Dyad Positioning (`weft-phase` Cross-Track Bridge, NON-GATING):**
  - **Dataset:** Human HeLa chemical nucleosome dyads (`GSE296340`, 2025 — strictly external to both models), using `weft-phase`'s authoritative split (exact chromosome assignment in [`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md)).
  - **Models (Same Estimand — 147-bp Nucleosome Positioning Score):** `NuPoP v2` (mouse chemical dHMM) vs `nuCpos` (yeast chemical HBA).
  - **Target $y_i$ & Controls:** (i) Continuous log chemical-cleavage dyad occupancy (NCP score) across called dyads (Gaussian/NB, anchored at dyad `0`, $L = 147$ bp, clustered by 1-Mb block after `CP0a` spatial-ACF thinning); AND (ii) binary dyad vs distance- & repeat-matched linker negatives restricted strictly to `umap k50 == 1.0`, accompanied by the mandatory 1-line 3-mer complexity baseline (`META_PLAN.md` §3.7 Rule 2).
  - **Floor-3 Statistic:** Jitter-invariant Slepian multi-taper cross-spectrum $S_{\text{cross}}(f)$ at $10.0\text{--}10.6$ bp vs adjacent sidebands (NO fixed-offset $4 \times 4$ periodicity claims!).
  - **Assay-Bias Guard:** Hydroxyl-radical chemical cleavage (`H4-S47C`) has local cleavage chemistry preference near `-1/+1` and `+6/-6` bp from dyad; any sharp single-base cleavage spike at `|offset| <= 6` is flagged as cleavage chemistry rather than rotational wrapping.
  - **In-Sample Sanity Only:** `GSE36063` (yeast) and `GSE82127` (mouse) are explicitly excluded from all held-out reporting (`NuPoP`/`nuCpos` trained on them).
- **Arm 5B — Assay-Bias Attribution Positive Control (`NON-GATING`):**
  - **Dataset:** Basu et al. (2021) held-out Loop-seq **Random Library** ($N = 12,472$, 50-bp random synthetic sequences, verified held-out from Tiling at `CP0a`).
  - **Models (Same Estimand — 50-bp Intrinsic Cyclizability `C0`):** `DNAcycP` (trained on raw biased `C0`) vs `DNAcycP2` (trained on biotin-bias-debiased `C0`).
  - **Purpose:** Directly tests Steer-8 assay-bias attribution: when scored against raw biased `C0`, `DNAcycP2` MUST leave a 10-bp biotin-tether periodic residual that `DNAcycP` absorbs — demonstrating how `weft-audit` flags assay-bias residuals when a debiased model is audited against raw experimental measurements.
