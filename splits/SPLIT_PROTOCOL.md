# Authoritative 3-Way Locked Split Protocol (`CAL` / `DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Audit`

> **SINGLE SOURCE OF TRUTH (Addressing Fable Pass 1 Steers 1, 3, 4, 12):**
> Every other document in this repository (`ROADMAP.md`, `README.md`, `docs/BLUEPRINT.md`) **points here** and MUST NOT restate chromosome lists.
>
> **Mandatory Standing Rules (`docs/META_PLAN.md` §3.3 & §3.7):**
> 1. **Single-Axis Splitting Only:** Every habitat splits along exactly one axis (chromosomes, chromosome arms, or sequence/gene clusters at $\ge 70\%$ identity—never double-disjoint splits).
> 2. **Fixed Splits (No Growth After `CP0a`):** `CAL`, `DEV`, `VAL_DEV`, and `VAULT_FINAL` are permanently fixed at `CP0a` and SHA256-hashed before touching any positive residuals. `DEV` is NEVER expanded post hoc for power.
> 3. **First-Line Vault Guard:** Every data parser MUST place the `VAULT_FINAL` exclusion check as the **very first statement** inside its record loop. `VAULT_FINAL` remains physically **SEALED** until `CP3` is signed off.
> 4. **Held-Out Model Intersections Only:** Chromosomes or units inside an audited model's training set are explicitly classified **`EXCLUDED (IN-SAMPLE)`** below—never placed into `DEV`, `VAL_DEV`, or `VAULT_FINAL`. This accounts for 100% of each genome/dataset and explains why held-out genomic habitats span the model's official test partition rather than `META_PLAN.md` §3.3's whole-genome 40–50 / 25–30 / 25–30 default.
> 5. **Cross-Repo Split Ownership (`weft-phase`, Steer 3):** For chemical nucleosome dyad datasets shared with `~/code/weft-phase` (`GSE296340`, `GSE82127`, `GSE36063`), **`weft-phase` (`~/code/weft-phase/splits/SPLIT_PROTOCOL.md @ 781a0b7`) is the sole split owner**. Matching `weft-phase @ 781a0b7`, **Arm 5A (`GSE296340`) is formally `DEFERRED TO STAGE 2`** (zero `GSE296340` downloads, manifests, or staging occur in Stage 1 `CP0a`–`CP1-T1`). Before any Stage-2 Arm 5A work begins, `weft-audit` will record the `CAL` subset of `weft-phase`'s `DEV` directly in `weft-phase/splits/SPLIT_PROTOCOL.md`.

---

## 1. Per-Habitat Authoritative Split Table (Zero Overlap, 100% Accounted For)

| Habitat (Tier & Role) | Dataset | Split Axis & Block Unit | `CAL` (Floors 0–2 Fit Only) | `DEV` (CP1 Smoke & Iteration) | `VAL_DEV` (CP1–CP3 Audit Follow-Ups) | **`VAULT_FINAL` (SEALED UNTIL POST-CP3)** | Excluded / Remainder (Explicit Accounting) |
|---|---|---|---|---|---|---|---|
| **#1 RNA Splicing** *(Tier-1 PRIMARY)* | MFASS (Cheung 2019); secondary GENCODE Hard Decoys | Chromosome (`exon_id` / `gene_id` block) | **`chr1`** | **`chr3, chr5`** | **`chr7`** | **`chr9`** | `chr2,4,6,8,10–22,X,Y` = **`EXCLUDED (IN-SAMPLE for SpliceAI-10k & Pangolin)`**; paralogous genes on `chr1,3,5,7,9` excluded per `SpliceAI`/`Pangolin` rules. |
| **#1 RNA Splicing** *(Secondary / Control)* | Wong 2018 MPSA (`HYBRID`, non-gating); Ishigami 2024 drug MPSA (`CONTROL`, non-gating) | Sequence-similarity cluster (`>= 70%` / Hamming $\le 1$ on 9-mer) | `10%` of clusters | `40%` of clusters | `20%` of clusters | `30%` of clusters | `0%` excluded (100% partitioned deterministically by SHA256-seeded cluster hash at `CP0a`). |
| **#2 Germline Mutation** *(Tier-1 PRIMARY)* | 1000G 30× rare non-coding accessible SNVs (`AC = 1..2`, `site × alt_allele`) | Chromosome (`100-kb genomic block`, `--block-col blk100kb`) | **`chr16`** | **`chr22`** | **`chr18`** | **`chr20`** | Odd autosomes (`chr1,3,...,21`) + `X,Y` = **`EXCLUDED (IN-SAMPLE for Baymer ODD.nfe_min_ac_2)`**. Remaining even autosomes (`chr2,4,6,8,10,12,14`) = **`UNALLOCATED RESERVE (untouched in Stage 1)`** to respect local `< 15 GB` budget. |
| **#3 Core Promoters** *(Tier-1 PRIMARY)* | HARPE DPR synthetic library (Vo Ngoc 2020, ~500k promoters) | Sequence-similarity cluster (exact Hamming distance $\le 3$ nt on 19-nt DPR, 4-block pigeonhole, 100% recall) | `10%` of clusters | `40%` of clusters | `20%` of clusters | `30%` of clusters | `0%` excluded after QC filter (100% synthetic, unseen by both `Puffin` & `ProCapNet`). |
| **#3 Core Promoters** *(Tier-1 Secondary)* | ENCODE K562 PRO-cap (`ENCSR261KBX`) | Chromosome / Chromosome arm (`1-Mb` / `gene_id` block) | **`chr10`** *(Puffin val; ProCapNet fold-matched)* | **`chr8`** | **`chr9p`** *(p-arm, centromere-separated)* | **`chr9q`** *(q-arm, centromere-separated)* | `chr1–7,11–22,X,Y` = **`EXCLUDED (IN-SAMPLE for Puffin)`**. *(Note: Because `chr8` is expected to have $N_{\text{dev}} < 2{,}000$, this secondary arm runs order-1 + targeted low-df contrasts only unless `CP0a` measures $N_{\text{dev}} \ge 2{,}000$.)* |
| **#5A Chromatin / Mechanics** *(DEFERRED STAGE 2 — `weft-phase` Owner @ `781a0b7`)* | Human HeLa chemical dyads (`GSE296340`, 2025) — **NOT STAGED IN STAGE 1** | Chromosome (`1-Mb` block; copied verbatim from `~/code/weft-phase/splits/SPLIT_PROTOCOL.md @ 781a0b7`) | **`chr1`** *(proposed subset of owner's `DEV`; to be recorded in `weft-phase` before Stage 2)* | **`chr3,5,7,9,11,13,15,17,19,22`** *(remaining 10 chroms of owner's 11-chrom `DEV`)* | **`chr4,6,12,14,18,21`** *(exact owner `VAL_DEV`)* | **`chr2,8,10,16,20`** *(exact owner `VAULT_FINAL`)* | `chrX,Y,M` = **`EXCLUDED (sex/mito)`**. `GSE36063` (yeast) & `GSE82127` (mouse) = **`IN-SAMPLE SANITY ONLY`** for `NuPoP`/`nuCpos`. **Zero `GSE296340` files touched in Stage 1.** |
| **#5B Assay-Bias Control** *(Tier-1 Control)* | Basu 2021 Loop-seq Random Library ($N = 12,472$) | Sequence cluster (`>= 70%` identity) | `10%` of clusters | `40%` of clusters | `20%` of clusters | `30%` of clusters | Basu Tiling Library = **`EXCLUDED (IN-SAMPLE for DNAcycP & DNAcycP2)`**. |
| **#4 Cis-Reg & Variants** *(Tier-2 AWS — LOCKED)* | Agarwal 2025 lentiMPRA; TraitGym eQTLs | Region/chromosome intersection of `Enformer`/`Borzoi`/`ChromBPNet`/`Malinois` | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **LOCKED:** Must be locked & audited after `CP1-T1` clears and BEFORE any Tier-2 data is downloaded or touched! |
| **#6 RNA Structure & Ribo** *(Tier-2 AWS — LOCKED)* | Ribonanza DMS/2A3; Yeast/Human Ribo-seq | RNA family (`Ribonanza`) / transcript paralog cluster (`Ribo-seq`) | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **LOCKED:** Must be locked & audited after `CP1-T1` clears and BEFORE any Tier-2 data is downloaded or touched! |

### Zero-Overlap Verification
- **Habitat #1:** `{chr1} ∩ {chr3, chr5} ∩ {chr7} ∩ {chr9} = ∅`.
- **Habitat #2:** `{chr16} ∩ {chr22} ∩ {chr18} ∩ {chr20} = ∅`. *(Resolves Fable Steer 1 completely.)*
- **Habitat #3 (Endogenous):** `{chr10} ∩ {chr8} ∩ {chr9p} ∩ {chr9q} = ∅`.
- **Habitat #5A (`GSE296340`, `weft-phase @ 781a0b7` owner, DEFERRED TO STAGE 2):** `{chr1} ∩ {chr3,5,7,9,11,13,15,17,19,22} ∩ {chr4,6,12,14,18,21} ∩ {chr2,8,10,16,20} = ∅`, matching `weft-phase`'s exact `DEV` (`chr1,3,5,7,9,11,13,15,17,19,22`), `VAL_DEV` (`chr4,6,12,14,18,21`), and `VAULT_FINAL` (`chr2,8,10,16,20`) verbatim. *(Resolves Fable Steer 3.)*

---

## 2. Prior-Exposure Note (O.J.R. Waiver of Steer 2, 2026-12-02)
Per O.J.R.'s waiver logged in `AUDIT_STATE.md` and `docs/audit/AUDIT_LOG.md` (Pass 1, Steer 2): `weft-audit` starts afresh as its own rediscovery track; prior analysis of chromosomes or datasets in `WEFT v1` is **not** a split-burnout constraint here, and `WEFT v1` outcomes are not used to infer or pass outcomes in `weft-audit`. No sibling track (`weft-rna`, `weft-ribo`, `weft-forensics`) ran code prior to consolidation; `weft-phase` has not yet staged `GSE296340` (`Pre-CP0`, `AUDIT_DEBT = RED`), so `VAULT_FINAL` is untouched across all active habitats.

---

## 3. Split Manifest Registry & SHA256 Checksums (`CP0a` Pass-3 Remediated Lock — 2026-12-02)
*Generated programmatically by committed `CP0a` scripts (`pilot/cp0a_fetch_mfass_paralogs.py`, `pilot/cp0a_habitat1_mfass.py`, `pilot/cp0a_habitat2_germline.py`, `pilot/cp0a_habitat3_harpe.py`, `pilot/cp0a_secondary_procap_and_decoys.py`, `pilot/cp0a_habitat5b_basu.py`, aggregated in `splits/SHA256SUMS.txt` — 20/20 verified `OK`). Zero `DEV` or `VAULT_FINAL` numeric outcomes were inspected (`CAL`-only ICC/ACF/variance).*

| Habitat | Dataset | Split | Manifest Path (`splits/SHA256SUMS.txt`) | Post-Filter $N$ | Blocks / `CAL` DEFF | Eff. $N_{\text{eff}}$ or $W_{\text{eff}}$ & `MDE_80%` | SHA256 (first 16 hex) | Seal Status |
|---|---|---|---|---:|---|---|---|
| **#1 Splicing** *(Primary — FAILS GATE B COND. 2, ESCALATED TO O.J.R.)* | MFASS (strict Ensembl BioMart paralog-free + valid outcome) | `CAL` | `splits/manifests/habitat1_mfass/mfass_cal.tsv` | `481` | `40` exons (`ICC=0.196`) | `CAL` `std=0.156`, `58.4%` `|ΔPSI|<0.05` | `ae22fc92bd91d5a9` | `LOCKED (CP0a-R2)` |
| **#1 Splicing** *(Primary — FAILS GATE B COND. 2, ESCALATED TO O.J.R.)* | MFASS (strict Ensembl BioMart paralog-free + valid outcome) | `DEV` | `splits/manifests/habitat1_mfass/mfass_dev.tsv` | `638` | `50` exons (`DEFF=3.957`) | **$N_{\text{eff}}=161.2 \ll 2{,}000$**; F2 ord-1 `MDE=0.721σ` (`ΔR²=0.130`) | `09efbe3220c52228` | `LOCKED (CP0a-R2)` |
| **#1 Splicing** *(Primary)* | MFASS (strict Ensembl BioMart paralog-free + valid outcome) | `VAL_DEV` | `splits/manifests/habitat1_mfass/mfass_val_dev.tsv` | `248` | `19` exons | — | `9291fe1538d6a87c` | `LOCKED (CP1+)` |
| **#1 Splicing** *(Primary)* | MFASS (strict Ensembl BioMart paralog-free + valid outcome) | **`VAULT_FINAL`** | `splits/manifests/habitat1_mfass/mfass_vault_final.tsv` | `320` | `23` exons | — | `f5e786b48dfe2e50` | **`SEALED (POST-CP3)`** |
| **#2 Mutation** *(Primary)* | 1000G 30× (`Baymer ODD`, `site × alt_allele`) | `CAL` | `splits/manifests/habitat2_germline/germline_cal_chr16_accessible.bed` | `57,614,966` bp (`172.8M` units) | `785` `100-kb` (`score DEFF p90=1.43`) | `CAL` `ΔLL=+0.00657` bits/(site×allele) (`+0.0197` /site) | `be80c8c9442d83c1` | `LOCKED (CP0a)` |
| **#2 Mutation** *(Primary)* | 1000G 30× (`Baymer ODD`, `site × alt_allele`) | `DEV` | `splits/manifests/habitat2_germline/germline_dev_chr22_accessible.bed` | `25,242,707` bp (`75.7M` units) | **`353` `100-kb`** (`score DEFF p90=1.43`) | **$W_{\text{eff}}=458{,}176$** (`scalar=12,667`); F2 `OR=1.013`, F3 `OR=1.034` | `8c65a16637f99f8b` | `LOCKED (CP0a)` |
| **#2 Mutation** *(Primary)* | 1000G 30× (`Baymer ODD`, `site × alt_allele`) | `VAL_DEV` | `splits/manifests/habitat2_germline/germline_val_dev_chr18_accessible.bed` | `63,318,964` bp (`190.0M` units) | `754` `100-kb` | — | `3822868d3ba2604e` | `LOCKED (CP1+)` |
| **#2 Mutation** *(Primary)* | 1000G 30× (`Baymer ODD`, `site × alt_allele`) | **`VAULT_FINAL`** | `splits/manifests/habitat2_germline/germline_vault_final_chr20_accessible.bed` | `49,278,286` bp (`147.8M` units) | `623` `100-kb` | — | `5326a400c1798473` | **`SEALED (POST-CP3)`** |
| **#3 Promoters** *(Primary)* | HARPE DPR (`GSE139635`, exact Hamming $\le 3$) | `CAL` | `splits/manifests/habitat3_harpe/harpe_dpr_cell_cal.tsv` | `30,250` | `29,380` clusters (`ICC=0.250`) | `CAL` SB ceiling $R^2_{\max}=0.462$ (`log2(score+1)`) | `8a1f63a6e3fa8951` | `LOCKED (CP0a-R2)` |
| **#3 Promoters** *(Primary)* | HARPE DPR (`GSE139635`, exact Hamming $\le 3$) | `DEV` | `splits/manifests/habitat3_harpe/harpe_dpr_cell_dev.tsv` | `121,930` | `118,555` clusters (`DEFF=1.016`) | **$N_{\text{eff}}=120{,}070$**; F2 `0.025σ`, F3 `0.066σ` (`ΔR²=0.00027`) | `d7e72bdd06063774` | `LOCKED (CP0a-R2)` |
| **#3 Promoters** *(Primary)* | HARPE DPR (`GSE139635`, exact Hamming $\le 3$) | `VAL_DEV` | `splits/manifests/habitat3_harpe/harpe_dpr_cell_val_dev.tsv` | `60,664` | `58,943` clusters | — | `6f820cd5e06d8f95` | `LOCKED (CP1+)` |
| **#3 Promoters** *(Primary)* | HARPE DPR (`GSE139635`, exact Hamming $\le 3$) | **`VAULT_FINAL`** | `splits/manifests/habitat3_harpe/harpe_dpr_cell_vault_final.tsv` | `90,676` | `88,257` clusters | — | `bae8c23c3631e6fd` | **`SEALED (POST-CP3)`** |
| **#3 Promoters** *(Secondary)* | ENCODE K562 PRO-cap (`ENCSR261KBX`) | `CAL` / `DEV` / `VAL_DEV` / **`VAULT_FINAL`** | `splits/manifests/habitat3_procap_secondary/procap_k562_*.tsv` | `1,248` / `1,078` / `237` / `964` | `110` / `118` / `27` / `66` 1-Mb (`14`/`15` `10-Mb` super-blocks) | `DEV=1,078 < 2,000` (targeted low-df / ord-1 only!) | `913a6078` / `090ca7b5` / `de9f727c` / `9131935f` | **`VAULT_FINAL SEALED`** |
| **#5B Control** *(Non-Gating)* | Basu 2021 Loop-seq Random | `CAL` / `DEV` / `VAL_DEV` / **`VAULT_FINAL`** | `splits/manifests/habitat5b_basu/basu_random_*.tsv` | `1,183` / `5,029` / `2,462` / `3,798` | Unique 50-mers (`DEFF=1.0`) | `DEV=5,029`; 10-bp band `MDE=0.040σ` (`ΔR²=0.0016`) | `8749a27d` / `83e1f3eb` / `d9ea43b1` / `f922d45b` | **`VAULT_FINAL SEALED`** |
| **#5A Chromatin** *(Deferred)* | `GSE296340` (`weft-phase` owner) | — | *None (Deferred to Stage 2; Steer 3 respected)* | `0` | — | — | `N/A` | **`NOT STAGED`** |

## 4. `VAULT_FINAL` Unseal Log
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
