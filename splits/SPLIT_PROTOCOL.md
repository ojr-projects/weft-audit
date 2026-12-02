# Authoritative 3-Way Locked Split Protocol (`CAL` / `DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Audit`

> **SINGLE SOURCE OF TRUTH (Addressing Fable Pass 1 Steers 1, 3, 4, 12):**
> Every other document in this repository (`ROADMAP.md`, `README.md`, `docs/BLUEPRINT.md`) **points here** and MUST NOT restate chromosome lists.
>
> **Mandatory Standing Rules (`docs/META_PLAN.md` §3.3 & §3.7):**
> 1. **Single-Axis Splitting Only:** Every habitat splits along exactly one axis (chromosomes, chromosome arms, or sequence/gene clusters at $\ge 70\%$ identity—never double-disjoint splits).
> 2. **Fixed Splits (No Growth After `CP0a`):** `CAL`, `DEV`, `VAL_DEV`, and `VAULT_FINAL` are permanently fixed at `CP0a` and SHA256-hashed before touching any positive residuals. `DEV` is NEVER expanded post hoc for power.
> 3. **First-Line Vault Guard:** Every data parser MUST place the `VAULT_FINAL` exclusion check as the **very first statement** inside its record loop. `VAULT_FINAL` remains physically **SEALED** until `CP3` is signed off.
> 4. **Held-Out Model Intersections Only:** Chromosomes or units inside an audited model's training set are explicitly classified **`EXCLUDED (IN-SAMPLE)`** below—never placed into `DEV`, `VAL_DEV`, or `VAULT_FINAL`. This accounts for 100% of each genome/dataset and explains why held-out genomic habitats span the model's official test partition rather than `META_PLAN.md` §3.3's whole-genome 40–50 / 25–30 / 25–30 default.
> 5. **Cross-Repo Split Ownership (`weft-phase`):** For chemical nucleosome dyad datasets shared with `~/code/weft-phase` (`GSE296340`, `GSE82127`, `GSE36063`), **`weft-phase` is the sole split owner** (odd chromosomes = `CAL`/`DEV`, even chromosomes = `VAL_DEV`/`VAULT_FINAL`). `weft-audit` adopts that exact partition verbatim; both repos lock identical manifests before either stages the data.

---

## 1. Per-Habitat Authoritative Split Table (Zero Overlap, 100% Accounted For)

| Habitat (Tier & Role) | Dataset | Split Axis & Block Unit | `CAL` (Floors 0–2 Fit Only) | `DEV` (CP1 Smoke & Iteration) | `VAL_DEV` (CP1–CP3 Audit Follow-Ups) | **`VAULT_FINAL` (SEALED UNTIL POST-CP3)** | Excluded / Remainder (Explicit Accounting) |
|---|---|---|---|---|---|---|---|
| **#1 RNA Splicing** *(Tier-1 PRIMARY)* | MFASS (Cheung 2019); secondary GENCODE Hard Decoys | Chromosome (`exon_id` / `gene_id` block) | **`chr1`** | **`chr3, chr5`** | **`chr7`** | **`chr9`** | `chr2,4,6,8,10–22,X,Y` = **`EXCLUDED (IN-SAMPLE for SpliceAI-10k & Pangolin)`**; paralogous genes on `chr1,3,5,7,9` excluded per `SpliceAI`/`Pangolin` rules. |
| **#1 RNA Splicing** *(Secondary / Control)* | Wong 2018 MPSA (`HYBRID`, non-gating); Ishigami 2024 drug MPSA (`CONTROL`, non-gating) | Sequence-similarity cluster (`>= 70%` / Hamming $\le 1$ on 9-mer) | `10%` of clusters | `40%` of clusters | `20%` of clusters | `30%` of clusters | `0%` excluded (100% partitioned deterministically by SHA256-seeded cluster hash at `CP0a`). |
| **#2 Germline Mutation** *(Tier-1 PRIMARY)* | 1000G 30× rare non-coding accessible SNVs (`AC = 1..2`) | Chromosome (`1-Mb LD block`) | **`chr16`** | **`chr22`** | **`chr18`** | **`chr20`** | Odd autosomes (`chr1,3,...,21`) + `X,Y` = **`EXCLUDED (IN-SAMPLE for Baymer ODD.nfe_min_ac_2)`**. Remaining even autosomes (`chr2,4,6,8,10,12,14`) = **`UNALLOCATED RESERVE (untouched in Stage 1)`** to respect local `< 15 GB` budget. |
| **#3 Core Promoters** *(Tier-1 PRIMARY)* | HARPE DPR synthetic library (Vo Ngoc 2020, ~500k promoters) | Sequence-similarity cluster (`>= 70%` / edit distance $\le 3$ nt) | `10%` of clusters | `40%` of clusters | `20%` of clusters | `30%` of clusters | `0%` excluded after QC filter (100% synthetic, unseen by both `Puffin` & `ProCapNet`). |
| **#3 Core Promoters** *(Tier-1 Secondary)* | ENCODE K562 PRO-cap (`ENCSR261KBX`) | Chromosome / Chromosome arm (`1-Mb` / `gene_id` block) | **`chr10`** *(Puffin val; ProCapNet fold-matched)* | **`chr8`** | **`chr9p`** *(p-arm, centromere-separated)* | **`chr9q`** *(q-arm, centromere-separated)* | `chr1–7,11–22,X,Y` = **`EXCLUDED (IN-SAMPLE for Puffin)`**. *(Note: Because `chr8` is expected to have $N_{\text{dev}} < 2{,}000$, this secondary arm runs order-1 + targeted low-df contrasts only unless `CP0a` measures $N_{\text{dev}} \ge 2{,}000$.)* |
| **#5 Chromatin / Mechanics** *(Tier-1 Secondary — `weft-phase` Owner)* | Human HeLa chemical dyads (`GSE296340`, 2025) | Chromosome (`1-Mb` block; owned by `~/code/weft-phase/splits/SPLIT_PROTOCOL.md`) | **`chr1`** *(odd)* | **`chr3,5,7,9,11,13,15,17,19,21`** *(odd)* | **`chr2,4,6,8,10,12`** *(even)* | **`chr14,16,18,20,22`** *(even)* | `chrX,Y,M` = **`EXCLUDED (sex/mito)`**. `GSE36063` (yeast) & `GSE82127` (mouse) = **`IN-SAMPLE SANITY ONLY`** for `NuPoP`/`nuCpos` (never held-out). |
| **#5B Assay-Bias Control** *(Tier-1 Control)* | Basu 2021 Loop-seq Random Library ($N = 12,472$) | Sequence cluster (`>= 70%` identity) | `10%` of clusters | `40%` of clusters | `20%` of clusters | `30%` of clusters | Basu Tiling Library = **`EXCLUDED (IN-SAMPLE for DNAcycP & DNAcycP2)`**. |
| **#4 Cis-Reg & Variants** *(Tier-2 AWS — LOCKED)* | Agarwal 2025 lentiMPRA; TraitGym eQTLs | Region/chromosome intersection of `Enformer`/`Borzoi`/`ChromBPNet`/`Malinois` | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **LOCKED:** Must be locked & audited after `CP1-T1` clears and BEFORE any Tier-2 data is downloaded or touched! |
| **#6 RNA Structure & Ribo** *(Tier-2 AWS — LOCKED)* | Ribonanza DMS/2A3; Yeast/Human Ribo-seq | RNA family (`Ribonanza`) / transcript paralog cluster (`Ribo-seq`) | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **Locked in `CP0a-T2`** | **LOCKED:** Must be locked & audited after `CP1-T1` clears and BEFORE any Tier-2 data is downloaded or touched! |

### Zero-Overlap Verification
- **Habitat #1:** `{chr1} ∩ {chr3, chr5} ∩ {chr7} ∩ {chr9} = ∅`.
- **Habitat #2:** `{chr16} ∩ {chr22} ∩ {chr18} ∩ {chr20} = ∅`. *(Resolves Fable Steer 1 completely.)*
- **Habitat #3 (Endogenous):** `{chr10} ∩ {chr8} ∩ {chr9p} ∩ {chr9q} = ∅`.
- **Habitat #5 (`GSE296340`, `weft-phase` owner):** `{chr1} ∩ {odd 3..21} ∩ {even 2..12} ∩ {even 14..22} = ∅`, and `CAL ∪ DEV` = all odd autosomes, `VAL_DEV ∪ VAULT_FINAL` = all even autosomes — 100% identical to `weft-phase`'s odd-dev / even-vault partition. *(Resolves Fable Steer 3 completely.)*

---

## 2. Prior-Exposure Note (O.J.R. Waiver of Steer 2, 2026-12-02)
Per O.J.R.'s waiver logged in `AUDIT_STATE.md` and `docs/audit/AUDIT_LOG.md` (Pass 1, Steer 2): `weft-audit` starts afresh as its own rediscovery track; prior analysis of chromosomes or datasets in `WEFT v1` is **not** a split-burnout constraint here, and `WEFT v1` outcomes are not used to infer or pass outcomes in `weft-audit`. No sibling track (`weft-rna`, `weft-ribo`, `weft-forensics`) ran code prior to consolidation; `weft-phase` has not yet staged `GSE296340` (`Pre-CP0`, `AUDIT_DEBT = RED`), so `VAULT_FINAL` is untouched across all active habitats.

---

## 3. Split Manifest Registry & SHA256 Checksums
*(Populated programmatically by committed `CP0a` scripts — zero ad-hoc numbers — before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0A.md`.)*

| Habitat | Dataset | Split | Manifest Path | Post-Filter $N$ | Block ACF / $N_{\text{eff}}$ | Eff. `W` & `MDE_80%` | SHA256 | Seal Status |
|---|---|---|---|---:|---:|---|---|---|
| *(Populated at `CP0a`)* | — | `CAL` / `DEV` / `VAL_DEV` / `VAULT_FINAL` | — | — | — | — | `TBD` | **`VAULT_FINAL SEALED`** |

## 4. `VAULT_FINAL` Unseal Log
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
