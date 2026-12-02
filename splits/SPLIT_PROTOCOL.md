# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Audit`

> **Mandatory Rules (`docs/META_PLAN.md` §3.3 & §3.7):**
> 1. All splits MUST use **single-axis splitting** (chromosomes OR assay/gene clusters—never double-disjoint split!) and be SHA256-hashed during `CP0` before touching positive data.
> 2. Place the **`VAULT_FINAL` exclusion guard as the very first statement** in every parser loop.
> 3. Measure post-filter `DEV` $N$, spatial/gene-block ACF, Fisher weight $W$, and `MDE_80%` during `CP0` for every Tier-1 habitat.

## Planned 6-Habitat Single-Axis Split Architecture
- **Genomic Coordinate Habitats (#1 Splicing decoys, #2 Mutation rates, #3 K562 PRO-cap `Puffin`/`ProCapNet`, #4 Cis-Reg/eQTLs, #5 Mouse/Human Chemical Dyads):**
  - `CAL` (Link/Floor-0 calibration only): `chr1` (or odd calibration chrom)
  - `DEV`: `chr3, chr5` (and odd dev chroms as needed for power)
  - `VAL_DEV`: `chr7` (internal replication & `CP1`–`CP3` audit follow-ups)
  - **`VAULT_FINAL` (SEALED UNTIL CP3 CLEARS):** Untouched `chr9, chr18, chr20, chr22` (strictly matched to model official test sets!)
- **Synthetic / Assay / Non-Human Habitats (Wong/Ishigami MPSA, HARPE DPR, Ribonanza DMS, Yeast `GSE36063`/Ribo-seq):**
  - Single-axis cluster/gene/scaffold split (`10% CAL / 40% DEV / 20% VAL_DEV / 30% VAULT_FINAL`) with paralogs (`>= 70%` identity) grouped inside the same split.

## Split Registry & SHA256 Checksums
*(Populate at `CP0` before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0.md`.)*

| Habitat | Split | Manifest Path | $N$ Units | Eff. `W` / `MDE_80%` | SHA256 | Seal Status |
|---|---|---|---:|---|---|---|
| *(TBD at CP0)* | `CAL` / `DEV` / `VAL_DEV` / `VAULT_FINAL` | — | — | — | `TBD` | **`VAULT_FINAL SEALED`** |
