# WEFT-Audit

**Universal 4-Floor Sequence-Model Error-Benchmarking & Diagnostics Suite (`pip install weft-audit`)**

*Main Publication Core of the consolidated [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) ecosystem. Consolidates all cross-domain sequence-model residual auditing tracks (`Splicing`, `Mutation Rates`, `1-bp Core Promoters`, `Cis-Regulation & Variants`, `Chromatin / Nucleosome Mechanics`, and `RNA Structure & Translation`) into one standardized, reusable error-benchmarking framework and public Audit Card standard.*

---

## Core Design: The 4-Floor Nested Error Decomposition
Every `weft-audit` report decomposes held-out prediction residuals ($y_i - \hat f(x_i)$) on natural-habitat benchmarks across **four strictly nested floors** (turning the `weft-microbe` raw-scale G-count trap into a first-class diagnostic feature!):
- **Floor 0 — Scale / Link Miscalibration:** Monotone recalibration (Platt / isotonic / spline on a disjoint calibration fold).
- **Floor 1 — Composition & Regional Proxies:** Low-df cubic polynomial in window composition (`GC%`, `G-count`, `AT%`, distinct `3-mer` complexity) + regional genomic covariates (1-Mb GC, replication timing, mappability, RepeatMasker).
- **Floor 2 — Link-Additive Sequence Misses:** Full-window order-1 sequence residuals *on the natural link scale*.
- **Floor 3 — True Specific Epistasis, Secondary Structure & Periodicity:** Non-additive pairwise/3-way interactions, `WC+GU` stems, or narrowband 10.3-bp rotational phasing — **always paired with an `MDE_80%` Power Certificate, strictly held-out Sparse Residual Booster `ΔR²`/`ΔLL`, and head-to-head `dd-audit` (`Model A vs Model B`)**.

## The 6 Canonical Natural-Habitat Panels (Local-First Tier-1 → AWS Tier-2)
- **Tier-1 Local (`CP1` First, Zero AWS):**
  1. **RNA Splicing & Splicing Drugs:** `MaxEntScan` vs `SpliceAI-10k` vs `Pangolin` (GENCODE hard decoys, Wong *BRCA2* GT+GC, MFASS, + **Ishigami/Kinney 2024 risdiplam/branaplam MPSA** folded from `weft-rna`)
  2. **Germline & Somatic Mutation Rates:** `Baymer` vs `Roulette v5.2` vs `MuRaL` (1000G/gnomAD even chroms `chr18`, `20`, `22`)
  3. **1-bp Transcription Initiation (`WEFT-TSS`):** **`Puffin`** (*Science* 2024, additive) vs **`ProCapNet`** (2024, epistatic) on ENCODE K562 PRO-cap + HARPE DPR
  5. **DNA Mechanics & Chemical Nucleosome Dyads:** `NuPoP v2`/`nuCpos` vs `DNAcycP2` on `GSE36063` (yeast), `GSE82127` (mouse), & **`GSE296340` (human HeLa)** *(direct bridge to `weft-phase`!)*
- **Tier-2 AWS GPU Burst (Only After Tier-1 Passes `CP1`):**
  4. **Cis-Regulation & Variant Effects:** `Enformer` vs `Borzoi` vs `ChromBPNet` vs `Malinois` vs `Evo 2` (Agarwal 2025 lentiMPRA, Gosai 2024, TraitGym eQTLs, ENCODE ATAC/CAGE)
  6. **RNA Structure & Translation:** `RNAfold` vs `RibonanzaNet`/`RiNALMo` (Ribonanza DMS/2A3, folded from `weft-rna`) & `choros` vs `iXnos` vs `Riboformer` (yeast/human Ribo-seq, folded from `weft-ribo`)

## Governance & Live State
- **Live Audit & Debt Status:** [`AUDIT_STATE.md`](AUDIT_STATE.md) *(Ready for optional `Pre-CP0` Fable Scope Review → `CP0`)*
- **Master Roadmap & Kill Gates:** [`ROADMAP.md`](ROADMAP.md)
- **3-Way Locked Splits:** [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
- **Blueprint & Meta-Plan:** [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md) · [`docs/META_PLAN.md`](docs/META_PLAN.md)

## License
MIT (see [`LICENSE`](LICENSE)).
