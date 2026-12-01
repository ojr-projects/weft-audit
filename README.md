# WEFT-Audit

**Universal Calibrated Statistical Auditor & Blind-Spot Leaderboard for Genomic, RNA & Protein Foundation Models**

*Part of the broader [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem. Initialized 2026-12-01 under the cross-model adversarial auditing Meta-Plan (`docs/META_PLAN.md`).*

---

## Overview
- **Portfolio Blueprint Score:** `8.7 / 10` (see [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md))
- **Stage-1 Engine (`CP0`–`CP1`):** Frozen `WEFT v1.0.0` (`continuous --score-input`) + Python GLM/NB/cluster/dyad prototype (ZERO Rust forks in Stage 1)
- **Stage-2 Engine (`CP2+`, gated on `CP1` survival):** Shared `~/code/weft-core` crate + PyO3/maturin (`pip install weft-audit`): GLM/NB/Beta-Binomial weights, cluster perms, variant `Δ`-auditing, 4-way triage, sparse residual booster, `dd-audit`
- **Primary Public Datasets:** Splicing (`SpliceAI`/`Pangolin` on GENCODE/Wong/MFASS — SpliceAI weights & Wong already cached!), Cis-Reg (`Borzoi`/`Enformer`/`ChromBPNet` on Agarwal 2025 lentiMPRA & TraitGym), Mutation (`MuRaL`/`Evo 2`/`Roulette` on 1000G/gnomAD), Chromatin (`DNAcycP2` on Brogaard/Voong), optional `WEFT-TSS` (`Puffin` vs `ProCapNet`)
- **Compute Policy:** Stage 1: Local for SpliceAI/Wong/DNAcycP2 (`<= 12T / 1h`, RTX 4070 `< 10 GB` VRAM); **escalate to AWS GPU spot (`g5`/`g6`)** for `Evo 2 7B`, bulk `Borzoi`/`Enformer`, or `RiNALMo` scoring!

## Governance & Live State
- **Live Audit & Debt Status:** [`AUDIT_STATE.md`](AUDIT_STATE.md)
- **Master Roadmap & Kill Gates:** [`ROADMAP.md`](ROADMAP.md)
- **3-Way Locked Splits (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
- **Implementer & Auditor Charters:** [`AGENTS.md`](AGENTS.md) (Neon) · [`CLAUDE.md`](CLAUDE.md) (Fable)
- **Running Audit Log:** [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md)

## Target End-State (If Surviving `CP1`–`CP4`)
1. Technical Report (`paper/weft_audit_technical_report.pdf`)
2. Development & Process Report (`paper/weft_audit_process_report.pdf`)
3. Interactive GitHub Pages Showcase Site (`explainer/index.html`, linked from the master WEFT Hub)

*(If falsified at `CP1`, closes cleanly with an honest 1-page `KILL_REPORT.md`.)*

## License
MIT (see [`LICENSE`](LICENSE)).
