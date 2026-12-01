# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Audit`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits MUST be defined, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery data. **`VAULT_FINAL` MUST remain untouched until `CP3` is explicitly signed off.**

> **Post-Chimera Single-Axis Split Rule (2026-12-01):** Split strictly on chromosomes (`chr1` cal, `chr3,5` `DEV`, `chr7` `VAL_DEV`, `chr9,18,20,22` `VAULT_FINAL`) or assay fold—never double-disjoint split. Verify live dataset availability + `W` / `MDE_80%` before closing `CP0`.

## Planned Split Architecture (Populate Exact Counts & Hashes at `CP0`)
- **`DEV`:** Calibration split (`chr1`) + dev audit chroms (`chr3, chr5` / dev gene/assay folds).
- **`VAL_DEV`:** Secondary audit folds (`chr7`, dev MPRA/MFASS splits) for CP1–CP3 audit follow-ups.
- **`VAULT_FINAL` (SEALED UNTIL CP3 CLEARS):** Untouched held-out chromosomes (`chr9`, `chr18`, `chr20`, `chr22` / locked held-out MPRA/TraitGym/DMS splits).

## Split Registry & SHA256 Checksums
*(Populate at `CP0` before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0.md`.)*

| Split | Role | Exact File / Manifest Path | $N$ Units | Seed / Rule | SHA256 | Seal Status |
|---|---|---|---:|---|---|---|
| `DEV` | Day 1–2 smoke & rapid iteration | *(TBD at CP0)* | — | — | `TBD` | `OPEN (CP0)` |
| `VAL_DEV` | Internal replication & CP1–CP3 audit follow-ups | *(TBD at CP0)* | — | — | `TBD` | `OPEN (CP1+)` |
| `VAULT_FINAL` | Single-shot untouched final confirmation | *(TBD at CP0)* | — | — | `TBD` | **`SEALED (UNLOCK ONLY POST-CP3)`** |

## Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
