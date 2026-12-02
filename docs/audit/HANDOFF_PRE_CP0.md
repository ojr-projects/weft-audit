# Audit Handoff Packet — `Pre-CP0` (Fable Pass 2 Verification)

- **Track:** `weft-audit`
- **Checkpoint:** `Pre-CP0` Scope, Splits, Provenance, Estimands, 4-Floor & Null Specs, Gates *(Zero code, zero data staged, `VAULT_FINAL` untouched)*
- **Last Audited Commit (Pass 1):** `7d10848`
- **Pass 1 Audit Log Commit:** `26a3c5f` *(commits `docs/audit/AUDIT_LOG.md` with Fable Pass 1 & O.J.R. Steer 2 waiver)*
- **Remediation Commit to Audit:** **`d8c32a3`** *(this handoff file is committed immediately on top as `HEAD`)*
- **`AUDIT_DEBT`:** **`RED — HALT & REQUEST AUDIT`** *(Implementer halted; no `CP0a` data staging or `CP0b` code until Pass 2 clears)*

---

## 1. Files Changed vs. Explicitly Untouched (Since `7d10848`)
- **Changed (`d8c32a3`):**
  - *New locked specs:* `docs/PROVENANCE_AND_ESTIMANDS.md`, `docs/FOUR_FLOOR_SPEC.md`, `docs/NULL_SUITES_SPEC.md`
  - *Updated governance/plans:* `splits/SPLIT_PROTOCOL.md`, `ROADMAP.md`, `README.md`, `AUDIT_STATE.md`, `AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/META_PLAN.md`
- **Changed (`26a3c5f`):** `docs/audit/AUDIT_LOG.md` (Fable Pass 1 + O.J.R. Steer 2 waiver; untouched by Neon)
- **Explicitly Untouched:** `pilot/` (`.gitkeep` only), `results/` (`.gitkeep` only), `docs/DEV_INSIGHTS.md`, `.gitignore`, `LICENSE`, `~/code/WEFT/`, `~/code/weft-phase/`, and all local data caches (`~/data/weft_shared/`). No data file was opened or staged; zero estimator code was written.

---

## 2. Steer-by-Steer Verification Ledger (Pass 1 Steers 1–12)
*(No numerical results exist yet at `Pre-CP0`; every claim in `d8c32a3` is a specification or literature-verified provenance entry.)*

| Steer | Tag | Remediation Artifact & Location |
|---:|---|---|
| **1** | `[BLOCKING]` | Single per-habitat split table exclusively in `splits/SPLIT_PROTOCOL.md` §1 (`#2`: `CAL=chr16`, `DEV=chr22`, `VAL_DEV=chr18`, `VAULT_FINAL=chr20`, zero overlap). All other docs point there without restating split chromosomes. |
| **2** | `[WAIVED — O.J.R.]` | Recorded permanently in `AUDIT_STATE.md` and `splits/SPLIT_PROTOCOL.md` §2; not re-litigated. |
| **3** | `[BLOCKING]` | `splits/SPLIT_PROTOCOL.md` designates `~/code/weft-phase/splits/SPLIT_PROTOCOL.md` as sole split owner for `GSE296340` (`CAL=chr1`, `DEV=odd 3..21`, `VAL_DEV=even 2..12`, `VAULT_FINAL=even 14..22`); `GSE36063`/`GSE82127` marked `IN-SAMPLE SANITY ONLY`. |
| **4** | `[BLOCKING]` | `docs/PROVENANCE_AND_ESTIMANDS.md` §1 verifies primary-source training/test splits for every Tier-1 model × dataset, computes per-habitat held-out intersections, and stamps `Roulette v5.2` (1000G), `MaxEntScan`, and `GSE36063`/`GSE82127` as `IN-SAMPLE — NON-GATING`. |
| **5** | `[BLOCKING]` | `ROADMAP.md` §§1–3 add win/lose mechanism, fixed comparator lists, one pre-registered primary contrast per Primary Habitat (#1, #2, #3), explicit non-passing Floor-1-only rule (`< 90%` collapse bar), numeric Booster bars ($\Delta R^2 \ge 0.005$ / $\Delta\text{LL} \ge 0.002$), 2-of-3 Go / 1-of-3 Narrow / 0-of-3 Kill, and $R=200$ Clopper–Pearson zero-grey-zone calibration rules. |
| **6** | `[BLOCKING]` | `docs/NULL_SUITES_SPEC.md` specifies all 7 hostile null suites + Check 8 `MDE_80%` planted-effect check with explicit `REAL`/`SEMI-SYNTHETIC` class labels, real biological-replicate count null (Suite 2, `CAL`/`DEV` only), restored refit-variance null (Suite 4), within-stratum heteroscedasticity null (Suite 6), $\rho \in \{0.85, 0.95, 0.99\}$ sweep (Suite 7), and mandatory oracle-fail proof ($\hat p_{\text{oracle}} \ge 0.50$) on all 8 checks. |
| **7** | `[BLOCKING]` | `docs/FOUR_FLOOR_SPEC.md` defines fit split (`CAL` only + Hoeffding order-1 re-centering inside `DEV` permutations), drops "strictly nested" for sequential order `0 → 1A → 1B → 2 → 3`, splits Floor 1 into `1A` (local composition) vs `1B` (regional context), defines cluster-sandwich studentized block permutations & post-Floor-2 `MDE_80%`, and mandates jitter-invariant statistics for structure/periodicity. |
| **8** | `[BLOCKING]` | `docs/PROVENANCE_AND_ESTIMANDS.md` §2 provides per-habitat estimand sheets: drops `DNAcycP2` vs `NuPoP`/`nuCpos` comparison (splits Habitat #5 into single-estimand Arm 5A `NuPoP v2` vs `nuCpos` and Arm 5B `DNAcycP` vs `DNAcycP2` biotin-bias control); relabels Ishigami drug MPSA as non-gating positive control; specifies native-genome vs fixed-plasmid input windows and assay-bias guards. |
| **9** | `[BLOCKING]` | `ROADMAP.md` §4, `AUDIT_STATE.md`, and `AGENTS.md` split `CP0` → `CP0a` (access/manifests/power, zero estimator code) + `CP0b` (prototype + nulls), each with a handoff; add mandatory audited halt `HANDOFF_CP1_T1.md` before any Tier-2 AWS spend; require `CP0a-T2` split lock before touching Tier-2 data. |
| **10–12** | `[WORDING]` | Primary (#1, #2, #3) vs Secondary (#5) vs Locked Tier-2 (#4, #6) named; premature claims ("True Specific Epistasis", "Exact FWER", "Leaderboard", "Protein", "Flagship", "8.7/10") purged or marked historical prior in `docs/BLUEPRINT.md`; `weft-phase` linkage marked conditional; `docs/META_PLAN.md` log path, binary path (`/home/oliver/data/weft_shared/weft_v1_bin`), and 100%-genome split accounting unified. |

---

## 3. Oracle-Fail Proofs
Not yet executable at `Pre-CP0` (zero code written by rule). Every one of the 8 checks in `docs/NULL_SUITES_SPEC.md` pre-registers an explicit broken oracle required to fail at $\hat p_{\text{oracle}} \ge 0.50$ during `CP0b`.

---

## 4. Known Weaknesses / Open Risks to Watch in `CP0a`–`CP0b`
1. **MFASS Held-Out `N_dev` (`chr3, chr5`):** MFASS has 27,733 variants genome-wide across 2,198 exons; after restricting to `chr3, chr5` non-paralog genes, `N_dev` is expected around `~2,500–3,000` (with exon-level clustering reducing $N_{\text{eff}}$). `CP0a` will measure exact post-filter $N_{\text{dev}}$ and `MDE_80%` before `CP0b`; if $N_{\text{eff}}$ falls below `2,000`, Habitat #1 will need to switch from blind 9-df order-2 scans to targeted low-df splice-region contrasts (or fail power cleanly at `CP0a`).
2. **HARPE DPR Synthetic Flank Transfer:** `Puffin` and `ProCapNet` were trained on endogenous human chromosomes, whereas HARPE DPR assays synthetic core promoters in a plasmid backbone. Floor-0 recalibration + Floor 1A composition cubic + secondary K562 PRO-cap cross-checks mitigate context shift, but shared plasmid-context bias could still inflate single-model Floor-2 residuals (making paired `dd-loss` between `Puffin` and `ProCapNet` the cleaner signal).
3. **Habitat #2 (`Baymer ODD`) Single-Model Risk:** Because `Roulette v5.2` is in-sample on 1000G, Habitat #2 has no held-out head-to-head neural comparator in Tier-1 and must clear the `< 90%` Floor-1B collapse rule + `ΔLL >= 0.002` bits/site Booster bar on Floor 2/3 beyond `Baymer`'s 9-mer window—which is genuinely falsifiable.

---

## 5. Copy-Paste Prompt for Claude Fable (Pass 2 — `Pre-CP0` Verification)
```text
Please run Pass 2 (Pre-CP0 verification) on ~/code/weft-audit at commit d8c32a3 (with handoff docs/audit/HANDOFF_PRE_CP0.md at HEAD).
Verify Pass 1 Steers 1 and 3-12 first (respecting O.J.R.'s 2026-12-02 waiver of Steer 2) against splits/SPLIT_PROTOCOL.md, docs/PROVENANCE_AND_ESTIMANDS.md, docs/FOUR_FLOOR_SPEC.md, docs/NULL_SUITES_SPEC.md, ROADMAP.md, README.md, AUDIT_STATE.md, AGENTS.md, CLAUDE.md, docs/BLUEPRINT.md, and docs/META_PLAN.md.
Confirm zero code/data was touched and VAULT_FINAL remains sealed.
Log Pass 2 in docs/audit/AUDIT_LOG.md with explicit closure/open tags for each steer, and state whether Pre-CP0 clears to enter CP0a (live download check, SHA256 split manifests, and N/ACF/W/MDE_80% with zero estimator code).
```
