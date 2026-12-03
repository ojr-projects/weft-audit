# Audit Handoff Packet — `CP0a` Pass-3 Remediation (`HANDOFF_CP0A_R2.md`)

- **Checkpoint:** `CP0a` Pass-3 Remediation (Steers 16–20) → **HALT (`AUDIT_DEBT = RED`)**
- **Remediation Commit:** `64f3ad5` *(prior Pass-3 audited commit: `e2e102c`; Pass-3 log commit: `33d4087`)*
- **Target Audit:** Claude Fable **Pass 4** (short targeted verification of Steers 16–20) + **O.J.R. Gating Decision** on Habitat #1 MFASS (Steer 18)
- **Hard Execution Guarantees Verified:** **ZERO `CP0b` estimator/null code written** · **ZERO `GSE296340` files on disk (`0`)** · **ZERO `DEV`/`VAULT_FINAL` numeric outcome reads** · **20/20 `splits/SHA256SUMS.txt` verified `OK`** · **`VAULT_FINAL` SEALED** · `~/code/WEFT` & `~/code/weft-phase` strictly untouched.

---

## 1. Decision Required from O.J.R. (Steer 18 — Habitat #1 MFASS)
Under the exact Ensembl BioMart training-chromosome paralog exclusion (`SpliceAI`/`Pangolin` protocol, Steer 19) + valid-outcome recount (Steer 18), Habitat #1 MFASS collapses to:
- **`DEV (chr3, chr5)`:** **`638` valid-outcome variants across `50` exons** (`CAL ICC = 0.196`, `DEFF = 3.957`, **`N_eff = 161.2`**, Floor-2 order-1 `MDE_80% = 0.721σ`, single-cell `ΔR² = 0.130`).
- Per Fable's binding default in Steer 18, the post-hoc `N_eff = 1,000` band was **withdrawn** from Gate B Condition 2 (`N_eff >= 2,000` restored). **Habitat #1 MFASS FAILS Gate B Condition 2** (`161.2 < 2,000` and `< 1,000`).
- **O.J.R. options before `CP0b`/`CP1-T1`:** (A) Demote MFASS to non-gating and either run a **2-of-2 gating Tier-1** on Habitats #2 (`W_eff = 458,176`) & #3 (`N_eff = 120,070`), OR replace Habitat #1's primary splicing arm with a high-$N$ synthetic MPSA (e.g., Rosenberg 2015 A5SS); or (B) explicitly override Gate B Condition 2 for MFASS in `AUDIT_STATE.md`.

---

## 2. Steer 16–20 Remediation & Claims-to-Artifacts Ledger (`64f3ad5`)

| Steer | Tag | Exact Fix Implemented | Committed Artifact(s) |
|---:|---|---|---|
| **16** | `[BLOCKING]` | **Suite 2 & Suite 7a (`dd-loss`) coarse-unit flips:** Suite 2 flips `(Rep1 ↔ Rep2)` at **`10-Mb` super-blocks** (`14` CAL + `15` DEV = **`29` coarse units**, $2^{29}$ states) strictly coarser than the `228` `1-Mb` test blocks; Suite 7a `dd-loss` swaps `(A ↔ B)` at **`10-Mb` super-blocks** (`14` coarse units across `40` strict paralog-free MFASS `CAL` exons, $2^{14} = 16{,}384$ states). **Suite 3 circular shift:** shifts compressed `N_acc = 57,614,966` accessible `[ts, tv1, tv2]` array (zero masked or invalid-ref positions). **Suites 3 & 4:** explicitly run Habitat #2's block-local centering inside every replicate. | `docs/NULL_SUITES_SPEC.md` §§1–2; `results/cp0a_summary.json` (`coarse_10mb_superblock_counts_steer16`) |
| **17** | `[BLOCKING]` | **Habitat #2 single clustering unit, §2 centering amendment & exact `site × alt_allele` DEFF:** Locked ONE unit: **`100-kb` genomic blocks (`--block-col blk100kb`)** — **`353` non-empty `DEV (chr22)` blocks** (`785` on `CAL chr16`), avoiding `39`-cluster 9-df sandwich rank deficiency — with **block-local within-`(100-kb block × alt_slot)` stratum centering** (each `100-kb` block uses only its own sites → zero cross-block coupling; explicitly amended in `FOUR_FLOOR_SPEC.md` §2). Exact `site × alt_allele` `CAL` (`172.8M` units, fixing `CpG>A/G/T` parsing): `ΔLL_CAL = +0.00657 bits/(site×allele)` (`+0.0197` /site); Floor-2 score DEFF p90 `= 1.4267` (median `1.14`, max `1.94`, adj. lag-1 corr median `0.071`) → **`DEV W_eff = 458,175.5 >> 2,000`** (`F2 OR = 1.013`, `F3 OR = 1.034`; even uncentered `100-kb` scalar DEFF `51.61` gives `W_eff = 12,666.9 >> 2,000`). | `pilot/cp0a_habitat2_germline.py`; `results/cp0a_habitat2_germline.json`; `docs/FOUR_FLOOR_SPEC.md` §§2–3; `docs/PROVENANCE_AND_ESTIMANDS.md`; `ROADMAP.md`; `splits/SPLIT_PROTOCOL.md` |
| **18** | `[BLOCKING]` | **Gate B Condition 2 restored + MFASS recount:** Withdrew post-hoc `N_eff ∈ [1,000, 2,000)` passing band (`N_eff >= 2,000` restored); logged order-1/targeted/`dd-loss` restriction as a dated post-measurement amendment (`2026-12-02`) in `ROADMAP.md` Changelog & row #1; restored explicit power falsifier & uninformative-null card note; recounted valid-outcome strict paralog-free `N_eff = 161.2` (and unfiltered valid-outcome `N_dev = 3,005`, `N_eff = 1,059.6` — all `192` missing `v2_dpsi` rows were on `chr1`) → escalated to O.J.R. | `ROADMAP.md` §§2–3 & Changelog; `pilot/cp0a_habitat1_mfass.py`; `results/cp0a_habitat1_mfass.json`; `splits/SPLIT_PROTOCOL.md` |
| **19** | `[BLOCKING]` | **MFASS Ensembl BioMart paralogs + HARPE exact Hamming `<= 3` + guard order:** Mapped `705/705` MFASS `chr1,3,5,7,9` exons by GRCh38 coords via Ensembl BioMart (`564/705` have a training-chrom paralog; `141` strict paralog-free) and regenerated MFASS manifests; replaced HARPE approximate seed clustering with **100% exact Hamming `<= 3`** via 4 disjoint pigeonhole blocks `[0:5],[5:10],[10:15],[15:19]` + vectorized 2-bit `uint64` XOR (`DEV`: `121,930` seqs, `118,555` clusters, `N_eff = 120,070.0`); moved `if seq not in cal_seqs: continue` strictly above `float(row[6/5])` in `read_cal_scores_only`; regenerated all 20 checksums (`sha256sum -c splits/SHA256SUMS.txt`: `20/20 OK`). | `pilot/cp0a_fetch_mfass_paralogs.py`; `results/cp0a_mfass_paralog_audit.json`; `pilot/cp0a_habitat1_mfass.py`; `pilot/cp0a_habitat3_harpe.py`; `results/cp0a_habitat3_harpe.json`; `splits/SHA256SUMS.txt`; `splits/SPLIT_PROTOCOL.md` |
| **20** | `[WORDING]` | Committed `results/cp0a_downloads.json` (`14` files, `901.75 MiB`, `gse296340_files_on_disk_count: 0` derived programmatically from disk); renamed hard-coded flags to `declared_*`; removed `"Pre-Registered Before Viewing Outcomes"` blanket label on Habitat #2 `ΔLL_CAL`; fixed `NULL_SUITES_SPEC.md` §1.4 exact binomials (`P(k>=34/500)=0.045`, false-kill `1.6%`/`1.7%`), closed `(0.058, 0.065]` gap (`pass <= 0.065`), and defined $\hat\lambda$; cleaned leftovers (`PROVENANCE_AND_ESTIMANDS.md:33`, `ROADMAP.md:5,92,97`, `README.md`, HARPE docstring). | `pilot/cp0a_inventory_downloads.py`; `results/cp0a_downloads.json`; `docs/NULL_SUITES_SPEC.md` §1.4; `ROADMAP.md`; `README.md`; `docs/PROVENANCE_AND_ESTIMANDS.md`; `pilot/cp0a_*.py` |

---

## 3. Factual Explanation of `22:49:59` & `22:54:39–40` File `atime`s (Steer 20)
1. **`22:49:59` (`~/code/WEFT/data/germline/1000g_30x_chr22.annotated.vcf.gz` only):** A one-off temporary helper (`pilot/cp0a_meta_check.py`, removed before commit `e2e102c`) opened the v1 `chr22` VCF solely to inspect the `#` header lines (`if not line.startswith("#"): break`, stopping before data row 1) to verify the NYGC 1000G VCF release format; `chr18` and `chr20` were NOT opened by that script, and zero variant rows were parsed.
2. **`22:54:39–40` (all files under `~/code/WEFT/data/`):** Ran `grep -rn 'annotated.vcf.gz' /home/oliver/code/WEFT/` to locate the original NYGC 1000G download URL in v1 scripts, which swept `~/code/WEFT/data/` touching binary `.vcf.gz` `atime`s in ~1 s without decompressing or reading variant records. Going forward, searches inside `~/code/WEFT/` strictly exclude `data/`.

---

## 4. Changed vs. Untouched Files & Known Weaknesses
- **Changed (`64f3ad5`, 24 files):** `AUDIT_STATE.md`, `README.md`, `ROADMAP.md`, `docs/FOUR_FLOOR_SPEC.md`, `docs/NULL_SUITES_SPEC.md`, `docs/PROVENANCE_AND_ESTIMANDS.md`, `splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`, `pilot/cp0a_{fetch_mfass_paralogs,habitat1_mfass,habitat2_germline,habitat3_harpe,habitat5b_basu,inventory_downloads,secondary_procap_and_decoys,write_sha256sums}.py`, `results/cp0a_{downloads,habitat1_mfass,habitat2_germline,habitat3_harpe,habitat5b_basu,mfass_paralog_audit,secondary_procap_and_decoys,summary}.json`.
- **Untouched:** `AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/DEV_INSIGHTS.md`, `docs/META_PLAN.md`, `docs/PROVENANCE_SOURCE_LEDGER.md`, `~/code/WEFT` (`v1.0.0`), `~/code/weft-phase`, and all `VAULT_FINAL` data/outcomes (sealed).
- **Known Weaknesses / Open Risks:**
  1. Habitat #1 MFASS fails Gate B Condition 2 under strict Ensembl paralog exclusion (`N_eff = 161.2`) and requires O.J.R.'s explicit call before `CP1-T1`.
  2. On raw `Baymer` residuals (`CAL chr16`) before Floors 1A/2, `100-kb` block-local adjacent-block score correlation has median `0.071` but `max_abs = 0.579` (driven by real unmodeled outer-flank signal × block-size variation); empirical FWER of `100-kb` blocks + block-local centering under real `chr16` spatial dependence must prove itself directly in `CP0b` Null Suites 3 & 4.
  3. Two throttled ENCODE K562 PRO-cap Rep 2 bigWigs (`ENCFF580QEK.bigWig`, `ENCFF328OOU.bigWig`, 33.8 MB total, `200 OK` in `cp0a_live_access_probe.json`) remain to be fetched at `CP0b` start for Suite 2.

---

## 5. Copy-Paste Prompt for Claude Fable (Pass 4 Verification)
```text
Read /home/oliver/code/weft-audit/CLAUDE.md, AUDIT_STATE.md, and docs/audit/HANDOFF_CP0A_R2.md at commit 64f3ad5.
Perform Pass 4 (targeted read-only verification of Pass 3 Steers 16–20) strictly verifying:
(1) Suite 2 & Suite 7a coarse 10-Mb flip units + Suite 3 compressed accessible-site shift & centering (Steer 16),
(2) Habitat #2 single 100-kb block unit + block-local centering + exact site×allele DEFF/W_eff (Steer 17),
(3) MFASS strict Ensembl paralog filter, valid-outcome recount, restored Gate B bar, HARPE exact Hamming<=3 + guard order, and Steer 20 items; append Pass 4 to docs/audit/AUDIT_LOG.md with verdict on clearing CP0a -> CP0b.
```
