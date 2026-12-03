# Audit Handoff Packet — `CP0a` Pass-3 Remediation + Option 2A (`HANDOFF_CP0A_R2.md`)

- **Checkpoint:** `CP0a` Pass-3 Remediation (Steers 16–20) + O.J.R. Habitat #1 Replacement (Option 2A) → **HALT (`AUDIT_DEBT = RED`)**
- **Remediation Commits:** `64f3ad5` (Steers 16–20) + **`9db2bff`** (O.J.R. Option 2A: GTEx v8 4-Tissue SpliceMap Primary) *(prior Pass-3 audited commit: `e2e102c`; Pass-3 log: `33d4087`)*
- **Target Audit:** Claude Fable **Pass 4** (targeted verification of Steers 16–20 + Option 2A manifests/specs to clear `CP0a → CP0b`)
- **Hard Execution Guarantees Verified:** **ZERO `CP0b` estimator/null code written** · **ZERO `GSE296340` files on disk (`0`)** · **ZERO `DEV`/`VAULT_FINAL` numeric outcome reads** · **24/24 `splits/SHA256SUMS.txt` verified `OK`** · **`VAULT_FINAL` SEALED** · `1,014.4 MiB` (`0.991 GB << 15 GB` ceiling) total local raw data · `~/code/WEFT` & `~/code/weft-phase` strictly untouched.

---

## 1. O.J.R. Decision Executed (Steer 18 — Habitat #1 Option 2A Replacement)
Under strict Ensembl BioMart training-chromosome paralog exclusion (`SpliceAI`/`Pangolin` protocol, Steer 19) + valid-outcome recount (Steer 18), MFASS collapsed to `N_dev = 638` (`50` exons, `N_eff = 161.2 << 2,000`), failing Gate B Condition 2 after withdrawing the post-hoc `1,000` floor.
**Per O.J.R. decision (2026-12-03, Option 2A):**
1. **MFASS** (strict paralog-free, `N_eff = 161.2`) is demoted to **`SECONDARY — NON-GATING`** (kept hashed & sealed with honest `MDE_80% = 0.721σ` certificate).
2. **Habitat #1 Primary** is now **GTEx v8 4-Tissue SpliceMap** (Wagner et al. *Nat. Genet.* 2023, DOI `10.1038/s41588-023-01373-3`, Zenodo `10.5281/zenodo.6408906`; `Brain_Cortex`, `Heart_Left_Ventricle`, `Liver`, `Testis` — matching `Pangolin`'s exact 4 tissues) restricted strictly to the **`1,792` Ensembl BioMart paralog-free GRCh38 protein-coding genes** on `chr1,3,5,7,9` (all `3,964` genes with any training-chromosome paralog excluded).
3. **Result (`results/cp0a_habitat1_gtex_splicemap.json`, zero `DEV`/`VAULT_FINAL` outcome reads):**
   - `CAL (chr1)`: `18,038` competing sites (`8,750` `5'ss` [`99.95%` GT/GC] + `9,288` `3'ss` [`99.94%` AG]) across `501` genes (`24` `10-Mb` super-blocks; `ICC = 0.0124 / 0.0038`; median cross-tissue SD `= 0.0045`).
   - `DEV (chr3, chr5)`: **`17,103` sites** (`8,511` `5'ss` + `8,592` `3'ss`) across **`502` independent genes** → **`N_eff = 6,403` (`5'ss`) / `7,716` (`3'ss`) / `8,301` (combined)** — clearing the restored **`N_eff >= 2,000`** bar even under conservative `ICC = 0.10` sensitivity (`N_eff >= 2,146`)!
   - All 3 Primary Gating Habitats now clear the restored `N_eff >= 2,000` / `W_eff >= 2,000` bar: **#1 GTEx SpliceMap (`N_eff = 6.4k/7.7k`)**, **#2 1000G Baymer (`W_eff = 458k`)**, **#3 HARPE DPR (`N_eff = 120k`)**.

---

## 2. Steer 16–20 Remediation & Claims-to-Artifacts Ledger (`64f3ad5` → `9db2bff`)

| Steer | Tag | Exact Fix Implemented | Committed Artifact(s) |
|---:|---|---|---|
| **16** | `[BLOCKING]` | **Suite 2 & Suite 7a (`dd-loss`) coarse-unit flips:** Suite 2 flips `(Rep1 ↔ Rep2)` at **`10-Mb` super-blocks** (`14` CAL + `15` DEV = **`29` coarse units**, $2^{29}$ states) strictly coarser than `228` `1-Mb` test blocks; Suite 7a `dd-loss` swaps `(A ↔ B)` at **`10-Mb` super-blocks** (**`24` coarse units** spanning `501` strict paralog-free GTEx SpliceMap `CAL` genes, $2^{24} \approx 1.68\times 10^7$ states). **Suite 3 circular shift:** shifts compressed `N_acc = 57,614,966` accessible `[ts, tv1, tv2]` array (zero masked/invalid-ref bases). **Suites 3 & 4:** explicitly run Habitat #2's block-local centering inside every replicate. | `docs/NULL_SUITES_SPEC.md` §§1–2; `results/cp0a_summary.json` (`coarse_10mb_superblock_counts_steer16`) |
| **17** | `[BLOCKING]` | **Habitat #2 single clustering unit, §2 centering amendment & exact `site × alt_allele` DEFF:** Locked ONE unit: **`100-kb` genomic blocks (`--block-col blk100kb`)** — **`353` non-empty `DEV (chr22)` blocks** (`785` on `CAL chr16`), avoiding `39`-cluster 9-df sandwich rank deficiency — with **block-local within-`(100-kb block × alt_slot)` stratum centering** (each `100-kb` block uses only its own sites → zero cross-block coupling; explicitly amended in `FOUR_FLOOR_SPEC.md` §2). Exact `site × alt_allele` `CAL` (`172.8M` units, fixing `CpG>A/G/T` parsing): `ΔLL_CAL = +0.00657 bits/(site×allele)` (`+0.0197` /site); Floor-2 score DEFF p90 `= 1.4267` (median `1.14`, max `1.94`, adj. lag-1 corr median `0.071`) → **`DEV W_eff = 458,175.5 >> 2,000`** (`F2 OR = 1.013`, `F3 OR = 1.034`; uncentered `100-kb` scalar DEFF `51.61` still yields `W_eff = 12,666.9 >> 2,000`). | `pilot/cp0a_habitat2_germline.py`; `results/cp0a_habitat2_germline.json`; `docs/FOUR_FLOOR_SPEC.md` §§2–3; `docs/PROVENANCE_AND_ESTIMANDS.md`; `ROADMAP.md`; `splits/SPLIT_PROTOCOL.md` |
| **18** | `[BLOCKING]` | **Gate B Condition 2 restored + Option 2A replacement:** Withdrew post-hoc `N_eff ∈ [1,000, 2,000)` passing band (`N_eff >= 2,000` restored); recounted valid-outcome strict paralog-free MFASS (`N_dev = 638`, `50` exons, `N_eff = 161.2`, failing Gate B cond. 2); per O.J.R. decision, demoted MFASS to non-gating secondary and adopted **GTEx v8 4-Tissue SpliceMap** (`DEV N_eff = 6,403` `5'ss` / `7,716` `3'ss`, clearing `>= 2,000` even at `ICC = 0.10`); logged full change in `ROADMAP.md` Changelog & restored power falsifier. | `ROADMAP.md` §§2–3 & Changelog; `pilot/cp0a_habitat1_gtex_splicemap.py`; `results/cp0a_habitat1_gtex_splicemap.json`; `pilot/cp0a_habitat1_mfass.py`; `results/cp0a_habitat1_mfass.json`; `splits/SPLIT_PROTOCOL.md` |
| **19** | `[BLOCKING]` | **Ensembl BioMart paralog exclusion + HARPE exact Hamming `<= 3` + guard order:** Queried Ensembl BioMart GRCh38 for all `5,756` protein-coding genes on `chr1,3,5,7,9` (`1,792` strict paralog-free) + `705/705` MFASS exons (`141` strict paralog-free); replaced HARPE approximate seed clustering with **100% exact Hamming `<= 3`** via 4 disjoint pigeonhole blocks `[0:5],[5:10],[10:15],[15:19]` + vectorized 2-bit `uint64` XOR (`DEV`: `121,930` seqs, `118,555` clusters, `N_eff = 120,070.0`); moved `if seq not in cal_seqs: continue` strictly above `float(row[6/5])` in `read_cal_scores_only`; regenerated all **24/24** checksums (`sha256sum -c splits/SHA256SUMS.txt`: `24/24 OK`). | `pilot/cp0a_fetch_gtex_splicemap_paralogs.py`; `results/cp0a_splicemap_paralog_audit.json`; `pilot/cp0a_fetch_mfass_paralogs.py`; `results/cp0a_mfass_paralog_audit.json`; `pilot/cp0a_habitat3_harpe.py`; `results/cp0a_habitat3_harpe.json`; `splits/SHA256SUMS.txt` |
| **20** | `[WORDING]` | Committed `results/cp0a_downloads.json` (`23` files, `1,014.4 MiB`, `gse296340_files_on_disk_count: 0` derived programmatically from disk) + `results/cp0a_splicemap_downloads.json` (with `Content-Length` & `gzip` integrity checks); relabeled hard-coded flags as `declared_*`; fixed Gate B cond. 1 wording for Habitat #2; fixed `NULL_SUITES_SPEC.md` §1.4 exact binomials (`P(k>=34/500)=0.045`, false-kill `1.6%`/`1.7%`), closed `(0.058, 0.065]` gap (`pass <= 0.065`), and defined $\hat\lambda$; cleaned leftovers (`PROVENANCE_AND_ESTIMANDS.md:33`, `ROADMAP.md:5,92,97`, `README.md`, HARPE docstring). | `pilot/cp0a_inventory_downloads.py`; `results/cp0a_downloads.json`; `results/cp0a_splicemap_downloads.json`; `docs/NULL_SUITES_SPEC.md` §1.4; `ROADMAP.md`; `README.md`; `docs/PROVENANCE_AND_ESTIMANDS.md`; `docs/PROVENANCE_SOURCE_LEDGER.md` |

---

## 3. Factual Explanation of `22:49:59` & `22:54:39–40` File `atime`s (Steer 20)
1. **`22:49:59` (`~/code/WEFT/data/germline/1000g_30x_chr22.annotated.vcf.gz` only):** A one-off temporary helper (`pilot/cp0a_meta_check.py`, removed before commit `e2e102c`) opened the v1 `chr22` VCF solely to inspect `#` header lines (`if not line.startswith("#"): break`, stopping before data row 1) to verify the NYGC 1000G VCF release format; `chr18` and `chr20` were NOT opened by that script, and zero variant rows were parsed.
2. **`22:54:39–40` (all files under `~/code/WEFT/data/`):** Ran `grep -rn 'annotated.vcf.gz' /home/oliver/code/WEFT/` to locate the original NYGC 1000G download URL in v1 scripts, which swept `~/code/WEFT/data/` touching binary `.vcf.gz` `atime`s in ~1 s without decompressing or reading variant records. Going forward, searches inside `~/code/WEFT/` strictly exclude `data/`.

---

## 4. Changed vs. Untouched Files & Known Weaknesses
- **Changed (`e2e102c..9db2bff`):** `AUDIT_STATE.md`, `README.md`, `ROADMAP.md`, `docs/FOUR_FLOOR_SPEC.md`, `docs/NULL_SUITES_SPEC.md`, `docs/PROVENANCE_AND_ESTIMANDS.md`, `docs/PROVENANCE_SOURCE_LEDGER.md`, `splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`, `pilot/cp0a_{download_splicemap,fetch_gtex_splicemap_paralogs,fetch_mfass_paralogs,habitat1_gtex_splicemap,habitat1_mfass,habitat2_germline,habitat3_harpe,habitat5b_basu,inventory_downloads,secondary_procap_and_decoys,write_sha256sums}.py`, and `results/cp0a_{downloads,splicemap_downloads,splicemap_paralog_audit,habitat1_gtex_splicemap,habitat1_mfass,mfass_paralog_audit,habitat2_germline,habitat3_harpe,habitat5b_basu,secondary_procap_and_decoys,summary}.json`.
- **Untouched:** `AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/DEV_INSIGHTS.md`, `docs/META_PLAN.md`, `~/code/WEFT` (`v1.0.0`), `~/code/weft-phase`, and all `VAULT_FINAL` data/outcomes (sealed).
- **Known Weaknesses / Open Risks:**
  1. On Habitat #1 GTEx v8 SpliceMap, `Pangolin` was trained on continuous multi-tissue SSU (`chr2,4,6...`) while `SpliceAI-10k` was trained on binary GENCODE (`chr2,4,6...`); both are strictly held out on non-paralog `chr1,3,5,7,9`, and `Pangolin`'s single-model 4-Floor card tests an in-estimand continuous-SSU model while the training-target difference is explicitly documented for paired `dd` contrasts.
  2. On raw `Baymer` residuals (`CAL chr16`) before Floors 1A/2, `100-kb` block-local adjacent-block score correlation has median `0.071` (`max_abs = 0.579`, driven by real outer-flank signal × block-size variation); empirical FWER of `100-kb` blocks + block-local centering under real `chr16` spatial dependence must prove itself directly in `CP0b` Null Suites 3 & 4.
  3. Two throttled ENCODE K562 PRO-cap Rep 2 bigWigs (`ENCFF580QEK.bigWig`, `ENCFF328OOU.bigWig`, 33.8 MB total, `200 OK` in `cp0a_live_access_probe.json`) remain to be fetched at `CP0b` start for Suite 2.

---

## 5. Copy-Paste Prompt for Claude Fable (Pass 4 Verification)
```text
Read /home/oliver/code/weft-audit/CLAUDE.md, AUDIT_STATE.md, and docs/audit/HANDOFF_CP0A_R2.md at commit 9db2bff.
Perform Pass 4 (targeted read-only verification of Pass 3 Steers 16–20 + O.J.R. Option 2A Habitat #1 replacement) verifying:
(1) Suite 2 & Suite 7a coarse 10-Mb flip units (29 & 24 units) + Suite 3 compressed accessible-site shift & centering (Steer 16),
(2) Habitat #2 single 100-kb block unit (353 DEV blocks) + block-local centering + exact site×allele DEFF/W_eff (Steer 17),
(3) Habitat #1 GTEx v8 4-Tissue SpliceMap Primary (1,792 strict paralog-free genes, DEV N_eff=6.4k/7.7k, MFASS demoted), HARPE exact Hamming<=3 + guard order, 24/24 SHA256SUMS, and Steer 20 items; append Pass 4 to docs/audit/AUDIT_LOG.md with verdict on clearing CP0a -> CP0b.
```
