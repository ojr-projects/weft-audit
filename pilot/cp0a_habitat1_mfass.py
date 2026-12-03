#!/usr/bin/env python3
"""CP0a Habitat #1 (MFASS): Deterministic SHA256 split manifests with Ensembl BioMart paralog exclusion
and valid-outcome availability recount (Steers 18 & 19) + CAL-only outcome/ICC/MDE_80%.

Strict guards enforced:
1. First-line VAULT_FINAL exclusion guard inside every parser loop (chr9 sealed; Pass 1 checks ONLY boolean presence
   `v2_dpsi not in ('', 'NA')` on every split including VAULT_FINAL so manifests contain valid-outcome rows only, and
   NEVER parses or inspects any numeric `v2_dpsi` value on DEV, VAL_DEV, or VAULT_FINAL; manifests hold IDs/coords only).
2. Steer 15 & 18 DEV-outcome guard: on DEV (chr3, chr5), reads ONLY boolean availability (v2_dpsi not in ('', 'NA')),
   counts, exon block structure, and coordinates -- NEVER parses or inspects numeric v2_dpsi values!
3. Ensembl release 116 BioMart paralog exclusion (Steers 19 & 22): excludes all exons whose overlapping GRCh38 gene has any Ensembl
   human paralog on a SpliceAI/Pangolin training chromosome (chr2,4,6,8,10-22,X,Y), matching Jaganathan 2019 & Zeng 2022.
   Also reports unfiltered-paralog valid-outcome counts for full transparency (Steer 18).
4. ZERO estimator or null-suite code.
"""
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2, ncx2

RAW_MFASS = Path("/home/oliver/code/weft-audit/data/raw/mfass/snv_data_clean.txt")
PARALOG_TSV = Path("/home/oliver/code/weft-audit/data/raw/mfass/ensembl_paralogs_chr13579.tsv")
MANIFEST_DIR = Path("/home/oliver/code/weft-audit/splits/manifests/habitat1_mfass")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_habitat1_mfass.json")

MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

SPLIT_MAP = {
    "chr1": "CAL",
    "chr3": "DEV",
    "chr5": "DEV",
    "chr7": "VAL_DEV",
    "chr9": "VAULT_FINAL",
}
VAULT_CHROMS = {"chr9"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def solve_ncp_80(df: int, crit: float) -> float:
    lo, hi = 0.0, max(50.0, crit * 3.0)
    while ncx2.sf(crit, df, hi) < 0.80:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if ncx2.sf(crit, df, mid) < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def one_way_icc(groups: dict) -> float:
    vals_list = [np.asarray(v, dtype=float) for v in groups.values() if len(v) > 0]
    k = len(vals_list)
    N = sum(len(v) for v in vals_list)
    if k < 2 or N <= k:
        return 0.0
    grand_mean = sum(v.sum() for v in vals_list) / N
    ss_between = sum(len(v) * (v.mean() - grand_mean) ** 2 for v in vals_list)
    ss_within = sum(((v - v.mean()) ** 2).sum() for v in vals_list)
    ms_between = ss_between / (k - 1)
    ms_within = ss_within / (N - k)
    n0 = (N - sum(len(v) ** 2 for v in vals_list) / N) / (k - 1)
    denom = ms_between + (n0 - 1.0) * ms_within
    if denom <= 0:
        return 0.0
    return float(max(0.0, (ms_between - ms_within) / denom))


def load_paralog_flags():
    has_train_paralog = {}
    max_train_pid = {}
    with PARALOG_TSV.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            eid = row["exon_id"].strip()
            has_train_paralog[eid] = (row["has_any_train_paralog"].strip() == "1")
            max_train_pid[eid] = float(row["max_train_paralog_perc_id"])
    return has_train_paralog, max_train_pid


def main():
    has_train_paralog, max_train_pid = load_paralog_flags()

    # Track BOTH strict Ensembl BioMart paralog-free (protocol rule) AND unfiltered valid-outcome counts
    strict_rows = {s: [] for s in ("CAL", "DEV", "VAL_DEV", "VAULT_FINAL")}
    unfiltered_valid_counts = Counter()
    unfiltered_valid_dev_exons = Counter()
    paralog_ge80_valid_dev_exons = Counter()
    paralog_ge80_valid_counts = Counter()
    missing_outcome_counts = Counter()
    excluded_insample = 0
    excluded_paralog = 0

    with RAW_MFASS.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            chrom = row["chr"].strip()
            # FIRST STATEMENT IN PARSER LOOP: VAULT_FINAL guard
            if chrom in VAULT_CHROMS:
                if row["category"].strip() != "mutant":
                    continue
                pos = row["snp_position_hg38_1based"].strip()
                if pos in ("", "NA"):
                    continue
                eid = row["ensembl_id"].strip()
                # Check ONLY boolean presence of v2_dpsi (NEVER parse numeric value!)
                has_val = row["v2_dpsi"].strip() not in ("", "NA")
                if not has_val:
                    missing_outcome_counts["VAULT_FINAL"] += 1
                    continue
                unfiltered_valid_counts["VAULT_FINAL"] += 1
                if max_train_pid.get(eid, 100.0) < 80.0:
                    paralog_ge80_valid_counts["VAULT_FINAL"] += 1
                if has_train_paralog.get(eid, True):
                    excluded_paralog += 1
                    continue
                strict_rows["VAULT_FINAL"].append((
                    row["id"].strip(), chrom, pos, row["strand"].strip(),
                    row["ref_allele"].strip(), row["alt_allele"].strip(), eid, row["label"].strip()
                ))
                continue

            if chrom not in SPLIT_MAP:
                excluded_insample += 1
                continue
            if row["category"].strip() != "mutant":
                continue
            pos = row["snp_position_hg38_1based"].strip()
            if pos in ("", "NA"):
                continue
            sp = SPLIT_MAP[chrom]
            eid = row["ensembl_id"].strip()
            # Boolean availability flag ONLY (NEVER parse numeric v2_dpsi here!)
            has_val = row["v2_dpsi"].strip() not in ("", "NA")
            if not has_val:
                missing_outcome_counts[sp] += 1
                continue

            unfiltered_valid_counts[sp] += 1
            if sp == "DEV":
                unfiltered_valid_dev_exons[eid] += 1
            if max_train_pid.get(eid, 100.0) < 80.0:
                paralog_ge80_valid_counts[sp] += 1
                if sp == "DEV":
                    paralog_ge80_valid_dev_exons[eid] += 1

            if has_train_paralog.get(eid, True):
                excluded_paralog += 1
                continue

            strict_rows[sp].append((
                row["id"].strip(), chrom, pos, row["strand"].strip(),
                row["ref_allele"].strip(), row["alt_allele"].strip(), eid, row["label"].strip()
            ))

    # Write strict Ensembl paralog-free + valid-outcome manifests
    manifest_info = {}
    for sp, rows in strict_rows.items():
        rows.sort(key=lambda r: (r[1], int(r[2]), r[0]))
        out_path = MANIFEST_DIR / f"mfass_{sp.lower()}.tsv"
        with out_path.open("w", encoding="utf-8", newline="\n") as out:
            out.write("id\tchr\tpos_hg38_1based\tstrand\tref\talt\texon_id\tregion_label\n")
            for r in rows:
                out.write("\t".join(r) + "\n")
        exons = Counter(r[6] for r in rows)
        sizes = np.array(list(exons.values()), dtype=float)
        m_eff = float((sizes ** 2).sum() / sizes.sum()) if len(sizes) else 0.0
        manifest_info[sp] = {
            "path": str(out_path),
            "n_variants": len(rows),
            "n_exons": len(exons),
            "mean_variants_per_exon": round(float(sizes.mean()), 2) if len(sizes) else 0.0,
            "m_eff_block_size": round(m_eff, 2),
            "max_exon_size": int(sizes.max()) if len(sizes) else 0,
            "sha256": sha256_file(out_path),
        }

    # Pass 2: CAL-ONLY outcome distribution & exon ICC (strictly chr1)
    cal_strict_vals = []
    cal_strict_by_exon = defaultdict(list)
    cal_all_by_exon = defaultdict(list)
    cal_all_vals = []
    with RAW_MFASS.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strict CAL-only guard (excludes VAULT_FINAL, VAL_DEV, DEV)
            if chrom != "chr1":
                continue
            if row["category"].strip() != "mutant" or row["snp_position_hg38_1based"].strip() in ("", "NA"):
                continue
            v2 = row["v2_dpsi"].strip()
            if v2 in ("", "NA"):
                continue
            val = float(v2)
            eid = row["ensembl_id"].strip()
            cal_all_vals.append(val)
            cal_all_by_exon[eid].append(val)
            if not has_train_paralog.get(eid, True):
                cal_strict_vals.append(val)
                cal_strict_by_exon[eid].append(val)

    icc_cal_strict = one_way_icc(cal_strict_by_exon)
    icc_cal_all = one_way_icc(cal_all_by_exon)
    sigma_cal_strict = float(np.std(cal_strict_vals, ddof=1)) if len(cal_strict_vals) > 1 else 0.0
    sigma_cal_all = float(np.std(cal_all_vals, ddof=1))

    def power_summary(n_dev, exon_counter, icc_val, sigma_val):
        sizes = np.array(list(exon_counter.values()), dtype=float)
        m_eff = float((sizes ** 2).sum() / sizes.sum()) if len(sizes) else 0.0
        deff = 1.0 + max(0.0, m_eff - 1.0) * icc_val
        n_eff = n_dev / deff if deff > 0 else 0.0
        alpha_eff = 1.0 - (1.0 - 0.05) ** (1.0 / 41)
        crit = float(chi2.isf(alpha_eff, 3))
        lam80 = solve_ncp_80(3, crit)
        mde_std = math.sqrt(lam80 / max(n_eff * 0.25, 1.0))
        return {
            "n_dev_valid_outcome": int(n_dev),
            "n_exons_dev": int(len(exon_counter)),
            "m_eff_dev": round(m_eff, 2),
            "cal_icc_used": round(icc_val, 5),
            "deff": round(deff, 4),
            "n_eff_dev": round(n_eff, 1),
            "clears_2000": n_eff >= 2000.0,
            "clears_1000": n_eff >= 1000.0,
            "floor2_order1_L41_mde_std": round(mde_std, 4),
            "floor2_order1_L41_mde_dpsi": round(sigma_val * mde_std, 4),
            "floor2_order1_L41_cell_delta_r2": round(lam80 / max(n_eff, 1.0), 5),
        }

    strict_dev_exons = Counter(r[6] for r in strict_rows["DEV"])
    result = {
        "habitat": "#1 RNA Splicing (MFASS — Strict Ensembl BioMart Paralog-Free + Valid-Outcome Recount)",
        "raw_source": str(RAW_MFASS),
        "paralog_source": str(PARALOG_TSV),
        "declared_dev_numeric_outcomes_not_read": True,
        "declared_vault_numeric_outcomes_not_read": True,
        "filter_counts": {
            "excluded_insample_chroms": excluded_insample,
            "excluded_missing_v2_dpsi_by_split": dict(missing_outcome_counts),
            "excluded_ensembl_train_paralog_variants_valid_outcome": excluded_paralog,
        },
        "manifests_strict_ensembl_paralog_free": manifest_info,
        "power_scenarios_valid_outcome_only": {
            "strict_ensembl_any_train_paralog_excluded": power_summary(
                manifest_info["DEV"]["n_variants"], strict_dev_exons, icc_cal_strict, sigma_cal_strict
            ),
            "train_paralog_ge80pct_excluded": power_summary(
                paralog_ge80_valid_counts["DEV"], paralog_ge80_valid_dev_exons, icc_cal_all, sigma_cal_all
            ),
            "no_paralog_filter_valid_outcome_only": power_summary(
                unfiltered_valid_counts["DEV"], unfiltered_valid_dev_exons, icc_cal_all, sigma_cal_all
            ),
        },
        "cal_strict_diagnostics_chr1_only": {
            "n_valid_dpsi": len(cal_strict_vals),
            "mean_dpsi": round(float(np.mean(cal_strict_vals)), 5) if cal_strict_vals else None,
            "std_dpsi": round(sigma_cal_strict, 5),
            "frac_abs_dpsi_lt_0_05": round(float(np.mean(np.abs(cal_strict_vals) < 0.05)), 4) if cal_strict_vals else None,
            "exon_icc_cal": round(icc_cal_strict, 5),
        },
        "cal_all_chr1_diagnostics": {
            "n_valid_dpsi": len(cal_all_vals),
            "std_dpsi": round(sigma_cal_all, 5),
            "frac_abs_dpsi_lt_0_05": round(float(np.mean(np.abs(cal_all_vals) < 0.05)), 4),
            "frac_abs_dpsi_ge_0_20": round(float(np.mean(np.abs(cal_all_vals) >= 0.20)), 4),
            "exon_icc_cal": round(icc_cal_all, 5),
        },
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
