#!/usr/bin/env python3
"""CP0a Habitat #1 (MFASS): Deterministic SHA256 split manifests + CAL-only outcome/ICC/MDE_80%.

Strict guards enforced:
1. First-line VAULT_FINAL exclusion guard inside every parser loop (chr9 sealed; manifest holds IDs/coords only, NEVER outcomes).
2. Steer 15 DEV-outcome guard: DEV (chr3, chr5) reads ONLY counts, exon block structure, and coordinates -- NEVER dpsi outcomes.
3. All outcome distributions, variance, replicate SE, and exon ICC are computed strictly on CAL (chr1).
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
MANIFEST_DIR = Path("/home/oliver/code/weft-audit/splits/manifests/habitat1_mfass")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_habitat1_mfass.json")

MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

# Authoritative Habitat #1 chromosome split (splits/SPLIT_PROTOCOL.md)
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
    """One-way random-effects ANOVA ICC(1) on CAL exons (unequal group sizes)."""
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


def main():
    split_rows = {s: [] for s in ("CAL", "DEV", "VAL_DEV", "VAULT_FINAL")}
    excluded_insample = 0
    excluded_non_mutant = 0
    excluded_missing_coord = 0
    dev_exon_counts = Counter()
    dev_label_counts = Counter()
    cal_exon_counts = Counter()

    # Pass 1: Build deterministic ID/coordinate/block manifests ONLY (ZERO outcome inspection for DEV/VAL_DEV/VAULT_FINAL)
    with RAW_MFASS.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            chrom = row["chr"].strip()
            # FIRST STATEMENT IN PARSER LOOP: VAULT_FINAL guard
            if chrom in VAULT_CHROMS:
                if row["category"].strip() == "mutant" and row["snp_position_hg38_1based"].strip() not in ("", "NA"):
                    split_rows["VAULT_FINAL"].append((
                        row["id"].strip(),
                        chrom,
                        row["snp_position_hg38_1based"].strip(),
                        row["strand"].strip(),
                        row["ref_allele"].strip(),
                        row["alt_allele"].strip(),
                        row["ensembl_id"].strip(),
                        row["label"].strip(),
                    ))
                continue

            if chrom not in SPLIT_MAP:
                excluded_insample += 1
                continue
            if row["category"].strip() != "mutant":
                excluded_non_mutant += 1
                continue
            pos = row["snp_position_hg38_1based"].strip()
            if pos in ("", "NA"):
                excluded_missing_coord += 1
                continue

            sp = SPLIT_MAP[chrom]
            rec = (
                row["id"].strip(),
                chrom,
                pos,
                row["strand"].strip(),
                row["ref_allele"].strip(),
                row["alt_allele"].strip(),
                row["ensembl_id"].strip(),
                row["label"].strip(),
            )
            split_rows[sp].append(rec)
            if sp == "DEV":
                dev_exon_counts[rec[6]] += 1
                dev_label_counts[rec[7]] += 1
            elif sp == "CAL":
                cal_exon_counts[rec[6]] += 1

    # Write sorted manifests and compute SHA256
    manifest_info = {}
    for sp, rows in split_rows.items():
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

    # Pass 2: CAL-ONLY outcome distribution, replicate SE, and exon ICC (Steer 15 guard!)
    cal_dpsi = []
    cal_se = []
    cal_by_exon = defaultdict(list)
    cal_missing_dpsi = 0
    with RAW_MFASS.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            chrom = row["chr"].strip()
            # FIRST STATEMENT: Strict CAL-only guard (excludes VAULT_FINAL, VAL_DEV, DEV, and in-sample chroms)
            if chrom != "chr1":
                continue
            if row["category"].strip() != "mutant" or row["snp_position_hg38_1based"].strip() in ("", "NA"):
                continue
            v2 = row["v2_dpsi"].strip()
            if v2 in ("", "NA"):
                cal_missing_dpsi += 1
                continue
            val = float(v2)
            cal_dpsi.append(val)
            cal_by_exon[row["ensembl_id"].strip()].append(val)
            r1, r2 = row["v2_dpsi_R1"].strip(), row["v2_dpsi_R2"].strip()
            if r1 not in ("", "NA") and r2 not in ("", "NA"):
                cal_se.append(abs(float(r1) - float(r2)) / math.sqrt(2.0))

    cal_arr = np.asarray(cal_dpsi, dtype=float)
    se_arr = np.asarray(cal_se, dtype=float)
    icc_cal = one_way_icc(cal_by_exon)
    sigma_cal = float(np.std(cal_arr, ddof=1))
    n_dev = manifest_info["DEV"]["n_variants"]
    m_eff_dev = manifest_info["DEV"]["m_eff_block_size"]
    deff_dev = 1.0 + max(0.0, m_eff_dev - 1.0) * icc_cal
    n_eff_dev = n_dev / deff_dev

    # Analytical MDE_80% on DEV using CAL variance and CAL ICC (Steer 15 compliant!)
    # For standardized Gaussian cell (per-base frequency p ~ 0.25, pair ~ 0.0625),
    # standardized effect delta = beta / sigma; link-scale MDE = sigma * sqrt(lambda_80 / (N_eff * p_min))
    mde_table = {}
    for label, M, df, p_min in [
        ("floor2_order1_L41", 41, 3, 0.25),
        ("floor3_order2_full_L41", 820, 9, 0.0625),
        ("floor3_order2_targeted_L15", 105, 9, 0.0625),
    ]:
        alpha_eff = 1.0 - (1.0 - 0.05) ** (1.0 / M)
        crit = float(chi2.isf(alpha_eff, df))
        lam80 = solve_ncp_80(df, crit)
        mde_std = math.sqrt(lam80 / max(n_eff_dev * p_min, 1.0))
        mde_dpsi = sigma_cal * mde_std
        # Equivalent marginal delta-R^2 detectable by one cell = lam80 / N_eff
        mde_dr2 = lam80 / max(n_eff_dev, 1.0)
        mde_table[label] = {
            "M_tests": M,
            "df": df,
            "sidak_crit_chi2": round(crit, 3),
            "ncp_80": round(lam80, 3),
            "mde_80_std_units": round(mde_std, 4),
            "mde_80_dpsi_units": round(mde_dpsi, 4),
            "mde_80_cell_delta_r2": round(mde_dr2, 5),
        }

    result = {
        "habitat": "#1 RNA Splicing (MFASS Primary)",
        "raw_source": str(RAW_MFASS),
        "dev_outcomes_inspected": False,
        "vault_outcomes_inspected": False,
        "filter_counts": {
            "excluded_insample_chroms": excluded_insample,
            "excluded_non_mutant": excluded_non_mutant,
            "excluded_missing_hg38_coord": excluded_missing_coord,
        },
        "manifests": manifest_info,
        "dev_region_label_counts": dict(dev_label_counts),
        "cal_outcome_diagnostics_chr1_only": {
            "n_valid_dpsi": len(cal_arr),
            "n_missing_dpsi": cal_missing_dpsi,
            "mean_dpsi": round(float(cal_arr.mean()), 5),
            "std_dpsi": round(sigma_cal, 5),
            "quantiles": {
                q: round(float(np.quantile(cal_arr, float(q))), 5)
                for q in ("0.01", "0.05", "0.10", "0.25", "0.50", "0.75", "0.90", "0.95", "0.99")
            },
            "frac_abs_dpsi_lt_0_05": round(float(np.mean(np.abs(cal_arr) < 0.05)), 4),
            "frac_abs_dpsi_ge_0_20": round(float(np.mean(np.abs(cal_arr) >= 0.20)), 4),
            "frac_abs_dpsi_ge_0_50": round(float(np.mean(np.abs(cal_arr) >= 0.50)), 4),
            "median_replicate_se": round(float(np.median(se_arr)), 5) if len(se_arr) else None,
            "exon_icc_cal": round(icc_cal, 5),
        },
        "dev_power_projection": {
            "n_dev_raw": n_dev,
            "n_exons_dev": manifest_info["DEV"]["n_exons"],
            "m_eff_dev": m_eff_dev,
            "deff_from_cal_icc": round(deff_dev, 4),
            "n_eff_dev": round(n_eff_dev, 1),
            "clears_n_dev_2000_raw": n_dev >= 2000,
            "clears_n_eff_2000": n_eff_dev >= 2000,
            "mde_80_table": mde_table,
        },
    }

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
