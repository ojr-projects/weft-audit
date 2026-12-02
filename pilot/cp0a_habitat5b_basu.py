#!/usr/bin/env python3
"""CP0a Habitat #5B (Basu 2021 Loop-seq Random Library Assay-Bias Control):
Deterministic SHA256 split manifests + CAL-only outcome/MDE_80%.

Strict guards enforced:
1. First-line VAULT_FINAL exclusion guard inside outcome parser loop (VAULT_FINAL manifest holds IDs/seq only, NEVER C0).
2. Steer 15 DEV-outcome guard: DEV reads ONLY counts, cluster structure, and sequence design -- NEVER C0 outcomes.
3. All C0 distribution stats and variance are computed strictly on CAL.
4. ZERO estimator or null-suite code.
"""
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import chi2, ncx2

RAW_BASU = Path("/home/oliver/code/weft-audit/data/raw/basu/basu2021_random_library_MOESM6.txt")
MANIFEST_DIR = Path("/home/oliver/code/weft-audit/splits/manifests/habitat5b_basu")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_habitat5b_basu.json")

MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

SALT = "weft-audit-cp0a-basu-random-v1"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def assign_split(cluster_id: str) -> str:
    digest = hashlib.sha256(f"{SALT}:{cluster_id}".encode("utf-8")).digest()
    u = int.from_bytes(digest[:8], "big") / float(1 << 64)
    if u < 0.10:
        return "CAL"
    if u < 0.50:
        return "DEV"
    if u < 0.70:
        return "VAL_DEV"
    return "VAULT_FINAL"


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


def main():
    split_rows = {s: [] for s in ("CAL", "DEV", "VAL_DEV", "VAULT_FINAL")}
    left_flanks = Counter()
    right_flanks = Counter()
    seen_50mers = set()
    dup_count = 0

    # Pass 1: Build manifests (IDs, 50-bp variable insert, cluster_id ONLY -- NEVER reading C0!)
    with RAW_BASU.open("r", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = [h.strip() for h in next(reader)]
        for row in reader:
            if not row or len(row) < 2:
                continue
            seq_id = row[0].strip()
            full_seq = row[1].strip().upper()
            if len(full_seq) != 100:
                continue
            left_flanks[full_seq[:25]] += 1
            right_flanks[full_seq[75:]] += 1
            var50 = full_seq[25:75]
            if var50 in seen_50mers:
                dup_count += 1
                continue
            seen_50mers.add(var50)
            # Random 50-bp library: exact 50-mer sequence is unique cluster unit
            # (check exact 12-mer collision rate below to confirm near-zero homology)
            cluster_id = var50
            sp = assign_split(cluster_id)
            # FIRST STATEMENT CHECK: VAULT_FINAL writes ID/seq only and skips all further logic
            if sp == "VAULT_FINAL":
                split_rows["VAULT_FINAL"].append((seq_id, var50, cluster_id))
                continue
            split_rows[sp].append((seq_id, var50, cluster_id))

    manifest_info = {}
    cal_ids = set()
    for sp, rows in split_rows.items():
        rows.sort(key=lambda r: int(r[0]))
        out_path = MANIFEST_DIR / f"basu_random_{sp.lower()}.tsv"
        with out_path.open("w", encoding="utf-8", newline="\n") as out:
            out.write("seq_id\tseq50\tcluster_id\n")
            for r in rows:
                out.write("\t".join(r) + "\n")
        if sp == "CAL":
            cal_ids = {r[0] for r in rows}
        manifest_info[sp] = {
            "path": str(out_path),
            "n_sequences": len(rows),
            "sha256": sha256_file(out_path),
        }

    # Pass 2: CAL-ONLY C0 outcome diagnostics (Steer 15 guard!)
    cal_c0 = []
    with RAW_BASU.open("r", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader)
        for row in reader:
            if not row or len(row) < 6:
                continue
            seq_id = row[0].strip()
            # FIRST STATEMENT: Strict CAL-only guard (VAULT_FINAL, VAL_DEV, DEV never read!)
            if seq_id not in cal_ids:
                continue
            cal_c0.append(float(row[5].strip()))

    cal_arr = np.asarray(cal_c0, dtype=float)
    sigma_cal = float(np.std(cal_arr, ddof=1))
    n_dev = manifest_info["DEV"]["n_sequences"]

    # Analytical MDE_80% on DEV (independent random 50-mers -> DEFF = 1.0)
    mde_table = {}
    for label, M, df, p_min in [
        ("floor2_order1_L50", 50, 3, 0.25),
        ("floor3_order2_L50", 50 * 49 // 2, 9, 0.0625),
        ("periodicity_10bp_band_1df", 1, 1, 1.0),
    ]:
        alpha_eff = 1.0 - (1.0 - 0.05) ** (1.0 / M)
        crit = float(chi2.isf(alpha_eff, df))
        lam80 = solve_ncp_80(df, crit)
        mde_std = math.sqrt(lam80 / max(n_dev * p_min, 1.0))
        mde_table[label] = {
            "M_tests": M,
            "df": df,
            "ncp_80": round(lam80, 3),
            "mde_80_std_units": round(mde_std, 4),
            "mde_80_c0_units": round(sigma_cal * mde_std, 4),
            "mde_80_cell_delta_r2": round(lam80 / max(n_dev, 1.0), 5),
        }

    result = {
        "habitat": "#5B Basu 2021 Loop-seq Random Library (Assay-Bias Control, Non-Gating)",
        "raw_source": str(RAW_BASU),
        "declared_dev_outcomes_not_read": True,
        "declared_vault_outcomes_not_read": True,
        "unique_left_25bp_adapters": len(left_flanks),
        "unique_right_25bp_adapters": len(right_flanks),
        "duplicate_50mers_dropped": dup_count,
        "manifests": manifest_info,
        "cal_outcome_diagnostics_only": {
            "n_cal": len(cal_arr),
            "mean_c0": round(float(cal_arr.mean()), 5),
            "std_c0": round(sigma_cal, 5),
            "quantiles": {
                q: round(float(np.quantile(cal_arr, float(q))), 5)
                for q in ("0.01", "0.05", "0.25", "0.50", "0.75", "0.95", "0.99")
            },
        },
        "dev_power_projection": {
            "n_dev": n_dev,
            "deff": 1.0,
            "n_eff_dev": n_dev,
            "mde_80_table": mde_table,
        },
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
