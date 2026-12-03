#!/usr/bin/env python3
"""Steer 29 Verification — Nested-CV Sparse Residual Booster Null Check WITH Leaky Full-Data-Screen Oracle.

Runs R = 50 null replicates (matching docs/NULL_SUITES_SPEC.md §4) on:
  1. Real HARPE DPR CAL (Gaussian, N = 4,000, contiguous seq_cluster blocks) -> delta_R2
  2. Real ENCODE K562 PRO-cap CAL (chr10 ONLY, NB with CAL alpha_hat, contiguous 1-Mb blocks) -> delta_LL_bits

On the EXACT same R = 50 null replicates, runs BOTH:
  - True In-Fold Nested-CV Booster (nested_cv_sparse_booster with contiguous-block CV folds)
  - Leaky Broken Oracle (screens features ONCE on all N rows before 5-fold CV, mimicking full-DEV selection leak!)

Pre-registered Pass Criterion (Steer 29):
  - In-fold selector MUST satisfy: mean_delta_infold <= 0.0 (zero optimistic bias!)
  - Leaky full-data-screen oracle MUST FAIL (exhibit positive optimistic bias):
      mean_delta_leaky > 0.0 AND (mean_delta_leaky - mean_delta_infold) > 0.0
      AND paired t-statistic(delta_leaky - delta_infold) >= 3.0!
"""
import csv
import gzip
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))

from weft_audit import encode_seqs, nested_cv_sparse_booster, order1_design
from weft_audit.booster_and_power import _default_infold_cluster_screen

HG38_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
OUT_JSON = ROOT / "results/cp1_steer29_booster_null_oracle.json"


def tuple_seed(*parts) -> int:
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little") % (2 ** 31 - 1)


def load_chr10() -> str:
    buf = []
    in_c = False
    with gzip.open(HG38_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if in_c:
                    break
                in_c = (line[1:].split()[0] == "chr10")
            elif in_c:
                buf.append(line.strip().upper())
    return "".join(buf)


def load_harpe_cal():
    seqs, cls, cal_set = [], [], set()
    with (ROOT / "splits/manifests/habitat3_harpe/harpe_dpr_cell_cal.tsv").open("r", encoding="ascii") as f:
        next(f)
        for line in f:
            sq, cid = line.strip().split("\t")
            seqs.append(sq)
            cls.append(cid)
            cal_set.add(sq)

    def read_sc(p):
        d = {}
        with gzip.open(p, "rt", encoding="utf-8") as f:
            next(f)
            for line in f:
                row = line.split()
                sq = (row[1] if len(row) == 7 else row[0]).strip('"').upper()
                # FIRST STATEMENT: strict CAL-only guard
                if sq not in cal_set:
                    continue
                d[sq] = float(row[6] if len(row) == 7 else row[5])
        return d

    s1 = read_sc(ROOT / "data/raw/harpe/GSM4144994_DPR_cell_rep1.txt.gz")
    s2 = read_sc(ROOT / "data/raw/harpe/GSM4144995_DPR_cell_rep2.txt.gz")
    y = np.array([0.5 * (math.log2(s1[s] + 1.0) + math.log2(s2[s] + 1.0)) for s in seqs], dtype=np.float64)
    return encode_seqs(seqs), y, np.array(cls)


def load_procap_cal_chr10(chr10_seq: str):
    import pyBigWig
    bw_p = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF994CSC.bigWig"))
    bw_m = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF253HUA.bigWig"))
    rows = []
    with (ROOT / "splits/manifests/habitat3_procap_secondary/procap_k562_cal.tsv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strict CAL chr10 ONLY (excludes VAULT_FINAL chr9 & DEV chr8)
            if chrom != "chr10":
                continue
            s, e = int(row["start"]), int(row["end"])
            mid = (s + e) // 2
            w21 = chr10_seq[mid - 10 : mid + 11]
            if len(w21) != 21 or not (set(w21) <= {"A", "C", "G", "T"}):
                continue
            c1 = abs(bw_p.stats(chrom, s, e, type="sum")[0] or 0.0) + abs(bw_m.stats(chrom, s, e, type="sum")[0] or 0.0)
            rows.append((w21, c1, mid // 1_000_000))
    bw_p.close()
    bw_m.close()
    X = order1_design(encode_seqs([r[0] for r in rows]))
    y = np.array([r[1] for r in rows], dtype=np.float64)
    blk = np.array([r[2] for r in rows], dtype=np.int32)
    return X, y, blk


def _eval_arm(name, X, y_pool, blk, eta_base, family, sigma2, alpha_nb, R, seed_tag, alpha_screen=0.20):
    rng = np.random.default_rng(tuple_seed(seed_tag, name))
    d_infold, d_leaky = [], []
    n_sel_infold, n_sel_leaky = [], []
    for r in range(R):
        yp = rng.permutation(y_pool)
        sig_r = float(np.var(yp, ddof=1)) if family == "gaussian" else sigma2
        # 1. True In-Fold Nested-CV Booster (zero selection leakage)
        res_in = nested_cv_sparse_booster(
            X, yp, eta_base, blk, family=family, n_folds=5,
            sigma2=sig_r, alpha_nb=alpha_nb, alpha_screen=alpha_screen,
        )
        d_infold.append(res_in["delta"])
        n_sel_infold.append(float(np.mean(res_in["n_selected_per_fold"])))

        # 2. Leaky Broken Oracle: screen ONCE on ALL N rows before 5-fold CV!
        full_mask = _default_infold_cluster_screen(
            X, yp, eta_base, blk, family=family, sigma2=sig_r, alpha_nb=alpha_nb,
            se_tr=None, alpha_screen=alpha_screen,
        )
        res_lk = nested_cv_sparse_booster(
            X, yp, eta_base, blk, family=family, n_folds=5,
            sigma2=sig_r, alpha_nb=alpha_nb,
            selector_fn=lambda _X, _y, _e, _b, m=full_mask: m,
        )
        d_leaky.append(res_lk["delta"])
        n_sel_leaky.append(int(np.sum(full_mask)))

    arr_in = np.array(d_infold, dtype=np.float64)
    arr_lk = np.array(d_leaky, dtype=np.float64)
    diff = arr_lk - arr_in
    mean_in = float(arr_in.mean())
    mean_lk = float(arr_lk.mean())
    se_diff = float(diff.std(ddof=1) / math.sqrt(R))
    t_paired = float(diff.mean() / max(se_diff, 1e-12))

    infold_pass = bool(mean_in <= 0.0)
    oracle_failed = bool(mean_lk > 0.0 and (mean_lk - mean_in) > 0.0 and t_paired >= 3.0)
    return {
        "arm": name,
        "family": family,
        "metric": "delta_R2" if family == "gaussian" else "delta_LL_bits",
        "R": R,
        "alpha_screen": alpha_screen,
        "infold_mean_delta": round(mean_in, 6),
        "infold_frac_positive": round(float(np.mean(arr_in > 0.0)), 4),
        "infold_mean_n_selected": round(float(np.mean(n_sel_infold)), 3),
        "leaky_oracle_mean_delta": round(mean_lk, 6),
        "leaky_oracle_frac_positive": round(float(np.mean(arr_lk > 0.0)), 4),
        "leaky_oracle_mean_n_selected": round(float(np.mean(n_sel_leaky)), 3),
        "paired_t_leaky_minus_infold": round(t_paired, 3),
        "infold_pass": infold_pass,
        "leaky_oracle_failed_as_required": oracle_failed,
        "arm_pass": bool(infold_pass and oracle_failed),
    }


def main():
    t0 = time.time()
    seed_tag = "weft-audit-steer29-booster-v1"
    R = 50

    X_h, y_h, cl_h = load_harpe_cal()
    rng_sub = np.random.default_rng(tuple_seed(seed_tag, "harpe_sub"))
    sub = rng_sub.choice(len(y_h), size=4000, replace=False)
    X_h_sub = order1_design(X_h[sub, :12])
    y_h_sub = y_h[sub]
    cl_h_sub = cl_h[sub]
    eta_h = np.full(len(y_h_sub), float(y_h_sub.mean()), dtype=np.float64)
    arm_g = _eval_arm("gaussian_harpe_cal", X_h_sub, y_h_sub, cl_h_sub, eta_h, "gaussian", 1.0, 0.0, R, seed_tag, alpha_screen=0.20)
    print(f"  [Steer 29 Gauss] infold={arm_g['infold_mean_delta']:+.6f}, leaky_oracle={arm_g['leaky_oracle_mean_delta']:+.6f} (t={arm_g['paired_t_leaky_minus_infold']:.2f}) -> {'PASS' if arm_g['arm_pass'] else 'FAIL'}", flush=True)

    chr10 = load_chr10()
    X_nb, y_nb, blk_nb = load_procap_cal_chr10(chr10)
    mu0 = max(float(y_nb.mean()), 1.0)
    alpha_nb = max(0.05, float((np.var(y_nb) - mu0) / (mu0 ** 2)))
    eta_nb = np.full(len(y_nb), math.log(mu0), dtype=np.float64)
    arm_nb = _eval_arm("nb_procap_cal_chr10", X_nb, y_nb, blk_nb, eta_nb, "nb", 1.0, alpha_nb, R, seed_tag, alpha_screen=0.20)
    print(f"  [Steer 29 NB]    infold={arm_nb['infold_mean_delta']:+.6f}, leaky_oracle={arm_nb['leaky_oracle_mean_delta']:+.6f} (t={arm_nb['paired_t_leaky_minus_infold']:.2f}) -> {'PASS' if arm_nb['arm_pass'] else 'FAIL'}", flush=True)

    out = {
        "purpose": "Pass 6 Steer 29: R=50 contiguous-block Nested-CV Booster null check with leaky full-data-screen broken oracle",
        "seed_tag": seed_tag,
        "R": R,
        "criterion": "infold_mean_delta <= 0.0 AND leaky_oracle_mean_delta > 0.0 AND paired_t(leaky - infold) >= 3.0",
        "arms": {"gaussian_harpe_cal": arm_g, "nb_procap_cal_chr10": arm_nb},
        "STEER_29_PASS": bool(arm_g["arm_pass"] and arm_nb["arm_pass"]),
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
