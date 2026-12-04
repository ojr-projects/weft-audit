#!/usr/bin/env python3
"""Steer 31 [BLOCKING] Attribution Analysis for Habitat #3 (HARPE DPR + Endogenous PRO-cap Cross-Check).

STRICT TWO-VAULT SEAL:
  - Reads ONLY CAL & DEV files (cp1_harpe_cal_dev_preds.npz, cp1_procap_cal_dev_preds.npz,
    harpe_dpr_cell_{cal,dev}.tsv, chr10/chr8 from hg38.fa.gz, and raw GSM4144994/5 filtered
    on first line strictly to CAL U DEV).
  - NEVER touches VAL_DEV or VAULT_FINAL.
  - Uses frozen src/weft_audit/cluster_test.py (4ea8151) and Steer-29 contiguous-block
    nested_cv_sparse_booster verbatim.

Decomposes the Habitat #3 HARPE residual signal cleanly across four axes:
  1. Baseline Ladder (all fitted strictly on CAL -> DEV):
       B0: Committed Floors 0 + 1A + 2
       B1: Cubic link of B0 additive score
       B2: Single-index cubic link of (eta0, F1A, Order-1)
       B3: Order-1 + 15 position-independent dinucleotide counts (linear)
       B4: Order-1 + 15 position-independent dinucleotide counts inside single-index cubic link
  2. Spatial Partition of the 171 DPR pairs (+17..+35):
       - all_171 (sep<=4: 66 pairs)
       - junction_35 (any pair touching +17 or +35; sep<=4: 8 pairs)
       - junction_adj_2 ([+17,+18] and [+34,+35])
       - strictly_interior_136 (both positions in +18..+34; sep<=4: 58 pairs)
       - interior_adj_16 (adjacent strictly interior pairs)
       - interior_nonadj_sep2_4_42 (non-adjacent interior pairs, sep 2..4)
       - deep_interior_105 (both positions in +19..+33; sep<=4: 50 pairs)
       + marginal gain of strictly_interior_sep4 ON TOP OF B4 + junction_sep4
       + 16-dinucleotide residual-mean diagnostics at top junction & top interior pairs
  3. Model-Specific vs Shared Residual Decomposition:
       - Ensemble baseline (Puffin + ProCapNet combined) -> shared residual Floor-3 & Booster
       - Clean paired dd-pred Booster (ONLY other model's prediction; zero single-model pool leak)
       - Model-specific dd-resid scans (strictly interior vs junction above B4)
       - Pair-effect correlation between Puffin & ProCapNet + squared-error difference (dd-loss) by pair
  4. Cross-Checks & Reconciliation:
       - 1-df targeted endogenous cross-check: HARPE CAL-fitted interior/junction pair scores
         evaluated on sense-strand +17..+35 endogenous ENCODE K562 PRO-cap chr8 peaks
       - Outcome transform reconciliation: log2(score+1) vs log2(score) on positive subset
         vs log2(score+0.05) vs pooled log2((RNArpm1+RNArpm2+0.05)/(DNArpm1+DNArpm2))
"""
import gzip
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

import numpy as np
import pyBigWig

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))

from weft_audit import (
    SequentialFloorModel,
    cluster_wild_bootstrap_order2,
    dd_resid_wild_bootstrap,
    encode_seqs,
    glm_residuals_weights,
    make_quantile_strata,
    nested_cv_sparse_booster,
    order1_design,
)
from weft_audit.glm_floors import composition_basis_12df

HARPE_NPZ = ROOT / "data/raw/harpe/cp1_harpe_cal_dev_preds.npz"
PROCAP_NPZ = ROOT / "data/raw/procap/cp1_procap_cal_dev_preds.npz"
HARPE_MAN_DIR = ROOT / "splits/manifests/habitat3_harpe"
HG38_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
OUT_JSON = ROOT / "results/cp1_habitat3_steer31_attribution_dev.json"

BASES = "ACGT"
RC_TRANS = str.maketrans("ACGTacgt", "TGCAtgca")


def tuple_seed(*parts) -> int:
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little") % (2 ** 31 - 1)


def r2_score(y: np.ndarray, yhat: np.ndarray) -> float:
    return float(1.0 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2))


def map_clusters_to_superblocks(cluster_ids: np.ndarray, n_super: int = 500) -> np.ndarray:
    uniq, inv = np.unique(cluster_ids, return_inverse=True)
    if len(uniq) <= n_super:
        return inv.astype(np.int32)
    sb_map = np.empty(len(uniq), dtype=np.int32)
    for i, cid in enumerate(uniq):
        h = hashlib.sha256(str(cid).encode("ascii")).digest()
        sb_map[i] = int.from_bytes(h[:4], "little") % n_super
    return sb_map[inv]


def dinuc_counts_15(S_int: np.ndarray) -> np.ndarray:
    """15 linearly independent position-independent adjacent dinucleotide counts across window (drop TT)."""
    N, L = S_int.shape
    codes = S_int[:, :-1].astype(np.int32) * 4 + S_int[:, 1:].astype(np.int32)  # (N, L-1) in 0..15
    out = np.empty((N, 15), dtype=np.float64)
    for c in range(15):
        out[:, c] = np.sum(codes == c, axis=1)
    return out


def build_order2_design(S_int: np.ndarray, pairs: list[tuple[int, int]]) -> np.ndarray:
    N = S_int.shape[0]
    out = np.empty((N, 9 * len(pairs)), dtype=np.float32)
    c = 0
    for i, j in pairs:
        xi = S_int[:, i]
        xj = S_int[:, j]
        for a in range(3):
            mi = (xi == a)
            for b in range(3):
                out[:, c] = (mi & (xj == b)).astype(np.float32)
                c += 1
    return out


def contiguous_block_folds(blocks: np.ndarray, n_folds: int = 5) -> np.ndarray:
    uniq = np.unique(blocks)
    n_b = len(uniq)
    fold_of_block = {int(b): min(n_folds - 1, (k * n_folds) // n_b) for k, b in enumerate(uniq)}
    return np.array([fold_of_block[int(b)] for b in blocks], dtype=np.int32)


def fit_ridge_block_cv(
    X_cal: np.ndarray,
    y_cal: np.ndarray,
    blocks_cal: np.ndarray,
    alphas: tuple[float, ...] = (1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0),
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Standardize X_cal, pick ridge penalty by 5-fold contiguous block CV on CAL, return (mu, sd, beta, intercept, best_alpha)."""
    mu = X_cal.mean(axis=0)
    sd = X_cal.std(axis=0)
    sd = np.where(sd > 1e-10, sd, 1.0)
    Z = (X_cal - mu) / sd
    folds = contiguous_block_folds(blocks_cal, n_folds=5)
    p = Z.shape[1]
    eye_p = np.eye(p, dtype=np.float64)

    best_alpha = alphas[0]
    best_mse = float("inf")
    for alpha in alphas:
        oof = np.empty_like(y_cal)
        for f in range(5):
            tr = folds != f
            va = ~tr
            Zt = Z[tr]
            yt = y_cal[tr]
            ym = yt.mean()
            A = Zt.T @ Zt + alpha * eye_p
            b = Zt.T @ (yt - ym)
            w = np.linalg.solve(A, b)
            oof[va] = ym + Z[va] @ w
        mse = float(np.mean((y_cal - oof) ** 2))
        if mse < best_mse:
            best_mse = mse
            best_alpha = alpha

    ym = float(y_cal.mean())
    w = np.linalg.solve(Z.T @ Z + best_alpha * eye_p, Z.T @ (y_cal - ym))
    return mu, sd, w, ym, float(best_alpha)


def predict_ridge(X: np.ndarray, mu: np.ndarray, sd: np.ndarray, w: np.ndarray, ym: float) -> np.ndarray:
    return ym + ((X - mu) / sd) @ w


def fit_cubic_link(z_cal: np.ndarray, y_cal: np.ndarray) -> tuple[float, float, np.ndarray]:
    mu = float(z_cal.mean())
    sd = max(float(z_cal.std()), 1e-10)
    zs = (z_cal - mu) / sd
    P = np.column_stack([np.ones_like(zs), zs, zs ** 2, zs ** 3])
    coef, *_ = np.linalg.lstsq(P, y_cal, rcond=None)
    return mu, sd, coef


def eval_cubic_link(z: np.ndarray, mu: float, sd: float, coef: np.ndarray) -> np.ndarray:
    zs = (z - mu) / sd
    return coef[0] + coef[1] * zs + coef[2] * (zs ** 2) + coef[3] * (zs ** 3)


def fit_single_index_cubic(
    X_cal: np.ndarray,
    y_cal: np.ndarray,
    blocks_cal: np.ndarray,
    n_iter: int = 5,
) -> dict:
    """Fit single-index model y ~ poly3(X @ w) strictly on CAL via alternating Gauss-Newton with block-CV ridge."""
    mu_x, sd_x, w, ym, alpha = fit_ridge_block_cv(X_cal, y_cal, blocks_cal)
    Z = (X_cal - mu_x) / sd_x
    p = Z.shape[1]
    eye_p = np.eye(p, dtype=np.float64)

    lin = Z @ w
    mu_z, sd_z, coef = fit_cubic_link(lin, y_cal)
    yhat = eval_cubic_link(lin, mu_z, sd_z, coef)
    best_mse = float(np.mean((y_cal - yhat) ** 2))
    best_state = (w.copy(), mu_z, sd_z, coef.copy())

    for _ in range(n_iter):
        zs = (lin - mu_z) / sd_z
        # derivative d(poly3)/d(lin)
        gp = (coef[1] + 2.0 * coef[2] * zs + 3.0 * coef[3] * (zs ** 2)) / sd_z
        resid = y_cal - yhat
        J = Z * gp[:, None]
        dw = np.linalg.solve(J.T @ J + max(alpha, 1.0) * eye_p, J.T @ resid)
        # damped line search on CAL
        improved = False
        for step in (1.0, 0.5, 0.25):
            w_try = w + step * dw
            lin_try = Z @ w_try
            mz_t, sz_t, c_t = fit_cubic_link(lin_try, y_cal)
            yh_t = eval_cubic_link(lin_try, mz_t, sz_t, c_t)
            mse_t = float(np.mean((y_cal - yh_t) ** 2))
            if mse_t < best_mse - 1e-8:
                best_mse = mse_t
                w = w_try
                lin = lin_try
                mu_z, sd_z, coef = mz_t, sz_t, c_t
                yhat = yh_t
                best_state = (w.copy(), mu_z, sd_z, coef.copy())
                improved = True
                break
        if not improved:
            break

    w_b, mz_b, sz_b, c_b = best_state
    return {"mu_x": mu_x, "sd_x": sd_x, "w": w_b, "mu_z": mz_b, "sd_z": sz_b, "coef": c_b, "alpha": alpha}


def eval_single_index_cubic(X: np.ndarray, state: dict) -> np.ndarray:
    Z = (X - state["mu_x"]) / state["sd_x"]
    lin = Z @ state["w"]
    return eval_cubic_link(lin, state["mu_z"], state["sd_z"], state["coef"])


def fit_baseline_ladder(
    f_cal: np.ndarray,
    f_dev: np.ndarray,
    y_cal: np.ndarray,
    y_dev: np.ndarray,
    S_cal: np.ndarray,
    S_dev: np.ndarray,
    sb_cal: np.ndarray,
    X1_cal: np.ndarray,
    X1_dev: np.ndarray,
    C12_cal: np.ndarray,
    C12_dev: np.ndarray,
    D15_cal: np.ndarray,
    D15_dev: np.ndarray,
    extra_cal: np.ndarray | None = None,
    extra_dev: np.ndarray | None = None,
) -> dict:
    """Fit B0..B4 strictly on CAL and return CAL/DEV predictions & R2s."""
    m = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor1b=False, enable_floor2=True)
    m.fit(f_cal, y_cal, S_cal, blocks_cal=sb_cal)
    fl_cal = m.predict_floors(f_cal, S_cal)
    fl_dev = m.predict_floors(f_dev, S_dev)

    if extra_cal is None:
        eta0_c = fl_cal["eta0"][:, None]
        eta0_d = fl_dev["eta0"][:, None]
        b0_cal = fl_cal["eta2"]
        b0_dev = fl_dev["eta2"]
        sigma2_b0 = float(m.sigma2_)
    else:
        # Ensemble case: combine primary eta0 and extra_cal (already recalibrated eta0 of 2nd model)
        eta0_c = np.column_stack([fl_cal["eta0"], extra_cal])
        eta0_d = np.column_stack([fl_dev["eta0"], extra_dev])
        X_add_c = np.hstack([eta0_c, C12_cal, X1_cal])
        X_add_d = np.hstack([eta0_d, C12_dev, X1_dev])
        mu0, sd0, w0, ym0, _ = fit_ridge_block_cv(X_add_c, y_cal, sb_cal)
        b0_cal = predict_ridge(X_add_c, mu0, sd0, w0, ym0)
        b0_dev = predict_ridge(X_add_d, mu0, sd0, w0, ym0)
        sigma2_b0 = float(np.var(y_cal - b0_cal, ddof=1))

    # B1: cubic link of B0 additive score
    mz1, sz1, c1 = fit_cubic_link(b0_cal, y_cal)
    b1_cal = eval_cubic_link(b0_cal, mz1, sz1, c1)
    b1_dev = eval_cubic_link(b0_dev, mz1, sz1, c1)

    # B2: single-index cubic of [eta0, C12, X1]
    X_add_c = np.hstack([eta0_c, C12_cal, X1_cal])
    X_add_d = np.hstack([eta0_d, C12_dev, X1_dev])
    st_b2 = fit_single_index_cubic(X_add_c, y_cal, sb_cal)
    b2_cal = eval_single_index_cubic(X_add_c, st_b2)
    b2_dev = eval_single_index_cubic(X_add_d, st_b2)

    # B3: linear ridge of [eta0, C12, X1, D15]
    X_din_c = np.hstack([eta0_c, C12_cal, X1_cal, D15_cal])
    X_din_d = np.hstack([eta0_d, C12_dev, X1_dev, D15_dev])
    mu3, sd3, w3, ym3, alpha3 = fit_ridge_block_cv(X_din_c, y_cal, sb_cal)
    b3_cal = predict_ridge(X_din_c, mu3, sd3, w3, ym3)
    b3_dev = predict_ridge(X_din_d, mu3, sd3, w3, ym3)

    # B4: single-index cubic of [eta0, C12, X1, D15]
    st_b4 = fit_single_index_cubic(X_din_c, y_cal, sb_cal)
    b4_cal = eval_single_index_cubic(X_din_c, st_b4)
    b4_dev = eval_single_index_cubic(X_din_d, st_b4)

    preds = {
        "eta0": (fl_cal["eta0"], fl_dev["eta0"]),
        "B0_f0_f1a_f2": (b0_cal, b0_dev),
        "B1_cubic_link_of_add": (b1_cal, b1_dev),
        "B2_single_index_cubic": (b2_cal, b2_dev),
        "B3_o1_plus_15dinuc": (b3_cal, b3_dev),
        "B4_o1_plus_15dinuc_cubic": (b4_cal, b4_dev),
    }
    r2_cal = {k: round(r2_score(y_cal, v[0]), 5) for k, v in preds.items()}
    r2_dev = {k: round(r2_score(y_dev, v[1]), 5) for k, v in preds.items()}
    sigma2 = {k: float(np.var(y_cal - v[0], ddof=1)) for k, v in preds.items()}
    sigma2["B0_f0_f1a_f2"] = sigma2_b0
    return {"preds": preds, "r2_cal": r2_cal, "r2_dev": r2_dev, "sigma2": sigma2, "alpha_b3": alpha3}


def slice_pair_design(X2_all: np.ndarray, pair_indices: list[int]) -> np.ndarray:
    cols = []
    for idx in pair_indices:
        cols.extend(range(9 * idx, 9 * (idx + 1)))
    return X2_all[:, cols]


def pair_dinuc_table(S_dev: np.ndarray, resid: np.ndarray, i: int, j: int) -> dict:
    """16-cell residual means & counts for a single pair (i, j) to inspect exact sequence drivers."""
    xi = S_dev[:, i]
    xj = S_dev[:, j]
    cells = []
    for a in range(4):
        for b in range(4):
            mask = (xi == a) & (xj == b)
            cnt = int(mask.sum())
            mean_r = float(resid[mask].mean()) if cnt > 0 else 0.0
            cells.append({"dinuc": BASES[a] + BASES[b], "n": cnt, "mean_resid": round(mean_r, 5)})
    cells.sort(key=lambda d: -abs(d["mean_resid"]))
    return {
        "tss_pos_i": int(17 + i),
        "tss_pos_j": int(17 + j),
        "sep": int(j - i),
        "top_abs_cells": cells[:6],
        "most_positive": max(cells, key=lambda d: d["mean_resid"]),
        "most_negative": min(cells, key=lambda d: d["mean_resid"]),
    }


def summarize_f3_scan(res: dict, pairs: list[tuple[int, int]], top_n: int = 10) -> dict:
    flagged = [
        {
            "tss_pos_i": int(17 + i),
            "tss_pos_j": int(17 + j),
            "sep": int(j - i),
            "is_junction": bool(i == 0 or j == 18),
            "T_obs": round(float(res["T_obs"][k]), 2),
            "p_adj_wy": round(float(res["p_adj_wy"][k]), 4),
        }
        for k, (i, j) in enumerate(pairs)
        if res["p_adj_wy"][k] <= 0.05
    ]
    flagged.sort(key=lambda d: -d["T_obs"])
    t_arr = np.asarray(res["T_obs"], dtype=np.float64)
    seps = np.array([j - i for i, j in pairs])
    return {
        "n_pairs": len(pairs),
        "p_min": round(float(res["p_min"]), 5),
        "max_T_obs": round(float(res["max_T_obs"]), 2),
        "median_T_obs": round(float(np.median(t_arr)), 2),
        "lambda_hat": round(float(res["lambda_hat"]), 4),
        "n_flagged_fwer_005": len(flagged),
        "n_adj_sep1_flagged": sum(1 for d in flagged if d["sep"] == 1),
        "n_nonadj_sep_ge2_flagged": sum(1 for d in flagged if d["sep"] >= 2),
        "mean_T_sep1": round(float(t_arr[seps == 1].mean()), 2) if np.any(seps == 1) else None,
        "mean_T_sep_ge2": round(float(t_arr[seps >= 2].mean()), 2) if np.any(seps >= 2) else None,
        "top_flagged": flagged[:top_n],
    }


def run_endogenous_1df_procap_crosscheck(
    S_cal_harpe: np.ndarray,
    S_dev_harpe: np.ndarray,
    y_cal_harpe: np.ndarray,
    y_dev_harpe: np.ndarray,
    sb_cal_harpe: np.ndarray,
    sb_dev_harpe: np.ndarray,
    b4_pf_harpe: tuple[np.ndarray, np.ndarray],
    b4_pcn_harpe: tuple[np.ndarray, np.ndarray],
    pairs_int_sep4: list[tuple[int, int]],
    pairs_junc_sep4: list[tuple[int, int]],
    seed_tag: str,
) -> dict:
    """1-df targeted endogenous cross-check on ENCODE K562 PRO-cap chr8 (DEV ONLY; chr9 VAULT sealed).

    Fits frozen 1-df ridge predictors of HARPE CAL B4-residuals using (a) strictly interior sep<=4 pairs
    and (b) junction sep<=4 pairs. Verifies their 1-df transfer on HARPE DEV, then tests those exact
    frozen 1-df predictors on sense-strand +17..+35 endogenous DPR windows downstream of the exact 1-bp
    PRO-cap TSS summit on chr8 peaks (1-Mb block wild bootstrap, B=2000).
    """
    X2_int_c = build_order2_design(S_cal_harpe, pairs_int_sep4).astype(np.float64)
    X2_int_d = build_order2_design(S_dev_harpe, pairs_int_sep4).astype(np.float64)
    X2_jnc_c = build_order2_design(S_cal_harpe, pairs_junc_sep4).astype(np.float64)
    X2_jnc_d = build_order2_design(S_dev_harpe, pairs_junc_sep4).astype(np.float64)

    # Fit 1-df predictors strictly on HARPE CAL residuals for each model
    cal_models = {}
    for mname, (b4_c, b4_d) in [("puffin", b4_pf_harpe), ("procapnet_fold3", b4_pcn_harpe)]:
        u_c = y_cal_harpe - b4_c
        u_d = y_dev_harpe - b4_d
        m_int = fit_ridge_block_cv(X2_int_c, u_c, sb_cal_harpe)
        m_jnc = fit_ridge_block_cv(X2_jnc_c, u_c, sb_cal_harpe)
        s_int_d = predict_ridge(X2_int_d, *m_int[:4])
        s_jnc_d = predict_ridge(X2_jnc_d, *m_jnc[:4])
        cal_models[mname] = {
            "int": m_int,
            "jnc": m_jnc,
            "harpe_dev_1df_r_interior": round(float(np.corrcoef(s_int_d, u_d)[0, 1]), 5),
            "harpe_dev_1df_r_junction": round(float(np.corrcoef(s_jnc_d, u_d)[0, 1]), 5),
        }

    # Load endogenous ENCODE K562 PRO-cap (CAL=chr10, DEV=chr8 ONLY; chr9 VAULT physically excluded)
    d = np.load(PROCAP_NPZ, allow_pickle=False)
    bw_p = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF994CSC.bigWig"))
    bw_m = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF253HUA.bigWig"))

    chroms = {}
    cur, buf = None, []
    with gzip.open(HG38_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    chroms[cur] = "".join(buf)
                    if len(chroms) == 2:
                        break
                name = line[1:].split()[0]
                # FIRST STATEMENT: strict CAL/DEV chrom guard (chr10 & chr8 ONLY; excludes chr9 VAULT!)
                cur = name if name in ("chr10", "chr8") else None
                buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
    if cur is not None and cur not in chroms:
        chroms[cur] = "".join(buf)

    def extract_stranded_dpr19(chrs, starts, ends):
        ys, seqs19, keep, strands = [], [], [], []
        for idx, (c, s, e) in enumerate(zip(chrs, starts, ends)):
            c_str = str(c)
            # FIRST STATEMENT: strict CAL/DEV chrom guard
            if c_str not in ("chr10", "chr8"):
                continue
            s_i, e_i = int(s), int(e)
            vp = np.nan_to_num(bw_p.values(c_str, s_i, e_i, numpy=True), nan=0.0)
            vm = np.nan_to_num(bw_m.values(c_str, s_i, e_i, numpy=True), nan=0.0)
            sp = float(np.abs(vp).sum())
            sm = float(np.abs(vm).sum())
            y_val = math.log1p(sp + sm)
            seq_c = chroms[c_str]
            if sp >= sm:
                tss = s_i + int(np.argmax(np.abs(vp)))
                # +17..+35 downstream of 0-based TSS (+1) -> [tss+16 : tss+35]
                dpr = seq_c[tss + 16 : tss + 35]
                st = "+"
            else:
                tss = s_i + int(np.argmax(np.abs(vm)))
                # - strand: +17 is tss-16, +35 is tss-34 -> revcomp([tss-34 : tss-15])
                raw = seq_c[tss - 34 : tss - 15]
                dpr = raw.translate(RC_TRANS)[::-1]
                st = "-"
            if len(dpr) == 19 and set(dpr) <= {"A", "C", "G", "T"}:
                ys.append(y_val)
                seqs19.append(dpr)
                keep.append(idx)
                strands.append(st)
        return np.array(ys, dtype=np.float64), encode_seqs(seqs19), np.array(keep, dtype=np.int32), strands

    y_c, S_c, k_c, _ = extract_stranded_dpr19(d["cal_chr"], d["cal_start"], d["cal_end"])
    y_d, S_d, k_d, st_d = extract_stranded_dpr19(d["dev_chr"], d["dev_start"], d["dev_end"])
    bw_p.close()
    bw_m.close()

    _, b_c = np.unique(d["cal_mb"][k_c], return_inverse=True)
    _, b_d = np.unique(d["dev_mb"][k_d], return_inverse=True)
    X2_int_pro = build_order2_design(S_d, pairs_int_sep4).astype(np.float64)
    X2_jnc_pro = build_order2_design(S_d, pairs_junc_sep4).astype(np.float64)

    def block_boot_corr(score: np.ndarray, resid: np.ndarray, blk: np.ndarray, seed: int, B: int = 2000) -> dict:
        s_c = score - score.mean()
        r_c = resid - resid.mean()
        r_obs = float(np.dot(s_c, r_c) / max(math.sqrt(np.dot(s_c, s_c) * np.dot(r_c, r_c)), 1e-12))
        slope = float(np.dot(s_c, r_c) / max(np.dot(s_c, s_c), 1e-12))
        # Cluster-wild-bootstrap t-statistic on block score sums sum_{i in g} s_c[i] * r_c[i]
        C = int(blk.max()) + 1
        g_sum = np.bincount(blk, weights=s_c * r_c, minlength=C)
        t_obs = float(g_sum.sum() / max(math.sqrt(float(np.sum(g_sum ** 2))), 1e-12))
        rng = np.random.default_rng(seed)
        signs = rng.choice([-1.0, 1.0], size=(B, C))
        num = signs @ g_sum
        denom = math.sqrt(float(np.sum(g_sum ** 2)))
        t_boot = num / max(denom, 1e-12)
        p_two = float((1 + np.sum(np.abs(t_boot) >= abs(t_obs))) / (B + 1))
        p_one_pos = float((1 + np.sum(t_boot >= t_obs)) / (B + 1))
        # 5-fold contiguous block CV delta-R2 of 1-df scalar predictor
        folds = contiguous_block_folds(blk, n_folds=5)
        oof = np.zeros_like(resid)
        for f in range(5):
            tr = folds != f
            va = ~tr
            sx = score[tr] - score[tr].mean()
            ry = resid[tr] - resid[tr].mean()
            sl = float(np.dot(sx, ry) / max(np.dot(sx, sx), 1e-12))
            oof[va] = resid[tr].mean() + sl * (score[va] - score[tr].mean())
        dr2 = float(1.0 - np.sum((resid - oof) ** 2) / np.sum((resid - resid.mean()) ** 2))
        return {
            "pearson_r": round(r_obs, 5),
            "slope": round(slope, 5),
            "cluster_t": round(t_obs, 3),
            "p_two_sided": round(p_two, 4),
            "p_one_sided_pos": round(p_one_pos, 4),
            "block_cv_delta_r2_on_resid": round(dr2, 5),
        }

    out_models = {}
    for mname, col_c, col_d in [
        ("puffin", "cal_puffin", "dev_puffin"),
        ("procapnet_fold3", "cal_procapnet", "dev_procapnet"),
    ]:
        f_c = d[col_c][k_c].astype(np.float64)
        f_d = d[col_d][k_d].astype(np.float64)
        m = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor1b=False, enable_floor2=True)
        m.fit(f_c, y_c, S_c, blocks_cal=b_c)
        fl_d = m.predict_floors(f_d, S_d)
        u0_d = y_d - fl_d["eta0"]
        u2_d = y_d - fl_d["eta2"]

        s_int = predict_ridge(X2_int_pro, *cal_models[mname]["int"][:4])
        s_jnc = predict_ridge(X2_jnc_pro, *cal_models[mname]["jnc"][:4])

        out_models[mname] = {
            "harpe_dev_1df_sanity_r_interior": cal_models[mname]["harpe_dev_1df_r_interior"],
            "harpe_dev_1df_sanity_r_junction": cal_models[mname]["harpe_dev_1df_r_junction"],
            "procap_chr8_post_floor0_vs_harpe_interior_1df": block_boot_corr(s_int, u0_d, b_d, tuple_seed(seed_tag, mname, "pc_u0_int")),
            "procap_chr8_post_floor2_vs_harpe_interior_1df": block_boot_corr(s_int, u2_d, b_d, tuple_seed(seed_tag, mname, "pc_u2_int")),
            "procap_chr8_post_floor0_vs_harpe_junction_1df": block_boot_corr(s_jnc, u0_d, b_d, tuple_seed(seed_tag, mname, "pc_u0_jnc")),
            "procap_chr8_post_floor2_vs_harpe_junction_1df": block_boot_corr(s_jnc, u2_d, b_d, tuple_seed(seed_tag, mname, "pc_u2_jnc")),
        }

    return {
        "n_cal_chr10": int(len(y_c)),
        "n_dev_chr8": int(len(y_d)),
        "n_dev_chr8_plus_strand": int(sum(1 for s in st_d if s == "+")),
        "n_dev_chr8_minus_strand": int(sum(1 for s in st_d if s == "-")),
        "n_dev_mb_blocks": int(len(np.unique(b_d))),
        "models": out_models,
    }


def run_outcome_reconciliation(
    cal_seqs: list[str],
    dev_seqs: list[str],
    pf_cal: np.ndarray,
    pf_dev: np.ndarray,
    pcn_cal: np.ndarray,
    pcn_dev: np.ndarray,
    S_cal: np.ndarray,
    S_dev: np.ndarray,
    sb_cal: np.ndarray,
    sb_dev: np.ndarray,
    X1_cal: np.ndarray,
    X1_dev: np.ndarray,
    C12_cal: np.ndarray,
    C12_dev: np.ndarray,
    D15_cal: np.ndarray,
    D15_dev: np.ndarray,
    X2_all_sep4: np.ndarray,
    X2_int_sep4: np.ndarray,
    X2_jnc_sep4: np.ndarray,
) -> dict:
    """Reconcile log2(score + 1) vs registered log2(RNA/DNA) strictly on CAL U DEV (Steer 31d)."""
    allowed = set(cal_seqs) | set(dev_seqs)

    def read_raw_harpe(gz_path: Path) -> dict[str, tuple[float, float, float]]:
        out = {}
        with gzip.open(gz_path, "rt", encoding="utf-8") as f:
            next(f)
            for line in f:
                row = line.split()
                sq = (row[1] if len(row) == 7 else row[0]).strip('"').upper()
                # FIRST STATEMENT: strict CAL U DEV guard (excludes VAL_DEV & VAULT_FINAL)
                if sq not in allowed:
                    continue
                off = 1 if len(row) == 7 else 0
                dnarpm = float(row[off + 3])
                rnarpm = float(row[off + 4])
                score = float(row[off + 5])
                out[sq] = (dnarpm, rnarpm, score)
        return out

    r1 = read_raw_harpe(ROOT / "data/raw/harpe/GSM4144994_DPR_cell_rep1.txt.gz")
    r2 = read_raw_harpe(ROOT / "data/raw/harpe/GSM4144995_DPR_cell_rep2.txt.gz")

    def pack(seqs):
        d1 = np.array([r1[s][0] for s in seqs], dtype=np.float64)
        n1 = np.array([r1[s][1] for s in seqs], dtype=np.float64)
        s1 = np.array([r1[s][2] for s in seqs], dtype=np.float64)
        d2 = np.array([r2[s][0] for s in seqs], dtype=np.float64)
        n2 = np.array([r2[s][1] for s in seqs], dtype=np.float64)
        s2 = np.array([r2[s][2] for s in seqs], dtype=np.float64)
        return d1, n1, s1, d2, n2, s2

    d1c, n1c, s1c, d2c, n2c, s2c = pack(cal_seqs)
    d1d, n1d, s1d, d2d, n2d, s2d = pack(dev_seqs)

    zero_stats = {
        "cal_frac_s1_zero": round(float(np.mean(s1c <= 0.0)), 5),
        "cal_frac_s2_zero": round(float(np.mean(s2c <= 0.0)), 5),
        "dev_frac_s1_zero": round(float(np.mean(s1d <= 0.0)), 5),
        "dev_frac_s2_zero": round(float(np.mean(s2d <= 0.0)), 5),
        "dev_frac_either_zero": round(float(np.mean((s1d <= 0.0) | (s2d <= 0.0))), 5),
        "dev_frac_both_pos": round(float(np.mean((s1d > 0.0) & (s2d > 0.0))), 5),
        "dev_min_pos_s1": round(float(s1d[s1d > 0.0].min()), 6),
        "dev_median_s1": round(float(np.median(s1d)), 5),
        "dev_max_abs_diff_score_vs_ratio": round(float(np.max(np.abs(s1d - n1d / np.maximum(d1d, 1e-12)))), 6),
    }

    transforms = {
        "original_mean_log2_score_plus_1": (
            0.5 * (np.log2(s1c + 1.0) + np.log2(s2c + 1.0)),
            0.5 * (np.log2(s1d + 1.0) + np.log2(s2d + 1.0)),
            np.ones(len(cal_seqs), dtype=bool),
            np.ones(len(dev_seqs), dtype=bool),
        ),
        "small_eps_mean_log2_score_plus_0_05": (
            0.5 * (np.log2(s1c + 0.05) + np.log2(s2c + 0.05)),
            0.5 * (np.log2(s1d + 0.05) + np.log2(s2d + 0.05)),
            np.ones(len(cal_seqs), dtype=bool),
            np.ones(len(dev_seqs), dtype=bool),
        ),
        "pooled_log2_ratio_eps_0_05": (
            np.log2((n1c + n2c + 0.05) / (d1c + d2c)),
            np.log2((n1d + n2d + 0.05) / (d1d + d2d)),
            np.ones(len(cal_seqs), dtype=bool),
            np.ones(len(dev_seqs), dtype=bool),
        ),
        "strict_positive_mean_log2_score_no_pseudocount": (
            0.5 * (np.log2(np.maximum(s1c, 1e-12)) + np.log2(np.maximum(s2c, 1e-12))),
            0.5 * (np.log2(np.maximum(s1d, 1e-12)) + np.log2(np.maximum(s2d, 1e-12))),
            (s1c > 0.0) & (s2c > 0.0),
            (s1d > 0.0) & (s2d > 0.0),
        ),
    }

    out_t = {}
    for tname, (yc_all, yd_all, mc, md) in transforms.items():
        yc, yd = yc_all[mc], yd_all[md]
        Sc, Sd = S_cal[mc], S_dev[md]
        sbc, sbd = sb_cal[mc], sb_dev[md]
        X1c, X1d = X1_cal[mc], X1_dev[md]
        C12c, C12d = C12_cal[mc], C12_dev[md]
        D15c, D15d = D15_cal[mc], D15_dev[md]
        X2_a = X2_all_sep4[md]
        X2_i = X2_int_sep4[md]
        X2_j = X2_jnc_sep4[md]
        res_t = {"n_cal": int(mc.sum()), "n_dev": int(md.sum())}
        for mname, fc_all, fd_all in [("puffin", pf_cal, pf_dev), ("procapnet_fold3", pcn_cal, pcn_dev)]:
            lad = fit_baseline_ladder(
                fc_all[mc], fd_all[md], yc, yd, Sc, Sd, sbc, X1c, X1d, C12c, C12d, D15c, D15d
            )
            b0_d = lad["preds"]["B0_f0_f1a_f2"][1]
            b4_d = lad["preds"]["B4_o1_plus_15dinuc_cubic"][1]
            sig0 = lad["sigma2"]["B0_f0_f1a_f2"]
            sig4 = lad["sigma2"]["B4_o1_plus_15dinuc_cubic"]
            res_t[mname] = {
                "r2_dev_eta0": lad["r2_dev"]["eta0"],
                "r2_dev_B0": lad["r2_dev"]["B0_f0_f1a_f2"],
                "r2_dev_B4": lad["r2_dev"]["B4_o1_plus_15dinuc_cubic"],
                "booster_all_sep4_above_B0": nested_cv_sparse_booster(X2_a, yd, b0_d, sbd, family="gaussian", n_folds=5, sigma2=sig0, alpha_screen=0.05)["delta"],
                "booster_all_sep4_above_B4": nested_cv_sparse_booster(X2_a, yd, b4_d, sbd, family="gaussian", n_folds=5, sigma2=sig4, alpha_screen=0.05)["delta"],
                "booster_interior_sep4_above_B4": nested_cv_sparse_booster(X2_i, yd, b4_d, sbd, family="gaussian", n_folds=5, sigma2=sig4, alpha_screen=0.05)["delta"],
                "booster_junction_sep4_above_B4": nested_cv_sparse_booster(X2_j, yd, b4_d, sbd, family="gaussian", n_folds=5, sigma2=sig4, alpha_screen=0.05)["delta"],
            }
        out_t[tname] = res_t

    return {"raw_score_zero_and_ratio_check": zero_stats, "transforms": out_t}


def main():
    t0 = time.time()
    seed_tag = "weft-audit-cp1-t1-hab3-steer31-v1"
    print("Running Steer 31 Attribution Analysis on Habitat #3 (CAL -> DEV ONLY; VAL_DEV & VAULT_FINAL sealed)...", flush=True)

    d = np.load(HARPE_NPZ, allow_pickle=False)
    cal_seqs = [str(s) for s in d["cal_seqs"]]
    dev_seqs = [str(s) for s in d["dev_seqs"]]
    y_cal = d["y_cal"].astype(np.float64)
    y_dev = d["y_dev"].astype(np.float64)
    sb_cal = map_clusters_to_superblocks(d["cal_cls"], n_super=200)
    sb_dev = map_clusters_to_superblocks(d["dev_cls"], n_super=500)

    # Identical CAL-only readout selection as cp1_habitat3_audit_dev.py
    pf_cands = {
        "procap_tss": (d["cal_puffin_tss"].astype(np.float64), d["dev_puffin_tss"].astype(np.float64)),
        "procap_w11": (d["cal_puffin_w11"].astype(np.float64), d["dev_puffin_w11"].astype(np.float64)),
        "mean5_tss": (d["cal_puffin_m5"].astype(np.float64), d["dev_puffin_m5"].astype(np.float64)),
    }
    pcn_cands = {
        "tss_log": (d["cal_pcn_tss"].astype(np.float64), d["dev_pcn_tss"].astype(np.float64)),
        "w11_log": (d["cal_pcn_w11"].astype(np.float64), d["dev_pcn_w11"].astype(np.float64)),
        "logcounts": (d["cal_pcn_logcnt"].astype(np.float64), d["dev_pcn_logcnt"].astype(np.float64)),
    }
    pf_best_key = max(pf_cands, key=lambda k: float(np.corrcoef(pf_cands[k][0], y_cal)[0, 1] ** 2))
    pcn_best_key = max(pcn_cands, key=lambda k: float(np.corrcoef(pcn_cands[k][0], y_cal)[0, 1] ** 2))
    pf_cal, pf_dev = pf_cands[pf_best_key]
    pcn_cal, pcn_dev = pcn_cands[pcn_best_key]

    S_cal = encode_seqs(cal_seqs)
    S_dev = encode_seqs(dev_seqs)
    X1_cal = order1_design(S_cal)
    X1_dev = order1_design(S_dev)
    C12_cal, _ = composition_basis_12df(S_cal)
    C12_dev, _ = composition_basis_12df(S_dev)
    D15_cal = dinuc_counts_15(S_cal)
    D15_dev = dinuc_counts_15(S_dev)

    # Exact spatial pair partitions on +17..+35 (indices 0..18)
    pairs_171 = [(i, j) for i in range(19) for j in range(i + 1, 19)]
    idx_all_sep4 = [k for k, (i, j) in enumerate(pairs_171) if (j - i) <= 4]
    idx_junc_all = [k for k, (i, j) in enumerate(pairs_171) if (i == 0 or j == 18)]
    idx_junc_sep4 = [k for k, (i, j) in enumerate(pairs_171) if (i == 0 or j == 18) and (j - i) <= 4]
    idx_junc_adj = [k for k, (i, j) in enumerate(pairs_171) if (i == 0 and j == 1) or (i == 17 and j == 18)]
    idx_int_all = [k for k, (i, j) in enumerate(pairs_171) if (1 <= i and j <= 17)]
    idx_int_sep4 = [k for k, (i, j) in enumerate(pairs_171) if (1 <= i and j <= 17) and (j - i) <= 4]
    idx_int_adj = [k for k, (i, j) in enumerate(pairs_171) if (1 <= i and j <= 17) and (j - i) == 1]
    idx_int_nonadj_sep2_4 = [k for k, (i, j) in enumerate(pairs_171) if (1 <= i and j <= 17) and (2 <= (j - i) <= 4)]
    idx_deep_all = [k for k, (i, j) in enumerate(pairs_171) if (2 <= i and j <= 16)]
    idx_deep_sep4 = [k for k, (i, j) in enumerate(pairs_171) if (2 <= i and j <= 16) and (j - i) <= 4]

    pairs_int_136 = [pairs_171[k] for k in idx_int_all]
    pairs_deep_105 = [pairs_171[k] for k in idx_deep_all]
    pairs_junc_35 = [pairs_171[k] for k in idx_junc_all]
    pairs_int_sep4 = [pairs_171[k] for k in idx_int_sep4]
    pairs_junc_sep4 = [pairs_171[k] for k in idx_junc_sep4]

    X2_dev_all = build_order2_design(S_dev, pairs_171)
    pools = {
        "all_sep4_66p": slice_pair_design(X2_dev_all, idx_all_sep4),
        "strictly_interior_sep4_58p": slice_pair_design(X2_dev_all, idx_int_sep4),
        "interior_adj_16p": slice_pair_design(X2_dev_all, idx_int_adj),
        "interior_nonadj_sep2_4_42p": slice_pair_design(X2_dev_all, idx_int_nonadj_sep2_4),
        "deep_interior_sep4_50p": slice_pair_design(X2_dev_all, idx_deep_sep4),
        "junction_sep4_8p": slice_pair_design(X2_dev_all, idx_junc_sep4),
        "junction_adj_2p": slice_pair_design(X2_dev_all, idx_junc_adj),
    }
    X2_cal_junc_sep4 = build_order2_design(S_cal, pairs_junc_sep4).astype(np.float64)

    print("1/5 Fitting B0..B4 baseline ladders strictly on CAL (Puffin, ProCapNet, and Ensemble)...", flush=True)
    lad_pf = fit_baseline_ladder(pf_cal, pf_dev, y_cal, y_dev, S_cal, S_dev, sb_cal, X1_cal, X1_dev, C12_cal, C12_dev, D15_cal, D15_dev)
    lad_pcn = fit_baseline_ladder(pcn_cal, pcn_dev, y_cal, y_dev, S_cal, S_dev, sb_cal, X1_cal, X1_dev, C12_cal, C12_dev, D15_cal, D15_dev)
    lad_ens = fit_baseline_ladder(
        pf_cal, pf_dev, y_cal, y_dev, S_cal, S_dev, sb_cal, X1_cal, X1_dev, C12_cal, C12_dev, D15_cal, D15_dev,
        extra_cal=lad_pcn["preds"]["eta0"][0], extra_dev=lad_pcn["preds"]["eta0"][1],
    )

    # Pure linear blend of Puffin + ProCapNet eta0 (zero sequence features)
    X_ens0_c = np.column_stack([lad_pf["preds"]["eta0"][0], lad_pcn["preds"]["eta0"][0]])
    X_ens0_d = np.column_stack([lad_pf["preds"]["eta0"][1], lad_pcn["preds"]["eta0"][1]])
    w_e0, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(y_cal)), X_ens0_c]), y_cal, rcond=None)
    ens_eta0_dev = w_e0[0] + X_ens0_d @ w_e0[1:]

    print("2/5 Running Booster decomposition across B0..B4 and all spatial pair partitions...", flush=True)
    model_results = {}
    for mname, lad in [("puffin", lad_pf), ("procapnet_fold3", lad_pcn), ("ensemble_shared", lad_ens)]:
        b_table = {}
        for bkey in ("B0_f0_f1a_f2", "B1_cubic_link_of_add", "B2_single_index_cubic", "B3_o1_plus_15dinuc", "B4_o1_plus_15dinuc_cubic"):
            eta_d = lad["preds"][bkey][1]
            sig2 = lad["sigma2"][bkey]
            pool_keys = list(pools.keys()) if bkey in ("B0_f0_f1a_f2", "B4_o1_plus_15dinuc_cubic") else ["all_sep4_66p", "strictly_interior_sep4_58p", "junction_sep4_8p"]
            b_table[bkey] = {}
            for pk in pool_keys:
                res_b = nested_cv_sparse_booster(pools[pk], y_dev, eta_d, sb_dev, family="gaussian", n_folds=5, sigma2=sig2, alpha_screen=0.05)
                b_table[bkey][pk] = {
                    "delta_r2": res_b["delta"],
                    "r2_base": res_b["base"],
                    "r2_boost": res_b["boosted"],
                    "n_selected_mean": round(float(np.mean(res_b["n_selected_per_fold"])), 1),
                }

        # Marginal strictly-interior Booster strictly ON TOP OF (B4 + CAL-fitted junction_sep4)!
        b4_c, b4_d = lad["preds"]["B4_o1_plus_15dinuc_cubic"]
        m_junc_cal = fit_ridge_block_cv(X2_cal_junc_sep4, y_cal - b4_c, sb_cal)
        b4_plus_junc_d = b4_d + predict_ridge(pools["junction_sep4_8p"].astype(np.float64), *m_junc_cal[:4])
        sig2_bj = float(np.var((y_cal - b4_c) - predict_ridge(X2_cal_junc_sep4, *m_junc_cal[:4]), ddof=1))
        res_int_after_junc = nested_cv_sparse_booster(
            pools["strictly_interior_sep4_58p"], y_dev, b4_plus_junc_d, sb_dev,
            family="gaussian", n_folds=5, sigma2=sig2_bj, alpha_screen=0.05,
        )
        res_deep_after_junc = nested_cv_sparse_booster(
            pools["deep_interior_sep4_50p"], y_dev, b4_plus_junc_d, sb_dev,
            family="gaussian", n_folds=5, sigma2=sig2_bj, alpha_screen=0.05,
        )

        # Frozen Floor-3 block-cluster wild bootstrap scans (B=2000) above B4
        strata_d = make_quantile_strata(lad["preds"]["eta0"][1], n_bins=10)
        _, u4, w4 = glm_residuals_weights(y_dev, b4_d, "gaussian", sigma2=lad["sigma2"]["B4_o1_plus_15dinuc_cubic"])
        scan_all = cluster_wild_bootstrap_order2(S_dev, u4, w4, sb_dev, strata=strata_d, pairs=pairs_171, B=2000, seed=tuple_seed(seed_tag, mname, "b4_all"), project_full_order1=True)
        scan_int = cluster_wild_bootstrap_order2(S_dev, u4, w4, sb_dev, strata=strata_d, pairs=pairs_int_136, B=2000, seed=tuple_seed(seed_tag, mname, "b4_int"), project_full_order1=True)
        scan_deep = cluster_wild_bootstrap_order2(S_dev, u4, w4, sb_dev, strata=strata_d, pairs=pairs_deep_105, B=2000, seed=tuple_seed(seed_tag, mname, "b4_deep"), project_full_order1=True)
        scan_jnc = cluster_wild_bootstrap_order2(S_dev, u4, w4, sb_dev, strata=strata_d, pairs=pairs_junc_35, B=2000, seed=tuple_seed(seed_tag, mname, "b4_jnc"), project_full_order1=True)

        # 16-dinucleotide residual-mean diagnostics at junctions + top 3 strictly interior pairs
        int_summary = summarize_f3_scan(scan_int, pairs_int_136, top_n=12)
        diag_pairs = [(0, 1), (17, 18)] + [(d_["tss_pos_i"] - 17, d_["tss_pos_j"] - 17) for d_ in int_summary["top_flagged"][:3]]
        dinuc_diags = [pair_dinuc_table(S_dev, y_dev - b4_d, i, j) for (i, j) in diag_pairs]

        model_results[mname] = {
            "r2_cal": lad["r2_cal"],
            "r2_dev": lad["r2_dev"],
            "r2_dev_B4_plus_cal_junction_sep4": round(r2_score(y_dev, b4_plus_junc_d), 5),
            "booster_matrix": b_table,
            "marginal_strictly_interior_sep4_above_B4_plus_junction": {
                "delta_r2": res_int_after_junc["delta"],
                "r2_base": res_int_after_junc["base"],
                "r2_boost": res_int_after_junc["boosted"],
            },
            "marginal_deep_interior_sep4_above_B4_plus_junction": {
                "delta_r2": res_deep_after_junc["delta"],
                "r2_base": res_deep_after_junc["base"],
                "r2_boost": res_deep_after_junc["boosted"],
            },
            "floor3_above_B4_scans": {
                "all_171": summarize_f3_scan(scan_all, pairs_171, top_n=12),
                "strictly_interior_136": int_summary,
                "deep_interior_105": summarize_f3_scan(scan_deep, pairs_deep_105, top_n=10),
                "junction_35": summarize_f3_scan(scan_jnc, pairs_junc_35, top_n=10),
            },
            "dinuc_cell_diagnostics_above_B4": dinuc_diags,
            "_scan_all_T": np.asarray(scan_all["T_obs"], dtype=np.float64),
        }

    print("3/5 Running clean model-specific vs shared contrast diagnostics (dd-pred, dd-resid, pair corr)...", flush=True)
    f0_pf_d = lad_pf["preds"]["eta0"][1]
    f0_pcn_d = lad_pcn["preds"]["eta0"][1]
    b0_pf_d = lad_pf["preds"]["B0_f0_f1a_f2"][1]
    b0_pcn_d = lad_pcn["preds"]["B0_f0_f1a_f2"][1]
    b4_pf_d = lad_pf["preds"]["B4_o1_plus_15dinuc_cubic"][1]
    b4_pcn_d = lad_pcn["preds"]["B4_o1_plus_15dinuc_cubic"][1]
    u4_pf_d = y_dev - b4_pf_d
    u4_pcn_d = y_dev - b4_pcn_d

    # Clean 1-feature dd-pred Boosters (NO raw single-model O1/O2 feature leak!)
    dd_pred_pcn_over_pf_eta0 = nested_cv_sparse_booster(f0_pcn_d[:, None], y_dev, f0_pf_d, sb_dev, family="gaussian", n_folds=5, sigma2=lad_pf["sigma2"]["eta0"], alpha_screen=0.05)
    dd_pred_pcn_over_pf_B0 = nested_cv_sparse_booster(f0_pcn_d[:, None], y_dev, b0_pf_d, sb_dev, family="gaussian", n_folds=5, sigma2=lad_pf["sigma2"]["B0_f0_f1a_f2"], alpha_screen=0.05)
    dd_pred_pcn_over_pf_B4 = nested_cv_sparse_booster(f0_pcn_d[:, None], y_dev, b4_pf_d, sb_dev, family="gaussian", n_folds=5, sigma2=lad_pf["sigma2"]["B4_o1_plus_15dinuc_cubic"], alpha_screen=0.05)
    dd_pred_pf_over_pcn_eta0 = nested_cv_sparse_booster(f0_pf_d[:, None], y_dev, f0_pcn_d, sb_dev, family="gaussian", n_folds=5, sigma2=lad_pcn["sigma2"]["eta0"], alpha_screen=0.05)
    dd_pred_pf_over_pcn_B4 = nested_cv_sparse_booster(f0_pf_d[:, None], y_dev, b4_pcn_d, sb_dev, family="gaussian", n_folds=5, sigma2=lad_pcn["sigma2"]["B4_o1_plus_15dinuc_cubic"], alpha_screen=0.05)

    # Model-specific dd-resid Order-2 scans above B4 (interior vs junction)
    w1 = np.ones(len(y_dev), dtype=np.float64)
    dd_r2_int_raw = dd_resid_wild_bootstrap(S_dev, y_dev - f0_pcn_d, w1, y_dev - f0_pf_d, w1, sb_dev, order=2, pairs=pairs_int_136, B=2000, seed=tuple_seed(seed_tag, "ddr2_int_f0"))
    dd_r2_jnc_raw = dd_resid_wild_bootstrap(S_dev, y_dev - f0_pcn_d, w1, y_dev - f0_pf_d, w1, sb_dev, order=2, pairs=pairs_junc_35, B=2000, seed=tuple_seed(seed_tag, "ddr2_jnc_f0"))
    dd_r2_int_b4 = dd_resid_wild_bootstrap(S_dev, u4_pcn_d, w1, u4_pf_d, w1, sb_dev, order=2, pairs=pairs_int_136, B=2000, seed=tuple_seed(seed_tag, "ddr2_int_b4"))
    dd_r2_jnc_b4 = dd_resid_wild_bootstrap(S_dev, u4_pcn_d, w1, u4_pf_d, w1, sb_dev, order=2, pairs=pairs_junc_35, B=2000, seed=tuple_seed(seed_tag, "ddr2_jnc_b4"))

    # Pair-effect correlation across all 171*9 centered pair contrasts between u4_Puffin and u4_ProCapNet
    X2_c = X2_dev_all.astype(np.float64)
    X2_c -= X2_c.mean(axis=0, keepdims=True)
    eff_pf = (X2_c.T @ (u4_pf_d - u4_pf_d.mean())) / len(y_dev)
    eff_pcn = (X2_c.T @ (u4_pcn_d - u4_pcn_d.mean())) / len(y_dev)
    eff_diff = eff_pcn - eff_pf
    int_cols = np.array([9 * k + m for k in idx_int_all for m in range(9)])
    jnc_cols = np.array([9 * k + m for k in idx_junc_all for m in range(9)])

    # Check how much of the B4 residual variance is shared vs model-specific
    r_u4_models = float(np.corrcoef(u4_pf_d, u4_pcn_d)[0, 1])
    r_f0_models = float(np.corrcoef(f0_pf_d, f0_pcn_d)[0, 1])
    T_pf = model_results["puffin"].pop("_scan_all_T")
    T_pcn = model_results["procapnet_fold3"].pop("_scan_all_T")
    model_results["ensemble_shared"].pop("_scan_all_T", None)

    model_vs_shared = {
        "corr_eta0_puffin_vs_procapnet_dev": round(r_f0_models, 5),
        "corr_u4_resid_puffin_vs_procapnet_dev": round(r_u4_models, 5),
        "r2_dev_puffin_eta0": lad_pf["r2_dev"]["eta0"],
        "r2_dev_procapnet_eta0": lad_pcn["r2_dev"]["eta0"],
        "r2_dev_pure_ensemble_eta0_cal_blend": round(r2_score(y_dev, ens_eta0_dev), 5),
        "pure_ensemble_gain_over_better_single_eta0": round(r2_score(y_dev, ens_eta0_dev) - max(lad_pf["r2_dev"]["eta0"], lad_pcn["r2_dev"]["eta0"]), 5),
        "clean_1feature_dd_pred_boosters": {
            "add_procapnet_above_puffin_eta0": dd_pred_pcn_over_pf_eta0["delta"],
            "add_procapnet_above_puffin_B0": dd_pred_pcn_over_pf_B0["delta"],
            "add_procapnet_above_puffin_B4": dd_pred_pcn_over_pf_B4["delta"],
            "add_puffin_above_procapnet_eta0": dd_pred_pf_over_pcn_eta0["delta"],
            "add_puffin_above_procapnet_B4": dd_pred_pf_over_pcn_B4["delta"],
        },
        "pair_effect_alignment_above_B4": {
            "corr_T_obs_all_171": round(float(np.corrcoef(T_pf, T_pcn)[0, 1]), 5),
            "corr_T_obs_interior_136": round(float(np.corrcoef(T_pf[idx_int_all], T_pcn[idx_int_all])[0, 1]), 5),
            "corr_T_obs_junction_35": round(float(np.corrcoef(T_pf[idx_junc_all], T_pcn[idx_junc_all])[0, 1]), 5),
            "corr_pair_cov_vec_all_1539": round(float(np.corrcoef(eff_pf, eff_pcn)[0, 1]), 5),
            "corr_pair_cov_vec_interior_1224": round(float(np.corrcoef(eff_pf[int_cols], eff_pcn[int_cols])[0, 1]), 5),
            "corr_pair_cov_vec_junction_315": round(float(np.corrcoef(eff_pf[jnc_cols], eff_pcn[jnc_cols])[0, 1]), 5),
            "norm_ratio_diff_over_mean_interior": round(float(np.linalg.norm(eff_diff[int_cols]) / max(np.linalg.norm(0.5 * (eff_pf[int_cols] + eff_pcn[int_cols])), 1e-12)), 4),
            "norm_ratio_diff_over_mean_junction": round(float(np.linalg.norm(eff_diff[jnc_cols]) / max(np.linalg.norm(0.5 * (eff_pf[jnc_cols] + eff_pcn[jnc_cols])), 1e-12)), 4),
        },
        "dd_resid_order2_scans": {
            "above_eta0_strictly_interior_136": summarize_f3_scan(dd_r2_int_raw, pairs_int_136, top_n=10),
            "above_eta0_junction_35": summarize_f3_scan(dd_r2_jnc_raw, pairs_junc_35, top_n=10),
            "above_B4_strictly_interior_136": summarize_f3_scan(dd_r2_int_b4, pairs_int_136, top_n=10),
            "above_B4_junction_35": summarize_f3_scan(dd_r2_jnc_b4, pairs_junc_35, top_n=10),
        },
    }

    print("4/5 Running 1-df targeted endogenous ENCODE K562 PRO-cap chr8 cross-check...", flush=True)
    procap_xcheck = run_endogenous_1df_procap_crosscheck(
        S_cal, S_dev, y_cal, y_dev, sb_cal, sb_dev,
        lad_pf["preds"]["B4_o1_plus_15dinuc_cubic"],
        lad_pcn["preds"]["B4_o1_plus_15dinuc_cubic"],
        pairs_int_sep4, pairs_junc_sep4, seed_tag,
    )

    print("5/5 Running outcome transform reconciliation (log2(score+1) vs log2(RNA/DNA))...", flush=True)
    outcome_recon = run_outcome_reconciliation(
        cal_seqs, dev_seqs, pf_cal, pf_dev, pcn_cal, pcn_dev,
        S_cal, S_dev, sb_cal, sb_dev, X1_cal, X1_dev, C12_cal, C12_dev, D15_cal, D15_dev,
        pools["all_sep4_66p"], pools["strictly_interior_sep4_58p"], pools["junction_sep4_8p"],
    )

    report = {
        "analysis": "Steer 31 [BLOCKING] Habitat #3 Attribution Decomposition (HARPE DPR DEV + Endogenous PRO-cap chr8 Cross-Check)",
        "seed_tag": seed_tag,
        "declared_cal_fit_dev_eval_only": True,
        "declared_val_dev_and_vault_final_untouched": True,
        "cal_selected_readouts": {"puffin": pf_best_key, "procapnet_fold3": pcn_best_key},
        "fixed_plasmid_flank_context": {
            "upstream_plus1_to_plus16": "AGTCGCGATCGAACAC",
            "downstream_plus36_to_plus45": "CTACGGACCG",
            "randomized_region_tss_coords": "+17..+35 (19 nt)",
            "strictly_interior_tss_coords": "+18..+34 (17 nt, 136 pairs; 58 pairs sep<=4)",
            "deep_interior_tss_coords": "+19..+33 (15 nt, 105 pairs; 50 pairs sep<=4)",
            "junction_pairs_definition": "any pair involving +17 or +35 (35 pairs; 8 pairs sep<=4; 2 boundary-adj [+17,+18] & [+34,+35])",
        },
        "models": model_results,
        "model_specific_vs_shared_decomposition": model_vs_shared,
        "endogenous_1df_procap_chr8_crosscheck": procap_xcheck,
        "outcome_transform_reconciliation": outcome_recon,
        "elapsed_s": round(time.time() - t0, 2),
    }

    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nDONE in {report['elapsed_s']}s -> {OUT_JSON}", flush=True)
    # Compact console summary
    for m in ("puffin", "procapnet_fold3", "ensemble_shared"):
        mr = model_results[m]
        print(f"\n=== {m} ===")
        print("  R2_DEV:", mr["r2_dev"])
        print("  B0 Boosters:", {k: v["delta_r2"] for k, v in mr["booster_matrix"]["B0_f0_f1a_f2"].items()})
        print("  B4 Boosters:", {k: v["delta_r2"] for k, v in mr["booster_matrix"]["B4_o1_plus_15dinuc_cubic"].items()})
        print("  Marginal interior_sep4 above (B4 + junc):", mr["marginal_strictly_interior_sep4_above_B4_plus_junction"]["delta_r2"])
        print("  Marginal deep_int_sep4 above (B4 + junc):", mr["marginal_deep_interior_sep4_above_B4_plus_junction"]["delta_r2"])
        print("  F3 above B4 flagged:", {k: f"{v['n_flagged_fwer_005']}/{v['n_pairs']} (maxT={v['max_T_obs']})" for k, v in mr["floor3_above_B4_scans"].items()})
    print("\n=== Model-specific vs Shared ===")
    print("  Clean 1-feat dd-pred:", model_vs_shared["clean_1feature_dd_pred_boosters"])
    print("  Pair alignment:", model_vs_shared["pair_effect_alignment_above_B4"])
    print("  dd-resid O2 above B4 flagged:", {
        k: f"{v['n_flagged_fwer_005']}/{v['n_pairs']} (maxT={v['max_T_obs']})"
        for k, v in model_vs_shared["dd_resid_order2_scans"].items()
    })
    print("\n=== Endogenous 1-df PRO-cap chr8 cross-check ===")
    print(json.dumps(procap_xcheck, indent=2))
    print("\n=== Outcome reconciliation ===")
    print(json.dumps(outcome_recon, indent=2))


if __name__ == "__main__":
    main()
