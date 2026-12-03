#!/usr/bin/env python3
"""CP1-T1 Habitat #3 4-Floor Residual Audit & Paired dd-Audit (DEV ONLY; VAL_DEV & VAULT_FINAL SEALED):
  - Primary Arm: HARPE DPR (Vo Ngoc et al. 2020), CAL (30,250) -> DEV (121,930), Puffin vs ProCapNet fold_3.
  - Secondary Arm (Order-1 only): Endogenous ENCODE K562 PRO-cap, CAL (chr10) -> DEV (chr8), Puffin vs ProCapNet fold_3.

Uses frozen src/weft_audit/cluster_test.py (4ea8151) and Steer-29-verified contiguous-block nested_cv_sparse_booster.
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
from sklearn.isotonic import IsotonicRegression
import pyBigWig

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))

from weft_audit import (
    cluster_group_score_test,
    encode_seqs,
    floor1a_composition_features,
    nested_cv_sparse_booster,
    order1_design,
    order2_design,
    post_f2_score_deff,
)

HARPE_NPZ = ROOT / "data/raw/harpe/cp1_harpe_cal_dev_preds.npz"
PROCAP_NPZ = ROOT / "data/raw/procap/cp1_procap_cal_dev_preds.npz"
HG38_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
OUT_JSON = ROOT / "results/cp1_habitat3_harpe_dev.json"


def r2_score(y: np.ndarray, yhat: np.ndarray) -> float:
    return float(1.0 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2))


def ridge_fit_pred(X_tr: np.ndarray, y_tr: np.ndarray, X_te: np.ndarray, lam: float = 10.0):
    p = X_tr.shape[1]
    A = X_tr.T @ X_tr + lam * np.eye(p)
    A[0, 0] -= lam  # unpenalized intercept
    beta = np.linalg.solve(A, X_tr.T @ y_tr)
    return X_tr @ beta, X_te @ beta


def map_clusters_to_superblocks(cluster_ids: np.ndarray, n_super: int = 500) -> np.ndarray:
    """Deterministically map independent seq_cluster IDs into n_super balanced superblocks
    strictly respecting cluster boundaries (never splitting a cluster across superblocks).
    Exact under independent cluster null with C_eff ~ n_super >> 60 while keeping B=2000 fast.
    """
    uniq, inv = np.unique(cluster_ids, return_inverse=True)
    if len(uniq) <= n_super:
        return inv.astype(np.int32)
    sb_map = np.empty(len(uniq), dtype=np.int32)
    for i, cid in enumerate(uniq):
        h = hashlib.sha256(str(cid).encode("ascii")).digest()
        sb_map[i] = int.from_bytes(h[:4], "little") % n_super
    return sb_map[inv]


def effective_clusters(blk: np.ndarray) -> float:
    _, cnt = np.unique(blk, return_counts=True)
    w = cnt.astype(np.float64)
    return float((w.sum() ** 2) / np.sum(w ** 2))


def audit_harpe_model(
    name: str,
    p_cal: np.ndarray,
    p_dev: np.ndarray,
    y_cal: np.ndarray,
    y_dev: np.ndarray,
    y_dev_r1: np.ndarray,
    y_dev_r2: np.ndarray,
    S_cal: np.ndarray,
    S_dev: np.ndarray,
    X1_cal: np.ndarray,
    X1_dev: np.ndarray,
    X2_dev: np.ndarray,
    pairs_19: list[tuple[int, int]],
    sb_dev: np.ndarray,
    seed: int,
) -> dict:
    # Floor 0: monotone isotonic recalibration strictly on CAL
    iso = IsotonicRegression(out_of_bounds="clip").fit(p_cal, y_cal)
    eta0_cal = iso.predict(p_cal)
    eta0_dev = iso.predict(p_dev)
    r2_cal_0 = r2_score(y_cal, eta0_cal)
    r2_dev_0 = r2_score(y_dev, eta0_dev)

    # Floor 1A: 12-df composition cubic strictly on CAL
    F1_cal = floor1a_composition_features(S_cal)
    F1_dev = floor1a_composition_features(S_dev)
    mu1, sd1 = F1_cal.mean(0), F1_cal.std(0) + 1e-8
    Z1_cal = np.column_stack([np.ones(len(y_cal)), (F1_cal - mu1) / sd1])
    Z1_dev = np.column_stack([np.ones(len(y_dev)), (F1_dev - mu1) / sd1])
    d1_cal, d1_dev = ridge_fit_pred(Z1_cal, y_cal - eta0_cal, Z1_dev, lam=10.0)
    eta1_cal = eta0_cal + d1_cal
    eta1_dev = eta0_dev + d1_dev
    r2_cal_1 = r2_score(y_cal, eta1_cal)
    r2_dev_1 = r2_score(y_dev, eta1_dev)

    # Floor 2: Order-1 (19 DPR positions, 57 df) fit strictly on CAL
    Z2_cal = np.column_stack([np.ones(len(y_cal)), X1_cal])
    Z2_dev = np.column_stack([np.ones(len(y_dev)), X1_dev])
    d2_cal, d2_dev = ridge_fit_pred(Z2_cal, y_cal - eta1_cal, Z2_dev, lam=10.0)
    eta2_cal = eta1_cal + d2_cal
    eta2_dev = eta1_dev + d2_dev
    r2_cal_2 = r2_score(y_cal, eta2_cal)
    r2_dev_2 = r2_score(y_dev, eta2_dev)

    # Cluster-robust Floor-2 Order-1 test on DEV (post Floor 1A residuals)
    r1_dev = y_dev - eta1_dev
    g_o1 = np.repeat(np.arange(19, dtype=np.int32), 3)
    res_f2 = cluster_group_score_test(X1_dev, r1_dev, sb_dev, g_o1, B=2000, seed=seed + 1)
    top_f2 = sorted(
        [(17 + i, float(res_f2["T_obs"][i]), float(res_f2["p_adj"][i])) for i in range(19) if res_f2["p_adj"][i] <= 0.05],
        key=lambda t: -t[1],
    )

    # Cluster-robust Floor-3 Order-2 test on DEV (all C(19,2)=171 pairs, post Floor 2 residuals)
    r2_dev = y_dev - eta2_dev
    g_o2 = np.repeat(np.arange(len(pairs_19), dtype=np.int32), 9)
    res_f3 = cluster_group_score_test(X2_dev, r2_dev, sb_dev, g_o2, B=2000, seed=seed + 2)
    top_f3 = sorted(
        [
            (17 + pairs_19[i][0], 17 + pairs_19[i][1], float(res_f3["T_obs"][i]), float(res_f3["p_adj"][i]))
            for i in range(len(pairs_19))
            if res_f3["p_adj"][i] <= 0.05
        ],
        key=lambda t: -t[2],
    )
    # Biological contrast: adjacent dinucleotides (sep=1) vs non-adjacent long-range pairs (sep>=2)
    seps = np.array([b - a for a, b in pairs_19])
    t_f3 = np.asarray(res_f3["T_obs"])
    n_adj_sig = sum(1 for a, b, _, _ in top_f3 if (b - a) == 1)
    n_long_sig = sum(1 for a, b, _, _ in top_f3 if (b - a) >= 2)

    # Contiguous-block 5-fold Nested-CV Sparse Residual Boosters (Steer 29 verified!)
    sig2_1 = float(np.var(r1_dev, ddof=1))
    sig2_2 = float(np.var(r2_dev, ddof=1))
    X_pool_f23 = np.hstack([X1_dev, X2_dev])
    b_o1 = nested_cv_sparse_booster(X1_dev, y_dev, eta1_dev, sb_dev, family="gaussian", n_folds=5, sigma2=sig2_1, alpha_screen=0.05)
    b_f23 = nested_cv_sparse_booster(X_pool_f23, y_dev, eta1_dev, sb_dev, family="gaussian", n_folds=5, sigma2=sig2_1, alpha_screen=0.05)
    b_f3_only = nested_cv_sparse_booster(X2_dev, y_dev, eta2_dev, sb_dev, family="gaussian", n_folds=5, sigma2=sig2_2, alpha_screen=0.05)

    # Replicate concordance check: run Order-1 + Order-2 Booster independently on rep1 & rep2!
    b_r1 = nested_cv_sparse_booster(X1_dev, y_dev_r1, eta1_dev, sb_dev, family="gaussian", n_folds=5, sigma2=float(np.var(y_dev_r1 - eta1_dev, ddof=1)), alpha_screen=0.05)
    b_r2 = nested_cv_sparse_booster(X1_dev, y_dev_r2, eta1_dev, sb_dev, family="gaussian", n_folds=5, sigma2=float(np.var(y_dev_r2 - eta1_dev, ddof=1)), alpha_screen=0.05)

    # Floor-1 share: fraction of total gain above Floor 0 captured by Floor 1A
    df1 = max(0.0, r2_dev_1 - r2_dev_0)
    dtot = max(0.0, float(b_f23["boosted"]) - r2_dev_0)
    floor1_share = round(df1 / max(dtot, 1e-12), 4) if dtot > 0 else 1.0

    # Power certificate
    deff = post_f2_score_deff(X1_dev, r2_dev, sb_dev)
    n_eff_p90 = float(len(y_dev) / max(deff["deff_p90"], 1.0))

    return {
        "model": name,
        "n_cal": len(y_cal),
        "n_dev": len(y_dev),
        "n_superblocks": int(len(np.unique(sb_dev))),
        "c_eff_dev": round(effective_clusters(sb_dev), 2),
        "r2_cal": {
            "raw_corr_r": round(float(np.corrcoef(p_cal, y_cal)[0, 1]), 5),
            "eta0": round(r2_cal_0, 5),
            "eta1a": round(r2_cal_1, 5),
            "eta2": round(r2_cal_2, 5),
        },
        "r2_dev": {
            "raw_corr_r": round(float(np.corrcoef(p_dev, y_dev)[0, 1]), 5),
            "eta0": round(r2_dev_0, 5),
            "eta1a": round(r2_dev_1, 5),
            "eta2": round(r2_dev_2, 5),
        },
        "clears_r2_cal_0_15": bool(r2_cal_0 >= 0.15),
        "floor2_order1_dpr_17_35": {
            "p_min": round(float(res_f2["p_min"]), 5),
            "max_T_obs": round(float(np.max(res_f2["T_obs"])), 2),
            "lambda_hat": round(float(res_f2["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(top_f2),
            "top_flagged": [{"tss_pos": p, "T_obs": round(t, 2), "p_adj": round(pa, 4)} for p, t, pa in top_f2[:10]],
        },
        "floor3_order2_all_171_pairs": {
            "n_pairs": len(pairs_19),
            "p_min": round(float(res_f3["p_min"]), 5),
            "max_T_obs": round(float(np.max(res_f3["T_obs"])), 2),
            "lambda_hat": round(float(res_f3["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(top_f3),
            "n_adjacent_sep1_flagged": n_adj_sig,
            "n_longrange_sep_ge2_flagged": n_long_sig,
            "mean_T_sep1": round(float(t_f3[seps == 1].mean()), 2),
            "mean_T_sep_ge2": round(float(t_f3[seps >= 2].mean()), 2),
            "top_flagged": [
                {"tss_pos_i": a, "tss_pos_j": b, "sep": b - a, "T_obs": round(t, 2), "p_adj": round(pa, 4)}
                for a, b, t, pa in top_f3[:15]
            ],
        },
        "nested_cv_booster": {
            "above_floor1a_o1_only": {
                "base": round(float(b_o1["base"]), 6),
                "boosted": round(float(b_o1["boosted"]), 6),
                "delta_r2": round(float(b_o1["delta"]), 6),
                "n_selected_per_fold": b_o1["n_selected_per_fold"],
            },
            "above_floor1a_f23_pool": {
                "base": round(float(b_f23["base"]), 6),
                "boosted": round(float(b_f23["boosted"]), 6),
                "delta_r2": round(float(b_f23["delta"]), 6),
                "n_selected_per_fold": b_f23["n_selected_per_fold"],
            },
            "above_floor2_f3_only_pure_epistasis": {
                "base": round(float(b_f3_only["base"]), 6),
                "boosted": round(float(b_f3_only["boosted"]), 6),
                "delta_r2": round(float(b_f3_only["delta"]), 6),
                "n_selected_per_fold": b_f3_only["n_selected_per_fold"],
            },
            "floor1_share": floor1_share,
            "clears_floor1_share_lt_090": bool(floor1_share < 0.90),
            "clears_booster_0005": bool(b_f23["delta"] >= 0.005),
            "clears_pure_epistasis_f3_0005": bool(b_f3_only["delta"] >= 0.005),
        },
        "replicate_concordance_guard": {
            "corr_rep1_rep2_dev": round(float(np.corrcoef(y_dev_r1, y_dev_r2)[0, 1]), 5),
            "rep1_o1_booster_delta_r2": round(float(b_r1["delta"]), 6),
            "rep2_o1_booster_delta_r2": round(float(b_r2["delta"]), 6),
        },
        "power_certificate_dev": {
            "post_f2_score_deff_median": round(float(deff["deff_median"]), 4),
            "post_f2_score_deff_p90": round(float(deff["deff_p90"]), 4),
            "n_eff_dev_p90": round(n_eff_p90, 1),
        },
        "_eta0_dev": eta0_dev,
        "_eta1_dev": eta1_dev,
    }


def audit_procap_secondary() -> dict:
    """Secondary (Non-Gating, Order-1 Only) Endogenous ENCODE K562 PRO-cap on CAL (chr10) -> DEV (chr8)."""
    d = np.load(PROCAP_NPZ, allow_pickle=False)
    bw_p = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF994CSC.bigWig"))
    bw_m = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF253HUA.bigWig"))

    def get_y(chrs, starts, ends):
        vals = []
        for c, s, e in zip(chrs, starts, ends):
            # FIRST STATEMENT: strict CAL/DEV chrom guard (chr10 or chr8 ONLY!)
            c_str = str(c)
            if c_str not in ("chr10", "chr8"):
                continue
            v = abs(bw_p.stats(c_str, int(s), int(e), type="sum")[0] or 0.0) + abs(
                bw_m.stats(c_str, int(s), int(e), type="sum")[0] or 0.0
            )
            vals.append(math.log1p(v))
        return np.array(vals, dtype=np.float64)

    y_cal = get_y(d["cal_chr"], d["cal_start"], d["cal_end"])
    y_dev = get_y(d["dev_chr"], d["dev_start"], d["dev_end"])
    bw_p.close()
    bw_m.close()

    # Load chr8 ONLY for 21-bp peak-center order-1 sequence audit on DEV
    buf, in_c = [], False
    with gzip.open(HG38_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if in_c:
                    break
                in_c = (line[1:].split()[0] == "chr8")
            elif in_c:
                buf.append(line.strip().upper())
    chr8 = "".join(buf)
    w21_dev, keep = [], []
    for i, m in enumerate(d["dev_mid"]):
        w = chr8[int(m) - 10 : int(m) + 11]
        if len(w) == 21 and set(w) <= {"A", "C", "G", "T"}:
            w21_dev.append(w)
            keep.append(i)
    keep = np.array(keep, dtype=np.int32)
    y_dev = y_dev[keep]
    pf_dev = d["dev_puffin"][keep].astype(np.float64)
    pcn_dev = d["dev_procapnet"][keep].astype(np.float64)
    blk_dev = d["dev_mb"][keep]
    X1_dev = order1_design(encode_seqs(w21_dev))
    g_o1 = np.repeat(np.arange(21, dtype=np.int32), 3)

    pf_cal = d["cal_puffin"].astype(np.float64)
    pcn_cal = d["cal_procapnet"].astype(np.float64)

    iso_pf = IsotonicRegression(out_of_bounds="clip").fit(pf_cal, y_cal)
    iso_pcn = IsotonicRegression(out_of_bounds="clip").fit(pcn_cal, y_cal)
    e0_pf_dev = iso_pf.predict(pf_dev)
    e0_pcn_dev = iso_pcn.predict(pcn_dev)

    res_pf_f2 = cluster_group_score_test(X1_dev, y_dev - e0_pf_dev, blk_dev, g_o1, B=2000, seed=3901)
    res_pcn_f2 = cluster_group_score_test(X1_dev, y_dev - e0_pcn_dev, blk_dev, g_o1, B=2000, seed=3902)
    d_loss = (y_dev - e0_pcn_dev) ** 2 - (y_dev - e0_pf_dev) ** 2
    res_dd = cluster_group_score_test(np.ones((len(d_loss), 1)), d_loss, blk_dev, np.array([0], dtype=np.int32), B=2000, seed=3903)

    return {
        "arm": "Secondary_ENCODE_K562_PROcap_chr8_DEV_Order1_Only",
        "gating": False,
        "n_cal_chr10": len(y_cal),
        "n_dev_chr8": len(y_dev),
        "n_dev_mb_blocks": int(len(np.unique(blk_dev))),
        "puffin": {
            "r2_cal_eta0": round(r2_score(y_cal, iso_pf.predict(pf_cal)), 5),
            "r2_dev_eta0": round(r2_score(y_dev, e0_pf_dev), 5),
            "floor2_o1_p_min": round(float(res_pf_f2["p_min"]), 5),
            "floor2_o1_n_flagged": int(np.sum(res_pf_f2["p_adj"] <= 0.05)),
        },
        "procapnet_fold3_heldout_chr8": {
            "r2_cal_eta0": round(r2_score(y_cal, iso_pcn.predict(pcn_cal)), 5),
            "r2_dev_eta0": round(r2_score(y_dev, e0_pcn_dev), 5),
            "floor2_o1_p_min": round(float(res_pcn_f2["p_min"]), 5),
            "floor2_o1_n_flagged": int(np.sum(res_pcn_f2["p_adj"] <= 0.05)),
        },
        "paired_dd_loss_ProCapNet_vs_Puffin": {
            "delta_r2_pcn_minus_puffin": round(r2_score(y_dev, e0_pcn_dev) - r2_score(y_dev, e0_pf_dev), 5),
            "T_obs": round(float(res_dd["T_obs"][0]), 2),
            "p_val": round(float(res_dd["p_min"]), 5),
        },
    }


def main():
    t0 = time.time()
    print("Loading Habitat #3 HARPE CAL & DEV predictions (VAL_DEV & VAULT_FINAL sealed)...", flush=True)
    d = np.load(HARPE_NPZ, allow_pickle=False)
    cal_seqs = [str(s) for s in d["cal_seqs"]]
    dev_seqs = [str(s) for s in d["dev_seqs"]]
    y_cal = d["y_cal"].astype(np.float64)
    y_dev = d["y_dev"].astype(np.float64)
    y_dev_r1 = d["y_dev_r1"].astype(np.float64)
    y_dev_r2 = d["y_dev_r2"].astype(np.float64)
    sb_dev = map_clusters_to_superblocks(d["dev_cls"], n_super=500)

    # Select canonical readout for each model STRICTLY on CAL (never DEV!)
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
    print(f"  CAL-selected readouts: Puffin={pf_best_key}, ProCapNet={pcn_best_key}", flush=True)

    S_cal = encode_seqs(cal_seqs)
    S_dev = encode_seqs(dev_seqs)
    X1_cal = order1_design(S_cal)
    X1_dev = order1_design(S_dev)
    X2_dev, pairs_19 = order2_design(S_dev, min_sep=1)

    print("Auditing Puffin on HARPE DPR DEV (121,930 seqs, 171 pairs, B=2000)...", flush=True)
    card_pf = audit_harpe_model(
        f"Puffin ({pf_best_key})", pf_cands[pf_best_key][0], pf_cands[pf_best_key][1],
        y_cal, y_dev, y_dev_r1, y_dev_r2, S_cal, S_dev, X1_cal, X1_dev, X2_dev, pairs_19, sb_dev, seed=3100,
    )
    print("Auditing ProCapNet fold_3 on HARPE DPR DEV (121,930 seqs, 171 pairs, B=2000)...", flush=True)
    card_pcn = audit_harpe_model(
        f"ProCapNet_fold3 ({pcn_best_key})", pcn_cands[pcn_best_key][0], pcn_cands[pcn_best_key][1],
        y_cal, y_dev, y_dev_r1, y_dev_r2, S_cal, S_dev, X1_cal, X1_dev, X2_dev, pairs_19, sb_dev, seed=3200,
    )

    # Paired dd-audit: ProCapNet fold_3 vs Puffin
    e_pf = (y_dev - card_pf["_eta0_dev"]) ** 2
    e_pcn = (y_dev - card_pcn["_eta0_dev"]) ** 2
    d_loss = e_pcn - e_pf
    res_dd_loss = cluster_group_score_test(np.ones((len(d_loss), 1)), d_loss, sb_dev, np.array([0], dtype=np.int32), B=2000, seed=3301)

    diff_r = (y_dev - card_pcn["_eta0_dev"]) - (y_dev - card_pf["_eta0_dev"])
    g_o1 = np.repeat(np.arange(19, dtype=np.int32), 3)
    res_dd_o1 = cluster_group_score_test(X1_dev, diff_r, sb_dev, g_o1, B=2000, seed=3302)
    top_dd_o1 = sorted(
        [(17 + i, float(res_dd_o1["T_obs"][i]), float(res_dd_o1["p_adj"][i])) for i in range(19) if res_dd_o1["p_adj"][i] <= 0.05],
        key=lambda t: -t[1],
    )
    g_o2 = np.repeat(np.arange(len(pairs_19), dtype=np.int32), 9)
    res_dd_o2 = cluster_group_score_test(X2_dev, diff_r, sb_dev, g_o2, B=2000, seed=3303)
    top_dd_o2 = sorted(
        [
            (17 + pairs_19[i][0], 17 + pairs_19[i][1], float(res_dd_o2["T_obs"][i]), float(res_dd_o2["p_adj"][i]))
            for i in range(len(pairs_19))
            if res_dd_o2["p_adj"][i] <= 0.05
        ],
        key=lambda t: -t[2],
    )

    # dd-Booster strictly above the BETTER single model (selected strictly on CAL!)
    better_is_pcn = card_pcn["r2_cal"]["eta0"] >= card_pf["r2_cal"]["eta0"]
    better_card = card_pcn if better_is_pcn else card_pf
    other_eta0 = card_pf["_eta0_dev"] if better_is_pcn else card_pcn["_eta0_dev"]
    better_eta1 = better_card["_eta1_dev"]
    X_dd_pool = np.column_stack([other_eta0 - better_card["_eta0_dev"], X1_dev, X2_dev])
    dd_boost = nested_cv_sparse_booster(
        X_dd_pool, y_dev, better_eta1, sb_dev, family="gaussian", n_folds=5,
        sigma2=float(np.var(y_dev - better_eta1, ddof=1)), alpha_screen=0.05,
    )

    for c in (card_pf, card_pcn):
        c.pop("_eta0_dev", None)
        c.pop("_eta1_dev", None)

    # Gate B verdict on Habitat #3 Primary (HARPE DPR):
    # Evaluated on the stronger CAL-clearing primary model (and both models reported cleanly)
    best_model_card = card_pcn if better_is_pcn else card_pf
    c1 = bool(best_model_card["clears_r2_cal_0_15"])
    c2 = bool(best_model_card["power_certificate_dev"]["n_eff_dev_p90"] >= 2000.0)
    c3_sig = bool(
        best_model_card["floor2_order1_dpr_17_35"]["p_min"] <= 0.05
        or best_model_card["floor3_order2_all_171_pairs"]["p_min"] <= 0.05
        or res_dd_loss["p_min"] <= 0.05
    )
    c3_f1 = bool(best_model_card["nested_cv_booster"]["clears_floor1_share_lt_090"])
    c4 = bool(best_model_card["nested_cv_booster"]["clears_booster_0005"])
    hab3_pass = bool(c1 and c2 and c3_sig and c3_f1 and c4)

    print("Running Secondary ENCODE K562 PRO-cap chr8 DEV audit (Order-1 only)...", flush=True)
    sec_procap = audit_procap_secondary()

    report = {
        "habitat": "Habitat #3 — Transcription Initiation (Primary: HARPE DPR DEV; Secondary: ENCODE K562 PRO-cap chr8 DEV)",
        "declared_cal_fit_dev_eval_only": True,
        "declared_val_dev_and_vault_final_untouched": True,
        "primary_harpe_dpr": {
            "cal_selected_readouts": {"puffin": pf_best_key, "procapnet_fold3": pcn_best_key},
            "better_single_model_on_cal": best_model_card["model"],
            "puffin_card": card_pf,
            "procapnet_fold3_card": card_pcn,
            "paired_dd_ProCapNet_vs_Puffin": {
                "dd_loss": {
                    "mse_puffin": round(float(e_pf.mean()), 6),
                    "mse_procapnet": round(float(e_pcn.mean()), 6),
                    "delta_r2_pcn_minus_puffin": round(card_pcn["r2_dev"]["eta0"] - card_pf["r2_dev"]["eta0"], 5),
                    "T_obs": round(float(res_dd_loss["T_obs"][0]), 2),
                    "p_val": round(float(res_dd_loss["p_min"]), 5),
                },
                "dd_resid_order1": {
                    "p_min": round(float(res_dd_o1["p_min"]), 5),
                    "max_T_obs": round(float(np.max(res_dd_o1["T_obs"])), 2),
                    "n_flagged_fwer_005": len(top_dd_o1),
                    "top_flagged": [{"tss_pos": p, "T_obs": round(t, 2), "p_adj": round(pa, 4)} for p, t, pa in top_dd_o1[:10]],
                },
                "dd_resid_order2": {
                    "p_min": round(float(res_dd_o2["p_min"]), 5),
                    "max_T_obs": round(float(np.max(res_dd_o2["T_obs"])), 2),
                    "n_flagged_fwer_005": len(top_dd_o2),
                    "top_flagged": [
                        {"tss_pos_i": a, "tss_pos_j": b, "sep": b - a, "T_obs": round(t, 2), "p_adj": round(pa, 4)}
                        for a, b, t, pa in top_dd_o2[:12]
                    ],
                },
                "nested_cv_dd_booster_above_better_single_model": {
                    "base_r2": round(float(dd_boost["base"]), 6),
                    "boosted_r2": round(float(dd_boost["boosted"]), 6),
                    "delta_r2": round(float(dd_boost["delta"]), 6),
                    "n_selected_per_fold": dd_boost["n_selected_per_fold"],
                },
            },
            "gate_b_check": {
                "cond1_r2_cal_ge_015": c1,
                "cond2_n_eff_ge_2000": c2,
                "cond3_fwer_sig": c3_sig,
                "cond3_floor1_share_lt_090": c3_f1,
                "cond4_booster_delta_r2_ge_0005": c4,
                "HABITAT_3_GATE_B_PASS": hab3_pass,
            },
        },
        "secondary_encode_k562_procap": sec_procap,
        "HABITAT_3_GATE_B_PASS": hab3_pass,
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
