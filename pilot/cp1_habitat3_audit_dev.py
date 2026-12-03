#!/usr/bin/env python3
"""CP1-T1 Habitat #3 4-Floor Residual Audit & Paired dd-Audit (DEV ONLY; VAL_DEV & VAULT_FINAL SEALED):
  - Primary Arm: HARPE DPR (Vo Ngoc et al. 2020), CAL (30,250) -> DEV (121,930), Puffin vs ProCapNet fold_3.
  - Secondary Arm (Order-1 only): Endogenous ENCODE K562 PRO-cap, CAL (chr10) -> DEV (chr8), Puffin vs ProCapNet fold_3.

Uses src/weft_audit/cluster_test.py FROZEN at 4ea8151, SequentialFloorModel, compute_power_certificate,
and Steer-29-verified contiguous-block nested_cv_sparse_booster.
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
    cluster_wild_bootstrap_order1,
    cluster_wild_bootstrap_order2,
    compute_power_certificate,
    dd_loss_wild_bootstrap,
    dd_resid_wild_bootstrap,
    encode_seqs,
    glm_residuals_weights,
    make_quantile_strata,
    nested_cv_sparse_booster,
    order1_design,
)

HARPE_NPZ = ROOT / "data/raw/harpe/cp1_harpe_cal_dev_preds.npz"
PROCAP_NPZ = ROOT / "data/raw/procap/cp1_procap_cal_dev_preds.npz"
HG38_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
OUT_JSON = ROOT / "results/cp1_habitat3_harpe_dev.json"


def tuple_seed(*parts) -> int:
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little") % (2 ** 31 - 1)


def r2_score(y: np.ndarray, yhat: np.ndarray) -> float:
    return float(1.0 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2))


def build_order2_design(X_int: np.ndarray, pairs: list[tuple[int, int]]) -> np.ndarray:
    N = X_int.shape[0]
    out = np.empty((N, 9 * len(pairs)), dtype=np.float32)
    c = 0
    for i, j in pairs:
        xi = X_int[:, i]
        xj = X_int[:, j]
        for a in range(3):
            mi = (xi == a)
            for b in range(3):
                out[:, c] = (mi & (xj == b)).astype(np.float32)
                c += 1
    return out


def map_clusters_to_superblocks(cluster_ids: np.ndarray, n_super: int = 500) -> np.ndarray:
    """Deterministically group independent seq_cluster IDs into n_super balanced cluster-respecting
    macro-blocks (never splitting any seq_cluster across blocks). Exact under independent cluster null
    with C_eff ~ n_super >> 60 while keeping B=2000 fast across N=121,930.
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
    sb_cal: np.ndarray,
    sb_dev: np.ndarray,
    X1_dev: np.ndarray,
    X2_dev_all: np.ndarray,
    pairs_19: list[tuple[int, int]],
    seed_tag: str,
) -> dict:
    # Fit Sequential 4-Floor model (Floors 0 -> 1A -> 2) STRICTLY on CAL with block-grouped ridge CV
    m = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor1b=False, enable_floor2=True)
    m.fit(p_cal, y_cal, S_cal, blocks_cal=sb_cal)
    fl_cal = m.predict_floors(p_cal, S_cal)
    fl_dev = m.predict_floors(p_dev, S_dev)
    strata_dev = make_quantile_strata(fl_dev["eta0"], n_bins=10)

    r2_cal = {
        "raw_corr_r": round(float(np.corrcoef(p_cal, y_cal)[0, 1]), 5),
        "eta0": round(r2_score(y_cal, fl_cal["eta0"]), 5),
        "eta1a": round(r2_score(y_cal, fl_cal["eta1a"]), 5),
        "eta2": round(r2_score(y_cal, fl_cal["eta2"]), 5),
    }
    r2_dev = {
        "raw_corr_r": round(float(np.corrcoef(p_dev, y_dev)[0, 1]), 5),
        "eta0": round(r2_score(y_dev, fl_dev["eta0"]), 5),
        "eta1a": round(r2_score(y_dev, fl_dev["eta1a"]), 5),
        "eta2": round(r2_score(y_dev, fl_dev["eta2"]), 5),
    }

    # Floor-2 Order-1 scan on post-(0+1A) residuals across all 19 DPR positions (+17..+35)
    _, u1a, w1a = glm_residuals_weights(y_dev, fl_dev["eta1a"], "gaussian", sigma2=m.sigma2_)
    res_f2 = cluster_wild_bootstrap_order1(
        S_dev, u1a, w1a, sb_dev, strata=strata_dev, B=2000,
        seed=tuple_seed(seed_tag, name, "f2"),
    )
    f2_flagged = [
        {"tss_pos": int(17 + k), "T_obs": round(float(res_f2["T_obs"][k]), 2), "p_adj_wy": round(float(res_f2["p_adj_wy"][k]), 4)}
        for k in range(19)
        if res_f2["p_adj_wy"][k] <= 0.05
    ]
    f2_flagged.sort(key=lambda d: -d["T_obs"])

    # Floor-3 Order-2 scan on post-(0+1A+2) residuals across all C(19,2) = 171 DPR pairs
    _, u2, w2 = glm_residuals_weights(y_dev, fl_dev["eta2"], "gaussian", sigma2=m.sigma2_)
    res_f3 = cluster_wild_bootstrap_order2(
        S_dev, u2, w2, sb_dev, strata=strata_dev, pairs=pairs_19, B=2000,
        seed=tuple_seed(seed_tag, name, "f3"), project_full_order1=True,
    )
    f3_flagged = [
        {
            "tss_pos_i": int(17 + i),
            "tss_pos_j": int(17 + j),
            "sep": int(j - i),
            "T_obs": round(float(res_f3["T_obs"][idx]), 2),
            "p_adj_wy": round(float(res_f3["p_adj_wy"][idx]), 4),
        }
        for idx, (i, j) in enumerate(pairs_19)
        if res_f3["p_adj_wy"][idx] <= 0.05
    ]
    f3_flagged.sort(key=lambda d: -d["T_obs"])
    seps = np.array([j - i for i, j in pairs_19])
    t_f3 = np.asarray(res_f3["T_obs"])

    # Contiguous-block 5-fold Nested-CV Sparse Residual Boosters (Steer 29 verified!)
    # (a) o1_only (57 cols above Floor 1A)
    # (b) f23_short (57 o1 + sep<=4 o2 = 57 + 66*9 = 651 cols above Floor 1A)
    # (c) f3_only_short (66*9 = 594 o2 cols strictly above Floor 2 -> pure pairwise epistasis!)
    short_idx = [idx for idx, (i, j) in enumerate(pairs_19) if (j - i) <= 4]
    col_mask = np.zeros(len(pairs_19) * 9, dtype=np.bool_)
    for idx in short_idx:
        col_mask[9 * idx : 9 * (idx + 1)] = True
    X2_short = X2_dev_all[:, col_mask]
    X_pool_f23 = np.hstack([X1_dev, X2_short])

    b_o1 = nested_cv_sparse_booster(
        X1_dev, y_dev, fl_dev["eta1a"], sb_dev, family="gaussian", n_folds=5,
        sigma2=m.sigma2_, alpha_screen=0.05,
    )
    b_f23 = nested_cv_sparse_booster(
        X_pool_f23, y_dev, fl_dev["eta1a"], sb_dev, family="gaussian", n_folds=5,
        sigma2=m.sigma2_, alpha_screen=0.05,
    )
    b_f3_only = nested_cv_sparse_booster(
        X2_short, y_dev, fl_dev["eta2"], sb_dev, family="gaussian", n_folds=5,
        sigma2=m.sigma2_, alpha_screen=0.05,
    )

    # Replicate concordance guard: run Order-1 Booster independently on rep1 & rep2!
    b_r1 = nested_cv_sparse_booster(
        X1_dev, y_dev_r1, fl_dev["eta1a"], sb_dev, family="gaussian", n_folds=5,
        sigma2=float(np.var(y_dev_r1 - fl_dev["eta1a"], ddof=1)), alpha_screen=0.05,
    )
    b_r2 = nested_cv_sparse_booster(
        X1_dev, y_dev_r2, fl_dev["eta1a"], sb_dev, family="gaussian", n_folds=5,
        sigma2=float(np.var(y_dev_r2 - fl_dev["eta1a"], ddof=1)), alpha_screen=0.05,
    )

    # Gate B Condition 3: Floor1_share = dR2(0 -> 1A) / (dR2(0 -> 1A) + max(0, Booster_CV delta))
    df1 = max(0.0, r2_dev["eta1a"] - r2_dev["eta0"])
    dboost = max(0.0, float(b_f23["delta"]))
    denom_f1 = df1 + dboost
    floor1_share = round(df1 / denom_f1, 4) if denom_f1 > 1e-8 else None

    # Committed Check-8 Power Certificate (Steer 30 item 5)
    pcert_f2 = compute_power_certificate(
        S_dev, y_dev - fl_dev["eta2"], sb_dev, mode="order1", crit_95=float(res_f2["crit_95"]), n_cells=19,
    )
    pcert_f3 = compute_power_certificate(
        S_dev, y_dev - fl_dev["eta2"], sb_dev, mode="order2", crit_95=float(res_f3["crit_95"]), n_cells=len(pairs_19),
    )

    return {
        "model": name,
        "n_cal": len(y_cal),
        "n_dev": len(y_dev),
        "n_cluster_respecting_macroblocks": int(len(np.unique(sb_dev))),
        "c_eff_dev": round(effective_clusters(sb_dev), 2),
        "r2_cal": r2_cal,
        "r2_dev": r2_dev,
        "clears_r2_cal_0_15": bool(r2_cal["eta0"] >= 0.15),
        "floor2_order1_dpr_17_35": {
            "p_min": round(float(res_f2["p_min"]), 5),
            "max_T_obs": round(float(res_f2["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f2["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(f2_flagged),
            "top_flagged": f2_flagged[:10],
        },
        "floor3_order2_all_171_pairs": {
            "n_pairs": len(pairs_19),
            "p_min": round(float(res_f3["p_min"]), 5),
            "max_T_obs": round(float(res_f3["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f3["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(f3_flagged),
            "n_adjacent_sep1_flagged": sum(1 for d in f3_flagged if d["sep"] == 1),
            "n_longrange_sep_ge2_flagged": sum(1 for d in f3_flagged if d["sep"] >= 2),
            "mean_T_sep1": round(float(t_f3[seps == 1].mean()), 2),
            "mean_T_sep_ge2": round(float(t_f3[seps >= 2].mean()), 2),
            "top_flagged": f3_flagged[:15],
        },
        "nested_cv_booster": {
            "above_floor1a_o1_only": b_o1,
            "above_floor1a_f23_pool": b_f23,
            "above_floor2_f3_only_pure_epistasis": b_f3_only,
            "floor1_share": floor1_share,
            "clears_floor1_share_lt_090": bool(floor1_share is not None and floor1_share < 0.90),
            "clears_booster_0005": bool(b_f23["delta"] >= 0.005),
            "clears_pure_epistasis_f3_0005": bool(b_f3_only["delta"] >= 0.005),
        },
        "replicate_concordance_guard": {
            "corr_rep1_rep2_dev": round(float(np.corrcoef(y_dev_r1, y_dev_r2)[0, 1]), 5),
            "rep1_o1_booster_delta_r2": b_r1["delta"],
            "rep2_o1_booster_delta_r2": b_r2["delta"],
        },
        "power_certificate_dev": {"order1": pcert_f2, "order2": pcert_f3},
        "_fl_dev": fl_dev,
        "_sigma2": m.sigma2_,
    }


def audit_procap_secondary(seed_tag: str) -> dict:
    """Secondary (Non-Gating, Order-1 Only) Endogenous ENCODE K562 PRO-cap on CAL (chr10) -> DEV (chr8)."""
    d = np.load(PROCAP_NPZ, allow_pickle=False)
    bw_p = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF994CSC.bigWig"))
    bw_m = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF253HUA.bigWig"))

    def get_y(chrs, starts, ends):
        vals = []
        for c, s, e in zip(chrs, starts, ends):
            c_str = str(c)
            # FIRST STATEMENT: strict CAL/DEV chrom guard (chr10 or chr8 ONLY; excludes chr9 VAULT!)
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

    # Load chr10 & chr8 ONLY for 21-bp peak-center sequences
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
                cur = name if name in ("chr10", "chr8") else None
                buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
    if cur is not None and cur not in chroms:
        chroms[cur] = "".join(buf)

    def extract_w21(c_name, mids):
        seq_c = chroms[c_name]
        w_list, keep = [], []
        for i, m in enumerate(mids):
            w = seq_c[int(m) - 10 : int(m) + 11]
            if len(w) == 21 and set(w) <= {"A", "C", "G", "T"}:
                w_list.append(w)
                keep.append(i)
        return encode_seqs(w_list), np.array(keep, dtype=np.int32)

    X_cal, k_cal = extract_w21("chr10", d["cal_mid"])
    X_dev, k_dev = extract_w21("chr8", d["dev_mid"])
    y_cal, y_dev = y_cal[k_cal], y_dev[k_dev]
    pf_cal, pf_dev = d["cal_puffin"][k_cal].astype(np.float64), d["dev_puffin"][k_dev].astype(np.float64)
    pcn_cal, pcn_dev = d["cal_procapnet"][k_cal].astype(np.float64), d["dev_procapnet"][k_dev].astype(np.float64)
    _, b_cal = np.unique(d["cal_mb"][k_cal], return_inverse=True)
    _, b_dev = np.unique(d["dev_mb"][k_dev], return_inverse=True)

    m_pf = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor1b=False, enable_floor2=True).fit(pf_cal, y_cal, X_cal, blocks_cal=b_cal)
    m_pcn = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor1b=False, enable_floor2=True).fit(pcn_cal, y_cal, X_cal, blocks_cal=b_cal)
    fl_pf_c, fl_pf_d = m_pf.predict_floors(pf_cal, X_cal), m_pf.predict_floors(pf_dev, X_dev)
    fl_pcn_c, fl_pcn_d = m_pcn.predict_floors(pcn_cal, X_cal), m_pcn.predict_floors(pcn_dev, X_dev)

    _, u_pf, w_pf = glm_residuals_weights(y_dev, fl_pf_d["eta1a"], "gaussian", sigma2=m_pf.sigma2_)
    _, u_pcn, w_pcn = glm_residuals_weights(y_dev, fl_pcn_d["eta1a"], "gaussian", sigma2=m_pcn.sigma2_)
    res_pf_f2 = cluster_wild_bootstrap_order1(X_dev, u_pf, w_pf, b_dev, strata=make_quantile_strata(fl_pf_d["eta0"], 8), B=2000, seed=tuple_seed(seed_tag, "sec_pf"))
    res_pcn_f2 = cluster_wild_bootstrap_order1(X_dev, u_pcn, w_pcn, b_dev, strata=make_quantile_strata(fl_pcn_d["eta0"], 8), B=2000, seed=tuple_seed(seed_tag, "sec_pcn"))

    loss_pcn = (y_dev - fl_pcn_d["eta0"]) ** 2
    loss_pf = (y_dev - fl_pf_d["eta0"]) ** 2
    res_dd = dd_loss_wild_bootstrap(loss_pcn, loss_pf, b_dev, B=2000, seed=tuple_seed(seed_tag, "sec_ddl"))

    return {
        "arm": "Secondary_ENCODE_K562_PROcap_chr8_DEV_Order1_Only",
        "gating": False,
        "n_cal_chr10": len(y_cal),
        "n_dev_chr8": len(y_dev),
        "n_dev_mb_blocks": int(len(np.unique(b_dev))),
        "puffin": {
            "r2_cal_eta0": round(r2_score(y_cal, fl_pf_c["eta0"]), 5),
            "r2_dev_eta0": round(r2_score(y_dev, fl_pf_d["eta0"]), 5),
            "floor2_o1_p_min": round(float(res_pf_f2["p_min"]), 5),
            "floor2_o1_n_flagged": int(np.sum(res_pf_f2["p_adj_wy"] <= 0.05)),
        },
        "procapnet_fold3_heldout_chr8": {
            "r2_cal_eta0": round(r2_score(y_cal, fl_pcn_c["eta0"]), 5),
            "r2_dev_eta0": round(r2_score(y_dev, fl_pcn_d["eta0"]), 5),
            "floor2_o1_p_min": round(float(res_pcn_f2["p_min"]), 5),
            "floor2_o1_n_flagged": int(np.sum(res_pcn_f2["p_adj_wy"] <= 0.05)),
        },
        "paired_dd_loss_ProCapNet_vs_Puffin": {
            "delta_r2_pcn_minus_puffin": round(r2_score(y_dev, fl_pcn_d["eta0"]) - r2_score(y_dev, fl_pf_d["eta0"]), 5),
            "T_obs": round(float(res_dd["T_obs"][0]), 2),
            "p_val": round(float(res_dd["p_min"]), 5),
        },
    }


def main():
    t0 = time.time()
    seed_tag = "weft-audit-cp1-t1-hab3-v1"
    print("Loading Habitat #3 HARPE CAL & DEV predictions (VAL_DEV & VAULT_FINAL sealed)...", flush=True)
    d = np.load(HARPE_NPZ, allow_pickle=False)
    cal_seqs = [str(s) for s in d["cal_seqs"]]
    dev_seqs = [str(s) for s in d["dev_seqs"]]
    y_cal = d["y_cal"].astype(np.float64)
    y_dev = d["y_dev"].astype(np.float64)
    y_dev_r1 = d["y_dev_r1"].astype(np.float64)
    y_dev_r2 = d["y_dev_r2"].astype(np.float64)
    sb_cal = map_clusters_to_superblocks(d["cal_cls"], n_super=200)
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
    X1_dev = order1_design(S_dev)
    pairs_19 = [(i, j) for i in range(19) for j in range(i + 1, 19)]
    X2_dev_all = build_order2_design(S_dev, pairs_19)

    print("Auditing Puffin on HARPE DPR DEV (121,930 seqs, 171 pairs, B=2000)...", flush=True)
    card_pf = audit_harpe_model(
        f"Puffin ({pf_best_key})", pf_cands[pf_best_key][0], pf_cands[pf_best_key][1],
        y_cal, y_dev, y_dev_r1, y_dev_r2, S_cal, S_dev, sb_cal, sb_dev, X1_dev, X2_dev_all, pairs_19, seed_tag,
    )
    print("Auditing ProCapNet fold_3 on HARPE DPR DEV (121,930 seqs, 171 pairs, B=2000)...", flush=True)
    card_pcn = audit_harpe_model(
        f"ProCapNet_fold3 ({pcn_best_key})", pcn_cands[pcn_best_key][0], pcn_cands[pcn_best_key][1],
        y_cal, y_dev, y_dev_r1, y_dev_r2, S_cal, S_dev, sb_cal, sb_dev, X1_dev, X2_dev_all, pairs_19, seed_tag,
    )

    # Paired dd-audit: ProCapNet fold_3 vs Puffin (exact frozen 4ea8151 dd_loss & dd_resid!)
    f0_pf = card_pf["_fl_dev"]["eta0"]
    f0_pcn = card_pcn["_fl_dev"]["eta0"]
    loss_pf = (y_dev - f0_pf) ** 2
    loss_pcn = (y_dev - f0_pcn) ** 2
    res_ddl = dd_loss_wild_bootstrap(loss_pcn, loss_pf, sb_dev, B=2000, seed=tuple_seed(seed_tag, "ddl"))
    w1 = np.ones(len(y_dev), dtype=np.float64)
    res_dd_o1 = dd_resid_wild_bootstrap(
        S_dev, y_dev - f0_pcn, w1, y_dev - f0_pf, w1, sb_dev, order=1, B=2000,
        seed=tuple_seed(seed_tag, "ddr1"),
    )
    top_dd_o1 = sorted(
        [{"tss_pos": int(17 + k), "T_obs": round(float(res_dd_o1["T_obs"][k]), 2), "p_adj_wy": round(float(res_dd_o1["p_adj_wy"][k]), 4)}
         for k in range(19) if res_dd_o1["p_adj_wy"][k] <= 0.05],
        key=lambda d_: -d_["T_obs"],
    )
    res_dd_o2 = dd_resid_wild_bootstrap(
        S_dev, y_dev - f0_pcn, w1, y_dev - f0_pf, w1, sb_dev, order=2, pairs=pairs_19, B=2000,
        seed=tuple_seed(seed_tag, "ddr2"),
    )
    top_dd_o2 = sorted(
        [{"tss_pos_i": int(17 + i), "tss_pos_j": int(17 + j), "sep": int(j - i),
          "T_obs": round(float(res_dd_o2["T_obs"][idx]), 2), "p_adj_wy": round(float(res_dd_o2["p_adj_wy"][idx]), 4)}
         for idx, (i, j) in enumerate(pairs_19) if res_dd_o2["p_adj_wy"][idx] <= 0.05],
        key=lambda d_: -d_["T_obs"],
    )

    # dd-Booster strictly above the BETTER single model (selected strictly on CAL!)
    better_is_pcn = card_pcn["r2_cal"]["eta0"] >= card_pf["r2_cal"]["eta0"]
    best_card = card_pcn if better_is_pcn else card_pf
    other_f0 = f0_pf if better_is_pcn else f0_pcn
    best_f0 = f0_pcn if better_is_pcn else f0_pf
    best_eta1 = best_card["_fl_dev"]["eta1a"]
    short_idx = [idx for idx, (i, j) in enumerate(pairs_19) if (j - i) <= 4]
    col_mask = np.zeros(len(pairs_19) * 9, dtype=np.bool_)
    for idx in short_idx:
        col_mask[9 * idx : 9 * (idx + 1)] = True
    X_dd_pool = np.column_stack([other_f0 - best_f0, X1_dev, X2_dev_all[:, col_mask]])
    dd_boost = nested_cv_sparse_booster(
        X_dd_pool, y_dev, best_eta1, sb_dev, family="gaussian", n_folds=5,
        sigma2=best_card["_sigma2"], alpha_screen=0.05,
    )

    for c in (card_pf, card_pcn):
        c.pop("_fl_dev", None)
        c.pop("_sigma2", None)

    # Strict ROADMAP.md §3 Gate B for Habitat #3 (synthetic plasmid HARPE DPR):
    # Condition 3 requires FWER-sig Floor 3 (strictly above Floors 0-2) AND/OR paired dd-loss/dd-resid (NOT Floor-2-only!).
    # Condition 4 requires Booster dR2 >= 0.005 strictly above Floors 0+1A+2 (pure Floor-3 epistasis) OR above better single model (dd-Booster).
    c1 = bool(best_card["clears_r2_cal_0_15"])
    c2 = bool(best_card["power_certificate_dev"]["order1"]["n_eff"] >= 2000.0)
    c3_sig = bool(
        best_card["floor3_order2_all_171_pairs"]["p_min"] <= 0.05
        or res_ddl["p_min"] <= 0.05
        or res_dd_o1["p_min"] <= 0.05
    )
    c3_f1 = bool(best_card["nested_cv_booster"]["clears_floor1_share_lt_090"])
    c4_pure_f3 = bool(best_card["nested_cv_booster"]["clears_pure_epistasis_f3_0005"])
    c4_dd = bool(dd_boost["delta"] >= 0.005)
    c4 = bool(c4_pure_f3 or c4_dd)
    hab3_pass = bool(c1 and c2 and c3_sig and c3_f1 and c4)

    print("Running Secondary ENCODE K562 PRO-cap chr8 DEV audit (Order-1 only)...", flush=True)
    sec_procap = audit_procap_secondary(seed_tag)

    report = {
        "habitat": "Habitat #3 — Transcription Initiation (Primary: HARPE DPR DEV; Secondary: ENCODE K562 PRO-cap chr8 DEV)",
        "seed_tag": seed_tag,
        "declared_cal_fit_dev_eval_only": True,
        "declared_val_dev_and_vault_final_untouched": True,
        "primary_harpe_dpr": {
            "cal_selected_readouts": {"puffin": pf_best_key, "procapnet_fold3": pcn_best_key},
            "better_single_model_on_cal": best_card["model"],
            "puffin_card": card_pf,
            "procapnet_fold3_card": card_pcn,
            "paired_dd_ProCapNet_vs_Puffin": {
                "dd_loss": {
                    "mse_puffin": round(float(loss_pf.mean()), 6),
                    "mse_procapnet": round(float(loss_pcn.mean()), 6),
                    "delta_r2_pcn_minus_puffin": round(card_pcn["r2_dev"]["eta0"] - card_pf["r2_dev"]["eta0"], 5),
                    "T_obs": round(float(res_ddl["T_obs"][0]), 2),
                    "p_val": round(float(res_ddl["p_min"]), 5),
                },
                "dd_resid_order1": {
                    "p_min": round(float(res_dd_o1["p_min"]), 5),
                    "max_T_obs": round(float(res_dd_o1["max_T_obs"]), 2),
                    "lambda_hat": round(float(res_dd_o1["lambda_hat"]), 4),
                    "n_flagged_fwer_005": len(top_dd_o1),
                    "top_flagged": top_dd_o1[:10],
                },
                "dd_resid_order2": {
                    "p_min": round(float(res_dd_o2["p_min"]), 5),
                    "max_T_obs": round(float(res_dd_o2["max_T_obs"]), 2),
                    "lambda_hat": round(float(res_dd_o2["lambda_hat"]), 4),
                    "n_flagged_fwer_005": len(top_dd_o2),
                    "top_flagged": top_dd_o2[:12],
                },
                "nested_cv_dd_booster_above_better_single_model": dd_boost,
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
