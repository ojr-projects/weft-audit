#!/usr/bin/env python3
"""CP1-T1 Control Arm #5B (Non-Gating Assay-Bias Control):
Basu et al. (2021) Loop-seq Random Library — DNAcycP vs DNAcycP2 on CAL (1,183) & DEV (5,029).

STRICT TWO-VAULT GUARD:
  - Opens ONLY basu_random_cal.tsv and basu_random_dev.tsv.
  - First statement in parser loop skips any seq_id not in (CAL U DEV), physically excluding VAL_DEV & VAULT_FINAL.
  - Runs verbatim official TensorFlow SavedModels from jipingw/DNAcycP2-Python (irlstm = DNAcycP, irlstm_smooth = DNAcycP2).
  - Tests Floor-2 order-1, Floor-3 order-2 (central 25 bp + 10-bp helical lag spectrum), paired dd-audit (DNAcycP2 vs DNAcycP),
    Nested-CV Sparse Residual Booster, and explicit Steer-8 biotin-tether assay-bias diagnostics (correlation with C26-C31 & Amplitude,
    and 10-bp rotational Fourier periodicity of positional residual statistics).
"""
import csv
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np
from sklearn.isotonic import IsotonicRegression
import tensorflow as tf

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))

from weft_audit import (
    cluster_group_score_test,
    encode_seqs,
    floor1a_composition_features,
    nested_cv_sparse_booster,
    order1_design,
    order2_design,
)

BASU_RAW = ROOT / "data/raw/basu/basu2021_random_library_MOESM6.txt"
MANIFEST_DIR = ROOT / "splits/manifests/habitat5b_basu"
MOD_DIR = ROOT / "data/raw/models/dnacycp2"
OUT_JSON = ROOT / "results/cp1_control5b_basu_dev.json"

# Exact constants verbatim from jipingw/DNAcycP2-Python/dnacycp2/pred.py
DETREND_INT_ORIG = 0.029905550181865692
DETREND_SLOPE_ORIG = 0.973293125629425
NORM_MEAN_ORIG = -0.18574825868055558
NORM_STD_ORIG = 0.4879013326394626

DETREND_INT_SMOOTH = 0.001641373848542571
DETREND_SLOPE_SMOOTH = 1.0158132314682007
NORM_MEAN_SMOOTH = -0.011196041799376931
NORM_STD_SMOOTH = 0.651684644408004


def load_cal_dev_manifests():
    def read_man(fname):
        rows = []
        with (MANIFEST_DIR / fname).open("r", encoding="ascii") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                rows.append((r["seq_id"].strip(), r["seq50"].strip().upper(), r["cluster_id"].strip()))
        return rows

    cal_rows = read_man("basu_random_cal.tsv")
    dev_rows = read_man("basu_random_dev.tsv")
    allowed_ids = {r[0] for r in cal_rows} | {r[0] for r in dev_rows}

    raw_map = {}
    with BASU_RAW.open("r", encoding="utf-8") as f:
        header = next(f).strip().split("\t")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            sid = parts[0].strip()
            # FIRST STATEMENT: strict CAL U DEV guard (excludes VAL_DEV & VAULT_FINAL)
            if sid not in allowed_ids:
                continue
            seq100 = parts[1].strip().upper()
            seq50 = seq100[25:75]
            raw_map[sid] = {
                "seq50": seq50,
                "c26": float(parts[2]),
                "c29": float(parts[3]),
                "c31": float(parts[4]),
                "c0": float(parts[5]),
                "amp": float(parts[6]),
                "phase": float(parts[7]),
            }

    def assemble(rows):
        seqs, cls, c0, c26, c29, c31, amp = [], [], [], [], [], [], []
        for sid, s50, cid in rows:
            rec = raw_map[sid]
            assert rec["seq50"] == s50, f"Mismatch on seq_id {sid}"
            seqs.append(s50)
            cls.append(cid)
            c0.append(rec["c0"])
            c26.append(rec["c26"])
            c29.append(rec["c29"])
            c31.append(rec["c31"])
            amp.append(rec["amp"])
        return {
            "seqs": seqs,
            "blk": np.array(cls),
            "c0": np.array(c0, dtype=np.float64),
            "c26": np.array(c26, dtype=np.float64),
            "c29": np.array(c29, dtype=np.float64),
            "c31": np.array(c31, dtype=np.float64),
            "amp": np.array(amp, dtype=np.float64),
        }

    return assemble(cal_rows), assemble(dev_rows)


def one_hot_50(seqs: list[str]) -> np.ndarray:
    lut = np.full(128, 4, dtype=np.int8)
    for ch, idx in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
        lut[ord(ch)] = idx
    oh_tbl = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 0]], dtype=np.float32)
    raw = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), 50)
    return oh_tbl[lut[raw]].reshape(len(seqs), 50, 4, 1)


def predict_saved_model(model_path: Path, X_oh: np.ndarray, smooth: bool) -> np.ndarray:
    loaded = tf.saved_model.load(str(model_path))
    infer = loaded.signatures["serving_default"]
    in_key = list(infer.structured_input_signature[1].keys())[0]
    out_key = list(infer.structured_outputs.keys())[0]

    X_rc = np.flip(X_oh, axis=(1, 2)).copy()
    preds_f, preds_r = [], []
    bs = 512
    for i in range(0, len(X_oh), bs):
        tf_f = tf.constant(X_oh[i : i + bs], dtype=tf.float32)
        tf_r = tf.constant(X_rc[i : i + bs], dtype=tf.float32)
        preds_f.append(infer(**{in_key: tf_f})[out_key].numpy().reshape(-1))
        preds_r.append(infer(**{in_key: tf_r})[out_key].numpy().reshape(-1))
    pf = np.concatenate(preds_f).astype(np.float64)
    pr = np.concatenate(preds_r).astype(np.float64)
    if smooth:
        norm = DETREND_INT_SMOOTH + 0.5 * (pf + pr) * DETREND_SLOPE_SMOOTH
        return norm * NORM_STD_SMOOTH + NORM_MEAN_SMOOTH
    norm = DETREND_INT_ORIG + 0.5 * (pf + pr) * DETREND_SLOPE_ORIG
    return norm * NORM_STD_ORIG + NORM_MEAN_ORIG


def r2_score(y, yhat):
    return float(1.0 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2))


def ridge_fit_pred(X_tr, y_tr, X_te, lam=1.0):
    p = X_tr.shape[1]
    A = X_tr.T @ X_tr + lam * np.eye(p)
    A[0, 0] -= lam  # unpenalized intercept
    beta = np.linalg.solve(A, X_tr.T @ y_tr)
    return X_tr @ beta, X_te @ beta


def helical_10bp_ratio(pos_T: np.ndarray) -> dict:
    """Compute DFT power of positional T_obs[0..49] at the ~10.4 bp DNA helical repeat (k=5 cycles / 50 bp = 10.0 bp)."""
    x = pos_T - pos_T.mean()
    fft_pow = np.abs(np.fft.rfft(x)) ** 2
    # Frequencies k=1..25; k=5 corresponds to period 10.0 bp (k=4..6 covers 8.3-12.5 bp helical band)
    p_10bp = float(fft_pow[5])
    p_helical_band = float(fft_pow[4] + fft_pow[5] + fft_pow[6])
    p_total = float(np.sum(fft_pow[1:])) + 1e-12
    return {
        "k5_10bp_power_frac": round(p_10bp / p_total, 4),
        "k4_6_helical_band_frac": round(p_helical_band / p_total, 4),
        "dominant_freq_k": int(1 + np.argmax(fft_pow[1:])),
        "dominant_period_bp": round(50.0 / float(1 + np.argmax(fft_pow[1:])), 2),
    }


def audit_single_model(name, p_cal, p_dev, y_cal, y_dev, S_cal, S_dev, blk_dev, c26_dev, c31_dev, amp_dev, seed):
    # Floor 0: monotone isotonic recalibration strictly on CAL
    iso = IsotonicRegression(out_of_bounds="clip").fit(p_cal, y_cal)
    eta0_cal = iso.predict(p_cal)
    eta0_dev = iso.predict(p_dev)

    # Floor 1A: 12-df composition cubic strictly on CAL
    F1_cal = floor1a_composition_features(S_cal)
    F1_dev = floor1a_composition_features(S_dev)
    mu1, sd1 = F1_cal.mean(0), F1_cal.std(0) + 1e-8
    Z1_cal = np.column_stack([np.ones(len(y_cal)), (F1_cal - mu1) / sd1])
    Z1_dev = np.column_stack([np.ones(len(y_dev)), (F1_dev - mu1) / sd1])
    d1_cal, d1_dev = ridge_fit_pred(Z1_cal, y_cal - eta0_cal, Z1_dev, lam=1.0)
    eta1_cal = eta0_cal + d1_cal
    eta1_dev = eta0_dev + d1_dev

    # Floor 2: order-1 (50 positions, 150 df) fit on CAL
    X1_cal = order1_design(S_cal)
    X1_dev = order1_design(S_dev)
    Z2_cal = np.column_stack([np.ones(len(y_cal)), X1_cal])
    Z2_dev = np.column_stack([np.ones(len(y_dev)), X1_dev])
    d2_cal, d2_dev = ridge_fit_pred(Z2_cal, y_cal - eta1_cal, Z2_dev, lam=10.0)
    eta2_cal = eta1_cal + d2_cal
    eta2_dev = eta1_dev + d2_dev

    # Floor-2 Order-1 Cluster Test on DEV (residuals after Floor 1A)
    r1_dev = y_dev - eta1_dev
    g_o1 = np.repeat(np.arange(50, dtype=np.int32), 3)
    res_f2 = cluster_group_score_test(X1_dev, r1_dev, blk_dev, g_o1, B=2000, seed=seed + 1)
    top_f2 = sorted(
        [(i, float(res_f2["T_obs"][i]), float(res_f2["p_adj"][i])) for i in range(50) if res_f2["p_adj"][i] <= 0.05],
        key=lambda t: -t[1],
    )

    # Floor-3 Order-2 Cluster Test on central 25 bp (positions 12..36, 300 pairs) after Floor 2
    S_dev_c25 = S_dev[:, 12:37]
    X2_dev, pairs_c25 = order2_design(S_dev_c25, min_sep=1)
    g_o2 = np.repeat(np.arange(len(pairs_c25), dtype=np.int32), 9)
    r2_dev = y_dev - eta2_dev
    res_f3 = cluster_group_score_test(X2_dev, r2_dev, blk_dev, g_o2, B=2000, seed=seed + 2)
    top_f3 = sorted(
        [(int(pairs_c25[i][0] + 12), int(pairs_c25[i][1] + 12), float(res_f3["T_obs"][i]), float(res_f3["p_adj"][i]))
         for i in range(len(pairs_c25)) if res_f3["p_adj"][i] <= 0.05],
        key=lambda t: -t[2],
    )
    # Check lag-10 enrichment in Floor-3 T_obs
    lags = np.array([b - a for a, b in pairs_c25])
    t_f3 = np.asarray(res_f3["T_obs"])
    lag10_mask = (lags >= 9) & (lags <= 11)
    off_mask = (lags >= 4) & (lags <= 7)

    # Nested-CV Booster above Floor 1A (order-1 pool + central-25 order-2 pool)
    sig2 = float(np.var(r1_dev, ddof=1))
    boost_o1 = nested_cv_sparse_booster(X1_dev, y_dev, eta1_dev, blk_dev, family="gaussian", n_folds=5, sigma2=sig2, alpha_screen=0.05)

    # Biotin-tether correlation diagnostics
    r0_dev = y_dev - eta0_dev
    tether_diff = c26_dev - c31_dev
    return {
        "model": name,
        "r2_cal": {
            "raw_corr_r": round(float(np.corrcoef(p_cal, y_cal)[0, 1]), 5),
            "eta0": round(r2_score(y_cal, eta0_cal), 5),
            "eta1a": round(r2_score(y_cal, eta1_cal), 5),
            "eta2": round(r2_score(y_cal, eta2_cal), 5),
        },
        "r2_dev": {
            "raw_corr_r": round(float(np.corrcoef(p_dev, y_dev)[0, 1]), 5),
            "eta0": round(r2_score(y_dev, eta0_dev), 5),
            "eta1a": round(r2_score(y_dev, eta1_dev), 5),
            "eta2": round(r2_score(y_dev, eta2_dev), 5),
        },
        "floor2_order1": {
            "p_min": round(float(res_f2["p_min"]), 5),
            "max_T_obs": round(float(np.max(res_f2["T_obs"])), 2),
            "lambda_hat": round(float(res_f2["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(top_f2),
            "top_flagged": [{"pos": p, "T_obs": round(t, 2), "p_adj": round(pa, 4)} for p, t, pa in top_f2[:10]],
            "helical_10bp_spectrum": helical_10bp_ratio(np.asarray(res_f2["T_obs"])),
        },
        "floor3_order2_c25": {
            "n_pairs": len(pairs_c25),
            "p_min": round(float(res_f3["p_min"]), 5),
            "max_T_obs": round(float(np.max(res_f3["T_obs"])), 2),
            "lambda_hat": round(float(res_f3["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(top_f3),
            "top_flagged": [{"pos_i": a, "pos_j": b, "lag": b - a, "T_obs": round(t, 2), "p_adj": round(pa, 4)} for a, b, t, pa in top_f3[:10]],
            "mean_T_lag9_11": round(float(t_f3[lag10_mask].mean()), 3),
            "mean_T_lag4_7": round(float(t_f3[off_mask].mean()), 3),
        },
        "nested_cv_booster_o1": {
            "base": round(float(boost_o1["base"]), 6),
            "boosted": round(float(boost_o1["boosted"]), 6),
            "delta_r2": round(float(boost_o1["delta"]), 6),
            "n_selected_per_fold": boost_o1["n_selected_per_fold"],
        },
        "biotin_tether_residual_corr": {
            "corr_resid0_with_C26_minus_C31": round(float(np.corrcoef(r0_dev, tether_diff)[0, 1]), 5),
            "corr_resid0_with_Amplitude": round(float(np.corrcoef(r0_dev, amp_dev)[0, 1]), 5),
            "corr_resid1a_with_C26_minus_C31": round(float(np.corrcoef(r1_dev, tether_diff)[0, 1]), 5),
        },
        "_eta0_dev": eta0_dev,
        "_r0_dev": r0_dev,
        "_r1_dev": r1_dev,
    }


def main():
    t0 = time.time()
    print("Loading Basu 2021 Loop-seq Random Library CAL & DEV (VAL_DEV & VAULT_FINAL sealed)...", flush=True)
    cal, dev = load_cal_dev_manifests()
    print(f"  CAL N={len(cal['seqs'])}, DEV N={len(dev['seqs'])} (unique clusters={len(np.unique(dev['blk']))})", flush=True)

    X_cal_oh = one_hot_50(cal["seqs"])
    X_dev_oh = one_hot_50(dev["seqs"])

    print("Scoring verbatim DNAcycP (irlstm) and DNAcycP2 (irlstm_smooth)...", flush=True)
    p1_cal = predict_saved_model(MOD_DIR / "irlstm", X_cal_oh, smooth=False)
    p1_dev = predict_saved_model(MOD_DIR / "irlstm", X_dev_oh, smooth=False)
    p2_cal = predict_saved_model(MOD_DIR / "irlstm_smooth", X_cal_oh, smooth=True)
    p2_dev = predict_saved_model(MOD_DIR / "irlstm_smooth", X_dev_oh, smooth=True)

    S_cal = encode_seqs(cal["seqs"])
    S_dev = encode_seqs(dev["seqs"])
    X1_dev = order1_design(S_dev)
    g_o1 = np.repeat(np.arange(50, dtype=np.int32), 3)

    # Audit both models on C0 (primary target) AND C26 (explicit biotin-tether biased target!)
    card_m1_c0 = audit_single_model("DNAcycP", p1_cal, p1_dev, cal["c0"], dev["c0"], S_cal, S_dev, dev["blk"], dev["c26"], dev["c31"], dev["amp"], seed=5101)
    card_m2_c0 = audit_single_model("DNAcycP2", p2_cal, p2_dev, cal["c0"], dev["c0"], S_cal, S_dev, dev["blk"], dev["c26"], dev["c31"], dev["amp"], seed=5201)
    card_m2_c26 = audit_single_model("DNAcycP2_vs_rawC26", p2_cal, p2_dev, cal["c26"], dev["c26"], S_cal, S_dev, dev["blk"], dev["c26"], dev["c31"], dev["amp"], seed=5301)

    # Paired dd-audit: DNAcycP2 vs DNAcycP on C0
    e1 = (dev["c0"] - card_m1_c0["_eta0_dev"]) ** 2
    e2 = (dev["c0"] - card_m2_c0["_eta0_dev"]) ** 2
    d_loss = e2 - e1  # negative means DNAcycP2 has lower MSE on raw C0
    res_dd_loss = cluster_group_score_test(np.ones((len(d_loss), 1)), d_loss, dev["blk"], np.array([0], dtype=np.int32), B=2000, seed=5401)
    # dd-resid: difference between DNAcycP2 and DNAcycP recalibrated predictions (exposes exactly what DNAcycP2 removed!)
    diff_pred = card_m2_c0["_eta0_dev"] - card_m1_c0["_eta0_dev"]
    res_dd_resid = cluster_group_score_test(X1_dev, diff_pred, dev["blk"], g_o1, B=2000, seed=5402)
    top_dd = sorted(
        [(i, float(res_dd_resid["T_obs"][i]), float(res_dd_resid["p_adj"][i])) for i in range(50) if res_dd_resid["p_adj"][i] <= 0.05],
        key=lambda t: -t[1],
    )
    dd_spectrum = helical_10bp_ratio(np.asarray(res_dd_resid["T_obs"]))

    for c in (card_m1_c0, card_m2_c0, card_m2_c26):
        c.pop("_eta0_dev", None)
        c.pop("_r0_dev", None)
        c.pop("_r1_dev", None)

    out = {
        "arm": "Control_5B_Basu2021_LoopSeq_Random",
        "gating": False,
        "split": "DEV_ONLY (CAL for Floors 0-2; VAL_DEV & VAULT_FINAL sealed)",
        "n_cal": len(cal["seqs"]),
        "n_dev": len(dev["seqs"]),
        "models": {
            "DNAcycP_on_C0": card_m1_c0,
            "DNAcycP2_on_C0": card_m2_c0,
            "DNAcycP2_on_raw_C26_tether_arm": card_m2_c26,
        },
        "paired_dd_DNAcycP2_vs_DNAcycP": {
            "dd_loss_on_C0": {
                "mse_DNAcycP": round(float(e1.mean()), 6),
                "mse_DNAcycP2": round(float(e2.mean()), 6),
                "delta_r2_P2_minus_P1": round(card_m2_c0["r2_dev"]["eta0"] - card_m1_c0["r2_dev"]["eta0"], 5),
                "T_obs": round(float(res_dd_loss["T_obs"][0]), 2),
                "p_val": round(float(res_dd_loss["p_min"]), 5),
            },
            "dd_resid_pred_diff_order1": {
                "p_min": round(float(res_dd_resid["p_min"]), 5),
                "max_T_obs": round(float(np.max(res_dd_resid["T_obs"])), 2),
                "n_flagged_fwer_005": len(top_dd),
                "top_flagged": [{"pos": p, "T_obs": round(t, 2), "p_adj": round(pa, 4)} for p, t, pa in top_dd[:12]],
                "helical_10bp_spectrum": dd_spectrum,
                "corr_pred_diff_with_C26_minus_C31": round(float(np.corrcoef(diff_pred, dev["c26"] - dev["c31"])[0, 1]), 5),
                "corr_pred_diff_with_Amplitude": round(float(np.corrcoef(diff_pred, dev["amp"])[0, 1]), 5),
            },
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
