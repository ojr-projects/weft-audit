#!/usr/bin/env python3
"""CP1-T1 Control Arm #5B (Non-Gating Assay-Bias Control):
Basu et al. (2021) Loop-seq Random Library — DNAcycP vs DNAcycP2 on CAL (1,183) & DEV (5,029).

STRICT TWO-VAULT GUARD:
  - Opens ONLY basu_random_cal.tsv and basu_random_dev.tsv.
  - First statement in parser loop skips any seq_id not in (CAL U DEV), physically excluding VAL_DEV & VAULT_FINAL.
  - Runs verbatim official TensorFlow SavedModels from jipingw/DNAcycP2-Python (irlstm = DNAcycP, irlstm_smooth = DNAcycP2).
  - Uses src/weft_audit/cluster_test.py FROZEN at 4ea8151, SequentialFloorModel, and nested_cv_sparse_booster.
"""
import csv
import hashlib
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np
import tensorflow as tf

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))

from weft_audit import (
    SequentialFloorModel,
    cluster_wild_bootstrap_order1,
    cluster_wild_bootstrap_order2,
    dd_loss_wild_bootstrap,
    dd_resid_wild_bootstrap,
    encode_seqs,
    glm_residuals_weights,
    make_quantile_strata,
    nested_cv_sparse_booster,
    order1_design,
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


def tuple_seed(*parts) -> int:
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little") % (2 ** 31 - 1)


def map_clusters_to_superblocks(cluster_ids: np.ndarray, n_super: int = 200) -> np.ndarray:
    uniq, inv = np.unique(cluster_ids, return_inverse=True)
    if len(uniq) <= n_super:
        return inv.astype(np.int32)
    sb_map = np.empty(len(uniq), dtype=np.int32)
    for i, cid in enumerate(uniq):
        h = hashlib.sha256(str(cid).encode("ascii")).digest()
        sb_map[i] = int.from_bytes(h[:4], "little") % n_super
    return sb_map[inv]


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
        next(f)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            sid = parts[0].strip()
            # FIRST STATEMENT: strict CAL U DEV guard (excludes VAL_DEV & VAULT_FINAL)
            if sid not in allowed_ids:
                continue
            seq100 = parts[1].strip().upper()
            raw_map[sid] = {
                "seq50": seq100[25:75],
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


def helical_10bp_ratio(pos_T: np.ndarray) -> dict:
    """DFT power of positional T_obs[0..49] at the ~10.4 bp DNA helical repeat (k=5 cycles / 50 bp = 10.0 bp)."""
    x = pos_T - pos_T.mean()
    fft_pow = np.abs(np.fft.rfft(x)) ** 2
    p_10bp = float(fft_pow[5])
    p_helical_band = float(fft_pow[4] + fft_pow[5] + fft_pow[6])
    p_total = float(np.sum(fft_pow[1:])) + 1e-12
    dom_k = int(1 + np.argmax(fft_pow[1:]))
    return {
        "k5_10bp_power_frac": round(p_10bp / p_total, 4),
        "k4_6_helical_band_frac": round(p_helical_band / p_total, 4),
        "dominant_freq_k": dom_k,
        "dominant_period_bp": round(50.0 / float(dom_k), 2),
    }


def audit_single_model(name, p_cal, p_dev, y_cal, y_dev, S_cal, S_dev, sb_cal, sb_dev, c26_dev, c31_dev, amp_dev, seed_tag):
    m = SequentialFloorModel(family="gaussian", include_floor1b=False)
    m.fit(p_cal, S_cal, y_cal, blocks=sb_cal)
    fl_cal = m.predict_floors(p_cal, S_cal)
    fl_dev = m.predict_floors(p_dev, S_dev)
    strata_dev = make_quantile_strata(fl_dev["eta0"], n_bins=8)

    _, u1a, w1a = glm_residuals_weights(y_dev, fl_dev["eta1a"], "gaussian", sigma2=m.sigma2_)
    res_f2 = cluster_wild_bootstrap_order1(S_dev, u1a, w1a, sb_dev, strata=strata_dev, B=2000, seed=tuple_seed(seed_tag, name, "f2"))
    top_f2 = sorted(
        [{"pos": k, "T_obs": round(float(res_f2["T_obs"][k]), 2), "p_adj_wy": round(float(res_f2["p_adj_wy"][k]), 4)}
         for k in range(50) if res_f2["p_adj_wy"][k] <= 0.05],
        key=lambda d: -d["T_obs"],
    )

    # Floor-3 order-2 on central 25 bp (positions 12..36, 300 pairs)
    S_c25 = S_dev[:, 12:37]
    pairs_c25 = [(i, j) for i in range(25) for j in range(i + 1, 25)]
    _, u2, w2 = glm_residuals_weights(y_dev, fl_dev["eta2"], "gaussian", sigma2=m.sigma2_)
    res_f3 = cluster_wild_bootstrap_order2(
        S_c25, u2, w2, sb_dev, strata=strata_dev, pairs=pairs_c25, B=2000,
        seed=tuple_seed(seed_tag, name, "f3"), project_full_order1=True,
    )
    top_f3 = sorted(
        [{"pos_i": 12 + i, "pos_j": 12 + j, "lag": j - i, "T_obs": round(float(res_f3["T_obs"][idx]), 2), "p_adj_wy": round(float(res_f3["p_adj_wy"][idx]), 4)}
         for idx, (i, j) in enumerate(pairs_c25) if res_f3["p_adj_wy"][idx] <= 0.05],
        key=lambda d: -d["T_obs"],
    )
    lags = np.array([j - i for i, j in pairs_c25])
    t_f3 = np.asarray(res_f3["T_obs"])

    X1_dev = order1_design(S_dev)
    boost_o1 = nested_cv_sparse_booster(X1_dev, y_dev, fl_dev["eta1a"], sb_dev, family="gaussian", n_folds=5, sigma2=m.sigma2_, alpha_screen=0.05)

    r0_dev = y_dev - fl_dev["eta0"]
    r1_dev = y_dev - fl_dev["eta1a"]
    tether_diff = c26_dev - c31_dev
    return {
        "model": name,
        "r2_cal": {
            "raw_corr_r": round(float(np.corrcoef(p_cal, y_cal)[0, 1]), 5),
            "eta0": round(r2_score(y_cal, fl_cal["eta0"]), 5),
            "eta1a": round(r2_score(y_cal, fl_cal["eta1a"]), 5),
            "eta2": round(r2_score(y_cal, fl_cal["eta2"]), 5),
        },
        "r2_dev": {
            "raw_corr_r": round(float(np.corrcoef(p_dev, y_dev)[0, 1]), 5),
            "eta0": round(r2_score(y_dev, fl_dev["eta0"]), 5),
            "eta1a": round(r2_score(y_dev, fl_dev["eta1a"]), 5),
            "eta2": round(r2_score(y_dev, fl_dev["eta2"]), 5),
        },
        "floor2_order1": {
            "p_min": round(float(res_f2["p_min"]), 5),
            "max_T_obs": round(float(res_f2["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f2["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(top_f2),
            "top_flagged": top_f2[:10],
            "helical_10bp_spectrum": helical_10bp_ratio(np.asarray(res_f2["T_obs"])),
        },
        "floor3_order2_c25": {
            "n_pairs": len(pairs_c25),
            "p_min": round(float(res_f3["p_min"]), 5),
            "max_T_obs": round(float(res_f3["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f3["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(top_f3),
            "top_flagged": top_f3[:10],
            "mean_T_lag9_11": round(float(t_f3[(lags >= 9) & (lags <= 11)].mean()), 3),
            "mean_T_lag4_7": round(float(t_f3[(lags >= 4) & (lags <= 7)].mean()), 3),
        },
        "nested_cv_booster_o1": boost_o1,
        "biotin_tether_residual_corr": {
            "corr_resid0_with_C26_minus_C31": round(float(np.corrcoef(r0_dev, tether_diff)[0, 1]), 5),
            "corr_resid0_with_Amplitude": round(float(np.corrcoef(r0_dev, amp_dev)[0, 1]), 5),
            "corr_resid1a_with_C26_minus_C31": round(float(np.corrcoef(r1_dev, tether_diff)[0, 1]), 5),
        },
        "_eta0_dev": fl_dev["eta0"],
    }


def main():
    t0 = time.time()
    seed_tag = "weft-audit-cp1-t1-ctrl5b-v1"
    print("Loading Basu 2021 Loop-seq Random Library CAL & DEV (VAL_DEV & VAULT_FINAL sealed)...", flush=True)
    cal, dev = load_cal_dev_manifests()
    sb_cal = map_clusters_to_superblocks(cal["blk"], n_super=100)
    sb_dev = map_clusters_to_superblocks(dev["blk"], n_super=200)
    print(f"  CAL N={len(cal['seqs'])}, DEV N={len(dev['seqs'])} (macroblocks={len(np.unique(sb_dev))})", flush=True)

    X_cal_oh = one_hot_50(cal["seqs"])
    X_dev_oh = one_hot_50(dev["seqs"])

    print("Scoring verbatim DNAcycP (irlstm) and DNAcycP2 (irlstm_smooth)...", flush=True)
    p1_cal = predict_saved_model(MOD_DIR / "irlstm", X_cal_oh, smooth=False)
    p1_dev = predict_saved_model(MOD_DIR / "irlstm", X_dev_oh, smooth=False)
    p2_cal = predict_saved_model(MOD_DIR / "irlstm_smooth", X_cal_oh, smooth=True)
    p2_dev = predict_saved_model(MOD_DIR / "irlstm_smooth", X_dev_oh, smooth=True)

    S_cal = encode_seqs(cal["seqs"])
    S_dev = encode_seqs(dev["seqs"])

    card_m1_c0 = audit_single_model("DNAcycP", p1_cal, p1_dev, cal["c0"], dev["c0"], S_cal, S_dev, sb_cal, sb_dev, dev["c26"], dev["c31"], dev["amp"], seed_tag)
    card_m2_c0 = audit_single_model("DNAcycP2", p2_cal, p2_dev, cal["c0"], dev["c0"], S_cal, S_dev, sb_cal, sb_dev, dev["c26"], dev["c31"], dev["amp"], seed_tag)
    card_m2_c26 = audit_single_model("DNAcycP2_vs_rawC26", p2_cal, p2_dev, cal["c26"], dev["c26"], S_cal, S_dev, sb_cal, sb_dev, dev["c26"], dev["c31"], dev["amp"], seed_tag)

    f0_1 = card_m1_c0["_eta0_dev"]
    f0_2 = card_m2_c0["_eta0_dev"]
    loss_1 = (dev["c0"] - f0_1) ** 2
    loss_2 = (dev["c0"] - f0_2) ** 2
    res_ddl = dd_loss_wild_bootstrap(loss_2, loss_1, sb_dev, B=2000, seed=tuple_seed(seed_tag, "ddl"))
    w1 = np.ones(len(dev["c0"]), dtype=np.float64)
    res_ddr = dd_resid_wild_bootstrap(S_dev, dev["c0"] - f0_2, w1, dev["c0"] - f0_1, w1, sb_dev, order=1, B=2000, seed=tuple_seed(seed_tag, "ddr"))
    top_dd = sorted(
        [{"pos": k, "T_obs": round(float(res_ddr["T_obs"][k]), 2), "p_adj_wy": round(float(res_ddr["p_adj_wy"][k]), 4)}
         for k in range(50) if res_ddr["p_adj_wy"][k] <= 0.05],
        key=lambda d: -d["T_obs"],
    )
    diff_pred = f0_2 - f0_1

    for c in (card_m1_c0, card_m2_c0, card_m2_c26):
        c.pop("_eta0_dev", None)

    out = {
        "arm": "Control_5B_Basu2021_LoopSeq_Random",
        "seed_tag": seed_tag,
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
                "mse_DNAcycP": round(float(loss_1.mean()), 6),
                "mse_DNAcycP2": round(float(loss_2.mean()), 6),
                "delta_r2_P2_minus_P1": round(card_m2_c0["r2_dev"]["eta0"] - card_m1_c0["r2_dev"]["eta0"], 5),
                "T_obs": round(float(res_ddl["T_obs"][0]), 2),
                "p_val": round(float(res_ddl["p_min"]), 5),
            },
            "dd_resid_order1": {
                "p_min": round(float(res_ddr["p_min"]), 5),
                "max_T_obs": round(float(res_ddr["max_T_obs"]), 2),
                "lambda_hat": round(float(res_ddr["lambda_hat"]), 4),
                "n_flagged_fwer_005": len(top_dd),
                "top_flagged": top_dd[:12],
                "helical_10bp_spectrum": helical_10bp_ratio(np.asarray(res_ddr["T_obs"])),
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
