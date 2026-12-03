#!/usr/bin/env python3
"""CP1-T1 Habitat #1 Primary Audit Card & Paired dd-audit (GTEx v8 4-Tissue SpliceMap, DEV chr3 & chr5).

Evaluates the pre-registered Habitat #1 Primary Contrast:
  - Single-model 4-Floor Audit Card for Pangolin (native 4-tissue SSU head) & SpliceAI-10k
  - Paired head-to-head dd-loss & dd-resid (Pangolin vs SpliceAI-10k)
  - True in-fold contiguous-block Nested-CV Sparse Residual Booster (Steer 29 verified)
  - Floor1_share (Gate B condition 3), MDE_80% Power Certificate, & Assay-Bias Attribution Guard
    (umap k50 == 1.0 unique-mappability sensitivity + cross-tissue SD check + trivial complexity baseline).

Strict guards:
  - First-line exclusion guard skips VAL_DEV (chr7) and VAULT_FINAL (chr9) in EVERY loop.
  - Fits Floors 0 -> 1A -> 1B -> 2 STRICTLY on CAL (chr1) with block-grouped ridge CV (blk2mb).
  - Uses src/weft_audit/cluster_test.py FROZEN at 4ea8151 (B = 2,000 Rademacher block flips).
"""
import csv
import gzip
import hashlib
import json
import math
import os
import sys
import time
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))

from weft_audit import (
    SequentialFloorModel,
    cluster_wild_bootstrap_order1,
    cluster_wild_bootstrap_order2,
    compute_mde_80,
    compute_power_certificate,
    dd_loss_wild_bootstrap,
    dd_resid_wild_bootstrap,
    encode_seqs,
    glm_residuals_weights,
    make_quantile_strata,
    nested_cv_sparse_booster,
    order1_design,
)
from weft_audit.glm_floors import composition_basis_12df

HG38_FA_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
UMAP_BED_GZ = ROOT / "data/raw/annotations/k50.umap.bed.gz"
CAL_PRED_GZ = ROOT / "data/raw/splicemap/cal_chr1_predictions.tsv.gz"
DEV_PRED_GZ = ROOT / "data/raw/splicemap/dev_chr3_chr5_predictions.tsv.gz"
CAL_MAN = ROOT / "splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_cal.tsv"
DEV_MAN = ROOT / "splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_dev.tsv"
OUT_JSON = ROOT / "results/cp1_habitat1_splicemap_dev.json"

RC_TRANS = str.maketrans("ACGTN", "TGCAN")
BASE_CHARS = "ACGT"
ALLOWED_CHROMS = {"chr1", "chr3", "chr5"}


def tuple_seed(*parts) -> int:
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little") % (2 ** 31 - 1)


def load_hg38_chroms(wanted: set) -> dict:
    seqs = {}
    cur = None
    buf = []
    with gzip.open(HG38_FA_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                    if len(seqs) == len(wanted):
                        break
                name = line[1:].split()[0]
                cur = name if name in wanted else None
                buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
        if cur is not None and cur not in seqs:
            seqs[cur] = "".join(buf)
    return seqs


def load_umap_k50_intervals(wanted: set) -> dict:
    """Load unique-mappability (k50 umap == 1.0) sorted interval arrays per allowed chrom."""
    starts = {c: [] for c in wanted}
    ends = {c: [] for c in wanted}
    with gzip.open(UMAP_BED_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if not line or line.startswith(("track", "browser", "#")):
                continue
            parts = line.split("\t")
            chrom = parts[0]
            # FIRST STATEMENT: strict VAULT_FINAL (chr9) & VAL_DEV (chr7) guard
            if chrom in ("chr7", "chr9") or chrom not in wanted:
                continue
            starts[chrom].append(int(parts[1]))
            ends[chrom].append(int(parts[2]))
    return {c: (np.array(starts[c], dtype=np.int64), np.array(ends[c], dtype=np.int64)) for c in wanted}


def is_uniquely_mappable(chrom: str, pos0: int, umap_iv: dict) -> float:
    st, en = umap_iv[chrom]
    idx = int(np.searchsorted(st, pos0, side="right")) - 1
    if idx >= 0 and st[idx] <= pos0 < en[idx]:
        return 1.0
    return 0.0


def precompute_1mb_regional_features(seqs: dict) -> dict:
    """Compute real Floor-1B 1-Mb regional [GC%, CpG_obs/exp] per allowed chrom."""
    reg = {}
    for chrom, s in seqs.items():
        n_b = len(s) // 1_000_000 + 1
        arr = np.zeros((n_b, 2), dtype=np.float64)
        for b in range(n_b):
            seg = s[b * 1_000_000 : (b + 1) * 1_000_000]
            na = seg.count("A")
            nc = seg.count("C")
            ng = seg.count("G")
            nt = seg.count("T")
            tot = max(na + nc + ng + nt, 1)
            gc = (nc + ng) / tot
            cpg = seg.count("CG") / tot
            cpg_oe = cpg / max((nc / tot) * (ng / tot), 1e-6)
            arr[b, 0] = gc
            arr[b, 1] = cpg_oe
        reg[chrom] = arr
    return reg


def load_unified_gene_blk2mb(man_path: Path, allowed: set) -> dict:
    gpos = defaultdict(list)
    with man_path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strict VAULT_FINAL (chr9) & VAL_DEV (chr7) guard
            if chrom in ("chr7", "chr9") or chrom not in allowed:
                continue
            gpos[(chrom, row["gene_id"].strip())].append(int(row["site_pos0"]))
    return {k: f"{k[0]}:{int(sorted(v)[len(v) // 2]) // 2_000_000}" for k, v in gpos.items()}


def load_split_predictions(pred_gz: Path, allowed: set, gene_to_blk2mb: dict, seqs: dict, reg_1mb: dict, umap_iv: dict):
    rows_by_view = {"5ss_donor": [], "3ss_acceptor": []}
    with gzip.open(pred_gz, "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strict VAULT_FINAL (chr9) & VAL_DEV (chr7) guard
            if chrom in ("chr7", "chr9") or chrom not in allowed:
                continue
            pos0 = int(row["site_pos0"])
            st = row["strand"].strip()
            seq_c = seqs[chrom]
            w41 = seq_c[pos0 - 20 : pos0 + 21] if st == "+" else seq_c[pos0 - 21 : pos0 + 20].translate(RC_TRANS)[::-1]
            gid = row["gene_id"].strip()
            b1 = pos0 // 1_000_000
            gc_1m, cpg_1m = reg_1mb[chrom][b1]
            um = is_uniquely_mappable(chrom, pos0, umap_iv)
            # 10-kb local GC% around splice site (regional Floor-1B context!)
            w10k = seq_c[max(0, pos0 - 5000) : pos0 + 5000]
            gc10k = (w10k.count("G") + w10k.count("C")) / max(len(w10k), 1)
            rows_by_view[row["site_type"].strip()].append({
                "site_id": row["site_id"].strip(),
                "chr": chrom,
                "pos0": pos0,
                "gene_id": gid,
                "blk2mb": gene_to_blk2mb[(chrom, gid)],
                "w41": w41,
                "y": float(row["y_psi"]),
                "cross_sd": float(row.get("cross_tissue_sd", 0.0)),
                "n_tissues": int(row.get("n_tissues", 1)),
                "pangolin_raw": float(row["pangolin_raw"]),
                "spliceai_raw": float(row["spliceai_raw"]),
                "z_reg": [gc_1m, gc_1m ** 2, cpg_1m, gc10k, um],
                "umap_k50": um,
            })

    packed = {}
    for view, rlist in rows_by_view.items():
        # Sort by (chr, pos0) so contiguous-block CV folds respect genomic adjacency!
        rlist.sort(key=lambda d: (d["chr"], d["pos0"]))
        # Create contiguous sortable block key preserving genomic order
        blk_strs = [d["blk2mb"] for d in rlist]
        blk_order_map = {}
        blk_int = np.zeros(len(rlist), dtype=np.int32)
        for i, b in enumerate(blk_strs):
            if b not in blk_order_map:
                blk_order_map[b] = len(blk_order_map)
            blk_int[i] = blk_order_map[b]
        packed[view] = {
            "X41": encode_seqs([d["w41"] for d in rlist]),
            "y": np.array([d["y"] for d in rlist], dtype=np.float64),
            "cross_sd": np.array([d["cross_sd"] for d in rlist], dtype=np.float64),
            "n_tissues": np.array([d["n_tissues"] for d in rlist], dtype=np.int32),
            "pangolin_raw": np.array([d["pangolin_raw"] for d in rlist], dtype=np.float64),
            "spliceai_raw": np.array([d["spliceai_raw"] for d in rlist], dtype=np.float64),
            "z_reg": np.array([d["z_reg"] for d in rlist], dtype=np.float64),
            "umap_k50": np.array([d["umap_k50"] for d in rlist], dtype=np.float64),
            "blk2mb": blk_int,
            "n_blk2mb": len(blk_order_map),
            "n_genes": len({d["gene_id"] for d in rlist}),
        }
    return packed


def r2_score(y: np.ndarray, yhat: np.ndarray) -> float:
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return 1.0 - float(np.sum((y - yhat) ** 2)) / max(ss_tot, 1e-12)


def build_order2_design(X_sub: np.ndarray, pairs: list) -> np.ndarray:
    """Build 9-df centered order-2 feature matrix across selected pairs for nested-CV Booster."""
    cols = []
    N = len(X_sub)
    for i, j in pairs:
        for a in range(3):
            ia = (X_sub[:, i] == a)
            for b in range(3):
                cols.append((ia & (X_sub[:, j] == b)).astype(np.float64))
    return np.column_stack(cols) if cols else np.zeros((N, 0), dtype=np.float64)


def run_single_model_card(view: str, model_name: str, cal_v: dict, dev_v: dict, seed_tag: str, skip_pos: set):
    f_cal = cal_v[f"{model_name}_raw"]
    f_dev = dev_v[f"{model_name}_raw"]
    y_cal, y_dev = cal_v["y"], dev_v["y"]
    X_cal, X_dev = cal_v["X41"], dev_v["X41"]
    Z_cal, Z_dev = cal_v["z_reg"], dev_v["z_reg"]
    b_cal, b_dev = cal_v["blk2mb"], dev_v["blk2mb"]

    # Fit sequential Floors 0 -> 1A -> 1B -> 2 STRICTLY on CAL (chr1) with block-grouped ridge CV!
    m = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor1b=True, enable_floor2=True)
    m.fit(f_cal, y_cal, X_cal, z_reg_cal=Z_cal, blocks_cal=b_cal)
    fl_cal = m.predict_floors(f_cal, X_cal, z_reg=Z_cal)
    fl_dev = m.predict_floors(f_dev, X_dev, z_reg=Z_dev)

    r2_cal = {k: round(r2_score(y_cal, fl_cal[k]), 5) for k in ("eta0", "eta1a", "eta1b", "eta2")}
    r2_dev = {k: round(r2_score(y_dev, fl_dev[k]), 5) for k in ("eta0", "eta1a", "eta1b", "eta2")}

    # Stratified by continuous raw prediction quantile bins (12 bins)
    strata_dev = make_quantile_strata(f_dev, n_bins=12)

    # Floor-2 order-1 scan on post-(0+1A+1B) residuals strictly on 39 non-canonical positions (excluding GT/AG)!
    keep_o1 = [k for k in range(41) if k not in skip_pos]
    X_dev_o1 = X_dev[:, keep_o1]
    _, u1b, w1b = glm_residuals_weights(y_dev, fl_dev["eta1b"], "gaussian", sigma2=m.sigma2_)
    res_f2 = cluster_wild_bootstrap_order1(X_dev_o1, u1b, w1b, b_dev, strata=strata_dev, B=2000, seed=tuple_seed(seed_tag, view, model_name, "f2"))
    f2_flagged = [
        {"offset": int(keep_o1[idx] - 20), "T_obs": round(float(res_f2["T_obs"][idx]), 2), "p_adj_wy": round(float(res_f2["p_adj_wy"][idx]), 4)}
        for idx in range(len(keep_o1))
        if res_f2["p_adj_wy"][idx] <= 0.05
    ]
    f2_flagged.sort(key=lambda d: -d["T_obs"])

    # Floor-3 order-2 scan on post-(0+1A+1B+2) residuals across central 21-bp window [-10,+10] excluding canonical GT/AG
    central_idx = [k for k in range(10, 31) if k not in skip_pos]
    X_dev_c = X_dev[:, central_idx]
    pairs_c = [(i, j) for i in range(len(central_idx)) for j in range(i + 1, len(central_idx))]
    _, u2, w2 = glm_residuals_weights(y_dev, fl_dev["eta2"], "gaussian", sigma2=m.sigma2_)
    res_f3 = cluster_wild_bootstrap_order2(
        X_dev_c, u2, w2, b_dev, strata=strata_dev, pairs=pairs_c, B=2000,
        seed=tuple_seed(seed_tag, view, model_name, "f3"), project_full_order1=True,
    )
    f3_flagged = [
        {
            "offset_pair": [int(central_idx[i] - 20), int(central_idx[j] - 20)],
            "T_obs": round(float(res_f3["T_obs"][idx]), 2),
            "p_adj_wy": round(float(res_f3["p_adj_wy"][idx]), 4),
        }
        for idx, (i, j) in enumerate(pairs_c)
        if res_f3["p_adj_wy"][idx] <= 0.05
    ]
    f3_flagged.sort(key=lambda d: -d["T_obs"])

    # True In-Fold Contiguous-Block Nested-CV Sparse Residual Booster (Steer 29 verified!)
    # (a) Floor 2+3 candidate pool strictly above Floors 0 + 1A + 1B:
    X_o1_all = order1_design(X_dev)
    # Include all adjacent & short-range (|i-j| <= 6) pairs in central window for rich order-2 booster candidate pool
    short_pairs = [(i, j) for i, j in pairs_c if abs(central_idx[i] - central_idx[j]) <= 6]
    X_o2_cand = build_order2_design(X_dev_c, short_pairs)
    X_cand_f23 = np.hstack([X_o1_all, X_o2_cand])
    boost_above_f1b = nested_cv_sparse_booster(
        X_cand_f23, y_dev, fl_dev["eta1b"], b_dev, family="gaussian", n_folds=5,
        sigma2=m.sigma2_, alpha_screen=0.05,
    )
    boost_o1_only = nested_cv_sparse_booster(
        X_o1_all, y_dev, fl_dev["eta1b"], b_dev, family="gaussian", n_folds=5,
        sigma2=m.sigma2_, alpha_screen=0.05,
    )
    boost_f3_above_f2 = nested_cv_sparse_booster(
        X_o2_cand, y_dev, fl_dev["eta2"], b_dev, family="gaussian", n_folds=5,
        sigma2=m.sigma2_, alpha_screen=0.05,
    )

    # Gate B Condition 3: Floor1_share = dR2(0 -> 1A+1B) / (dR2(0 -> 1A+1B) + max(0, Booster_CV delta))
    d_f1 = max(0.0, r2_dev["eta1b"] - r2_dev["eta0"])
    d_boost_pos = max(0.0, float(boost_above_f1b["delta"]))
    denom_f1 = d_f1 + d_boost_pos
    floor1_share = round(d_f1 / denom_f1, 4) if denom_f1 > 1e-8 else None

    # Assay-Bias Attribution Guard: Restrict strictly to 100% uniquely mappable sites (umap k50 == 1.0)
    um_mask = dev_v["umap_k50"] == 1.0
    boost_umap1 = nested_cv_sparse_booster(
        X_cand_f23[um_mask], y_dev[um_mask], fl_dev["eta1b"][um_mask], b_dev[um_mask],
        family="gaussian", n_folds=5, sigma2=m.sigma2_, alpha_screen=0.05,
    )
    res_f2_umap1 = cluster_wild_bootstrap_order1(
        X_dev_o1[um_mask], u1b[um_mask], w1b[um_mask], b_dev[um_mask],
        strata=strata_dev[um_mask], B=1000, seed=tuple_seed(seed_tag, view, model_name, "f2_um"),
    )

    # Post-Floor-2 Power Certificate on DEV via committed Check-8 recipe (Steer 30 item 5 & Reviewer P2 #5)
    # Pass explicit non-canonical target indicators (avoiding invariant canonical GT/AG at center!)
    res2_dev = y_dev - fl_dev["eta2"]
    C = dev_v["n_blk2mb"]
    mc = np.bincount(b_dev, minlength=C).astype(np.float64)
    c_eff = float((mc.sum() ** 2) / max(float(np.sum(mc ** 2)), 1.0))
    ind_f2_tgt = (X_dev[:, 10] == 0).astype(np.float64)  # offset -10 base A
    ind_f3_tgt = ((X_dev_c[:, 0] == 0) & (X_dev_c[:, -1] == 2)).astype(np.float64)  # (-10, +10) (A, G)
    pcert_f2 = compute_power_certificate(
        X_dev_o1, res2_dev, b_dev, mode="order1", crit_95=float(res_f2["crit_95"]),
        n_cells=len(keep_o1), target_indicator=ind_f2_tgt,
    )
    pcert_f3 = compute_power_certificate(
        X_dev_c, res2_dev, b_dev, mode="order2", crit_95=float(res_f3["crit_95"]),
        n_cells=len(pairs_c), target_indicator=ind_f3_tgt,
    )
    mt_mask = dev_v["n_tissues"] >= 2
    med_sd_mt = float(np.median(dev_v["cross_sd"][mt_mask])) if np.any(mt_mask) else 0.0

    return {
        "model": model_name,
        "view": view,
        "n_cal": len(y_cal),
        "n_dev": len(y_dev),
        "n_dev_blk2mb": C,
        "c_eff_dev": round(c_eff, 2),
        "r2_cal": r2_cal,
        "r2_dev": r2_dev,
        "clears_r2_cal_0_15": bool(r2_cal["eta0"] >= 0.15),
        "floor2_order1": {
            "n_positions_tested": len(keep_o1),
            "p_min": round(float(res_f2["p_min"]), 5),
            "max_T_obs": round(float(res_f2["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f2["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(f2_flagged),
            "top_flagged": f2_flagged[:10],
        },
        "floor3_order2_central21": {
            "n_pairs_tested": len(pairs_c),
            "p_min": round(float(res_f3["p_min"]), 5),
            "max_T_obs": round(float(res_f3["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f3["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(f3_flagged),
            "top_flagged": f3_flagged[:10],
        },
        "nested_cv_booster": {
            "above_floor1b_f23_pool": boost_above_f1b,
            "above_floor1b_o1_only": boost_o1_only,
            "above_floor2_f3_only": boost_f3_above_f2,
            "floor1_share": floor1_share,
            "floor1_share_zero_gain_na": bool(floor1_share is None),
            "clears_floor1_share_lt_090": bool(floor1_share is not None and floor1_share < 0.90),
            "clears_booster_0005": bool(boost_above_f1b["delta"] >= 0.005),
        },
        "assay_bias_guard": {
            "frac_umap_k50_eq_1": round(float(um_mask.mean()), 4),
            "umap1_floor2_p_min": round(float(res_f2_umap1["p_min"]), 5),
            "umap1_booster_delta_r2": boost_umap1["delta"],
            "frac_multitissue_ge2": round(float(mt_mask.mean()), 4),
            "median_cross_tissue_sd_dev_multitissue": round(med_sd_mt, 5),
        },
        "power_certificate_dev": {
            "order1": pcert_f2,
            "order2": pcert_f3,
            "n_eff_dev_p90": pcert_f2["n_eff"],
            "mde_80_f2_std": pcert_f2["mde_80_std"],
            "mde_80_f3_std": pcert_f3["mde_80_std"],
        },
        "_fl_dev": fl_dev,
        "_sigma2": m.sigma2_,
    }


def run_paired_dd(view: str, cal_v: dict, dev_v: dict, card_pg: dict, card_sa: dict, seed_tag: str, skip_pos: set):
    y_dev = dev_v["y"]
    X_dev = dev_v["X41"]
    b_dev = dev_v["blk2mb"]
    f0_pg = card_pg["_fl_dev"]["eta0"]
    f0_sa = card_sa["_fl_dev"]["eta0"]

    # 1. Paired dd-loss on Floor-0 recalibrated models (exact same DEV sites & blk2mb!)
    loss_pg = (y_dev - f0_pg) ** 2
    loss_sa = (y_dev - f0_sa) ** 2
    res_ddl = dd_loss_wild_bootstrap(loss_pg, loss_sa, b_dev, B=2000, seed=tuple_seed(seed_tag, view, "ddl"))
    mse_pg = float(loss_pg.mean())
    mse_sa = float(loss_sa.mean())

    # 2. Paired dd-resid on Floor-0 recalibrated residuals strictly across 39 non-canonical positions (synchronized blk2mb flips!)
    keep_o1 = [k for k in range(41) if k not in skip_pos]
    w1 = np.ones(len(y_dev), dtype=np.float64)
    res_ddr = dd_resid_wild_bootstrap(
        X_dev[:, keep_o1], y_dev - f0_pg, w1, y_dev - f0_sa, w1, b_dev, order=1, B=2000,
        seed=tuple_seed(seed_tag, view, "ddr"),
    )
    ddr_flagged = [
        {"offset": int(keep_o1[idx] - 20), "T_obs": round(float(res_ddr["T_obs"][idx]), 2), "p_adj_wy": round(float(res_ddr["p_adj_wy"][idx]), 4)}
        for idx in range(len(keep_o1))
        if res_ddr["p_adj_wy"][idx] <= 0.05
    ]
    ddr_flagged.sort(key=lambda d: -d["T_obs"])

    # 3. Paired-dd Nested-CV Booster above the BETTER single recalibrated model (Pangolin eta0)
    # Candidate pool: SpliceAI recalibrated prediction + order-1 sequence features (selected strictly inside CV folds!)
    X_dd_cand = np.column_stack([f0_sa - f0_pg, order1_design(X_dev)])
    boost_above_best = nested_cv_sparse_booster(
        X_dd_cand, y_dev, f0_pg, b_dev, family="gaussian", n_folds=5,
        sigma2=card_pg["_sigma2"], alpha_screen=0.05,
    )

    return {
        "view": view,
        "contrast": "Pangolin_vs_SpliceAI10k",
        "dd_loss": {
            "mse_pangolin": round(mse_pg, 6),
            "mse_spliceai": round(mse_sa, 6),
            "delta_mse_pg_minus_sa": round(mse_pg - mse_sa, 6),
            "r2_pangolin": card_pg["r2_dev"]["eta0"],
            "r2_spliceai": card_sa["r2_dev"]["eta0"],
            "delta_r2_pg_minus_sa": round(card_pg["r2_dev"]["eta0"] - card_sa["r2_dev"]["eta0"], 5),
            "p_val": round(float(res_ddl["p_min"]), 5),
            "T_obs": round(float(res_ddl["T_obs"][0]), 2),
        },
        "dd_resid_order1": {
            "p_min": round(float(res_ddr["p_min"]), 5),
            "max_T_obs": round(float(res_ddr["max_T_obs"]), 2),
            "lambda_hat": round(float(res_ddr["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(ddr_flagged),
            "top_flagged": ddr_flagged[:10],
        },
        "nested_cv_booster_above_better_single_model": boost_above_best,
    }


def main():
    t0 = time.time()
    seed_tag = "weft-audit-cp1-t1-hab1-v1"
    print("Loading hg38 (chr1, chr3, chr5) & umap k50 mappability...", flush=True)
    seqs = load_hg38_chroms(ALLOWED_CHROMS)
    umap_iv = load_umap_k50_intervals(ALLOWED_CHROMS)
    reg_1mb = precompute_1mb_regional_features(seqs)

    cal_g2b = load_unified_gene_blk2mb(CAL_MAN, {"chr1"})
    dev_g2b = load_unified_gene_blk2mb(DEV_MAN, {"chr3", "chr5"})
    cal_data = load_split_predictions(CAL_PRED_GZ, {"chr1"}, cal_g2b, seqs, reg_1mb, umap_iv)
    dev_data = load_split_predictions(DEV_PRED_GZ, {"chr3", "chr5"}, dev_g2b, seqs, reg_1mb, umap_iv)

    report = {
        "habitat": "Habitat #1 — RNA Splicing (GTEx v8 4-Tissue SpliceMap, strict paralog-free)",
        "seed_tag": seed_tag,
        "declared_cal_fit_dev_eval_only": True,
        "declared_val_dev_and_vault_untouched": True,
        "views": {},
    }

    gate_b_pass_any_view = False
    for view, skip_pos in [("5ss_donor", {20, 21}), ("3ss_acceptor", {18, 19})]:
        print(f"\n=== Auditing Habitat #1 DEV: {view} ===", flush=True)
        card_pg = run_single_model_card(view, "pangolin", cal_data[view], dev_data[view], seed_tag, skip_pos)
        card_sa = run_single_model_card(view, "spliceai", cal_data[view], dev_data[view], seed_tag, skip_pos)
        dd_res = run_paired_dd(view, cal_data[view], dev_data[view], card_pg, card_sa, seed_tag, skip_pos)

        # Strip internal arrays before JSON serialization
        for cc in (card_pg, card_sa):
            cc.pop("_fl_dev", None)
            cc.pop("_sigma2", None)

        # Evaluate Gate B on pre-registered Primary Contrast (Pangolin single-model OR Pangolin vs SpliceAI dd)
        c1 = card_pg["clears_r2_cal_0_15"]
        c2 = card_pg["power_certificate_dev"]["n_eff_dev_p90"] >= 2000.0
        c3_sig = (
            card_pg["floor2_order1"]["p_min"] <= 0.05
            or card_pg["floor3_order2_central21"]["p_min"] <= 0.05
            or dd_res["dd_loss"]["p_val"] <= 0.05
            or dd_res["dd_resid_order1"]["p_min"] <= 0.05
        )
        c3_f1 = card_pg["nested_cv_booster"]["clears_floor1_share_lt_090"]
        c4 = (
            card_pg["nested_cv_booster"]["clears_booster_0005"]
            or dd_res["nested_cv_booster_above_better_single_model"]["delta"] >= 0.005
        )
        view_pass = bool(c1 and c2 and c3_sig and c3_f1 and c4)
        gate_b_pass_any_view = gate_b_pass_any_view or view_pass

        report["views"][view] = {
            "pangolin_card": card_pg,
            "spliceai_card": card_sa,
            "paired_dd_pangolin_vs_spliceai": dd_res,
            "gate_b_check": {
                "cond1_r2_cal_ge_015": c1,
                "cond2_n_eff_ge_2000": c2,
                "cond3_fwer_sig_f2_f3_or_dd": c3_sig,
                "cond3_floor1_share_lt_090": c3_f1,
                "cond4_booster_delta_r2_ge_0005": c4,
                "VIEW_GATE_B_PASS": view_pass,
            },
        }
        print(
            f"  [{view}] Pangolin R2_DEV: F0={card_pg['r2_dev']['eta0']:.4f} -> F1B={card_pg['r2_dev']['eta1b']:.4f} -> F2={card_pg['r2_dev']['eta2']:.4f} | "
            f"F2 p={card_pg['floor2_order1']['p_min']} ({card_pg['floor2_order1']['n_flagged_fwer_005']} pos), "
            f"F3 p={card_pg['floor3_order2_central21']['p_min']} ({card_pg['floor3_order2_central21']['n_flagged_fwer_005']} pairs) | "
            f"Booster dR2={card_pg['nested_cv_booster']['above_floor1b_f23_pool']['delta']:+.5f} (F1_share={card_pg['nested_cv_booster']['floor1_share']}) | "
            f"dd-loss dR2={dd_res['dd_loss']['delta_r2_pg_minus_sa']:+.4f} (p={dd_res['dd_loss']['p_val']}), "
            f"dd-resid p={dd_res['dd_resid_order1']['p_min']} ({dd_res['dd_resid_order1']['n_flagged_fwer_005']} pos), "
            f"dd-Booster dR2={dd_res['nested_cv_booster_above_better_single_model']['delta']:+.5f} -> PASS={view_pass}",
            flush=True,
        )

    report["HABITAT_1_GATE_B_PASS"] = bool(gate_b_pass_any_view)
    report["elapsed_s"] = round(time.time() - t0, 2)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nHABITAT #1 GATE B PASS: {report['HABITAT_1_GATE_B_PASS']} (wrote {OUT_JSON}, {report['elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    main()
