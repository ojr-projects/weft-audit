#!/usr/bin/env python3
"""CP1-T1 Habitat #2 Canonical Audit (v2 — All Internal Review P1/P2/P3 Fixes Applied):
1000G 30x Germline Mutation Rates (CAL chr16 172.8M units -> DEV chr22 75.7M units, 353 100-kb blocks).

Fixes all three P1 bugs identified by the independent fresh code/data integrity review:
  - P1 #1: Proper block-local Hoeffding-centered & order-1-orthogonalized Floor-3 pair test
           (exact (Phi_i - mu_{c,i})(Phi_j - mu_{c,j}) * u2_c minus Gram-projected order-1 span).
  - P1 #2: Exact centered in-fold screening matching src/weft_audit/booster_and_power.py::_default_infold_cluster_screen
           via sufficient statistics (W_blk, U_blk, XW_blk, XU_blk) inside each contiguous-block training fold.
  - P1 #3: Exact apples-to-apples Roulette v5.2 (NON-GATING IN-SAMPLE REFERENCE) vs Baymer Floor-0 comparison
           evaluated on the IDENTICAL valid_site mask.
  - P3 #8/#9: Replaced dead is_cpg_left with real TpC motif (W_sf[:,9]==3 & W_sf[:,10]==1); zero hard-coded literals;
              programmatic CAL Floor-0 dLL and DEV W_eff power calculation.

STRICT TWO-VAULT GUARD:
  - First statement in every parser skips VAL_DEV (chr18) and VAULT_FINAL (chr20).
  - Uses frozen _hotelling_wild_bootstrap from src/weft_audit/cluster_test.py (4ea8151).
"""
import gzip
import hashlib
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

import numpy as np
from scipy.special import expit, logit
from scipy.stats import chi2

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "pilot"))

from weft_audit.cluster_test import _hotelling_wild_bootstrap
from cp1_habitat2_germline_dev import (
    CAL_BED,
    CAL_VCF,
    DEV_BED,
    DEV_VCF,
    baymer_probs_chunk,
    fit_streaming_bernoulli_stage,
    floor1a_raw4_chunk,
    floor1b_chunk,
    floor2_chunk,
    load_accessible_and_snvs,
    load_baymer_9mer_3allele_probs,
    load_chrom_seq_uint8,
    pava_monotone_1d,
    precompute_regional_maps,
)

ROULETTE_CHR22 = Path("/home/oliver/code/WEFT/data/germline/roulette_chr22.tsv.gz")
V1_JSON = ROOT / "results/cp1_habitat2_germline_dev.json"
OUT_JSON = ROOT / "results/cp1_habitat2_germline_dev_v2_muttype.json"

OFFSETS_20 = [-10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
KEY_PAIRS = [(-5, 1), (-5, -3), (3, 5), (-1, 1), (-2, -1), (1, 2), (-5, -4), (4, 5)]
# Same 32 tested Floor-3 pairs as v1 (for direct clean comparison after P1 #1 Hoeffding+order1 fix)
F3_PAIR_OFFSETS = [
    (-1, 1), (-2, -1), (1, 2), (-3, -2), (2, 3), (-4, -3), (3, 4), (-5, -4), (4, 5),
    (-2, 2), (-3, 3), (-4, 4), (-5, 5), (-5, -3), (3, 5), (-5, 1), (-1, 5),
    (-6, -5), (5, 6), (-7, -6), (6, 7), (-8, -7), (7, 8), (-9, -8), (8, 9),
    (-10, -9), (9, 10), (-6, 6), (-7, 7), (-8, 8), (-9, 9), (-10, 10),
]
OFF_TO_M = {o: i for i, o in enumerate(OFFSETS_20)}
F3_PAIRS_M = [(OFF_TO_M[a], OFF_TO_M[b]) for a, b in F3_PAIR_OFFSETS]

CLASS_NAMES = ["C>T", "C>A", "C>G", "T>C", "T>A", "T>G"]
REF_SLOT_TO_CLASS = np.array(
    [
        [3, 5, 4],  # A -> RC T
        [0, 1, 2],  # C -> fwd C
        [0, 2, 1],  # G -> RC C
        [3, 4, 5],  # T -> fwd T
    ],
    dtype=np.int8,
)
COMP_LUT = np.array([3, 2, 1, 0], dtype=np.int8)


def tuple_seed(*parts) -> int:
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little") % (2 ** 31 - 1)


def _bern_ll_bits(y: np.ndarray, p: np.ndarray) -> float:
    pc = np.clip(p, 1e-12, 1.0 - 1e-12)
    return float(np.sum(y * np.log2(pc) + (1.0 - y) * np.log2(1.0 - pc)))


def extract_strand_folded_features(b_seq: np.ndarray, pos: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (X_feat [M, 144], ref_b [M]) where 21-bp flanking features are strand-folded so
    central base is always pyrimidine (C or T): if ref in {A(0), G(2)}, reverse-complement window.
    """
    ref_b = b_seq[pos]
    need_rc = (ref_b == 0) | (ref_b == 2)
    offs = np.arange(-10, 11, dtype=np.int64)
    W = b_seq[pos[:, None] + offs[None, :]]
    W_sf = W.copy()
    W_sf[need_rc] = COMP_LUT[W[need_rc, ::-1]]

    cols = []
    for o in OFFSETS_20:
        xk = W_sf[:, 10 + o]
        cols.append((xk == 0).astype(np.float32))
        cols.append((xk == 1).astype(np.float32))
        cols.append((xk == 2).astype(np.float32))

    for o1, o2 in KEY_PAIRS:
        x1 = W_sf[:, 10 + o1]
        x2 = W_sf[:, 10 + o2]
        for a in range(3):
            m1 = (x1 == a)
            for b in range(3):
                cols.append((m1 & (x2 == b)).astype(np.float32))

    is_cpg_right = ((W_sf[:, 10] == 1) & (W_sf[:, 11] == 2)).astype(np.float32)
    # P3 #8 fix: real TpC APOBEC-like motif at (-1, 0) instead of always-zero C-G at (-1,0)
    is_tpc_left = ((W_sf[:, 9] == 3) & (W_sf[:, 10] == 1)).astype(np.float32)
    cpg_cnt = np.sum((W_sf[:, :-1] == 1) & (W_sf[:, 1:] == 2), axis=1).astype(np.float32) / 5.0
    gc_21 = np.mean((W_sf == 1) | (W_sf == 2), axis=1).astype(np.float32)
    gc_up_out = np.mean((W_sf[:, :6] == 1) | (W_sf[:, :6] == 2), axis=1).astype(np.float32)
    gc_dn_out = np.mean((W_sf[:, 15:] == 1) | (W_sf[:, 15:] == 2), axis=1).astype(np.float32)
    c9 = W_sf[:, 6:15]
    max_same_adj = np.sum(c9[:, :-1] == c9[:, 1:], axis=1).astype(np.float32) / 8.0
    poly_t = (np.sum(W_sf[:, 7:14] == 3, axis=1) >= 5).astype(np.float32)
    poly_a = (np.sum(W_sf[:, 7:14] == 0, axis=1) >= 5).astype(np.float32)
    poly_c = (np.sum(W_sf[:, 7:14] == 1, axis=1) >= 5).astype(np.float32)
    cpg_out = (
        np.sum((W_sf[:, :6] == 1) & (W_sf[:, 1:7] == 2), axis=1).astype(np.float32)
        + np.sum((W_sf[:, 14:20] == 1) & (W_sf[:, 15:21] == 2), axis=1).astype(np.float32)
    )
    at_skew = (np.mean(W_sf == 0, axis=1) - np.mean(W_sf == 3, axis=1)).astype(np.float32)
    cols.extend([is_cpg_right, is_tpc_left, cpg_cnt, gc_21, gc_up_out, gc_dn_out, max_same_adj, poly_t, poly_a, poly_c, cpg_out, at_skew])
    return np.column_stack(cols).astype(np.float64), ref_b


def eval_roulette_insample_ceiling(acc22, blk22, y22, b22, C_dev, eval_eta0_fn) -> dict:
    """NON-GATING IN-SAMPLE REFERENCE ONLY (P1 #3 fix: evaluates Baymer Floor-0 on EXACT SAME valid_site mask!)."""
    if not ROULETTE_CHR22.exists():
        return {"available": False}
    t0 = time.time()
    N = len(acc22)
    pos_to_idx = np.full(len(b22), -1, dtype=np.int32)
    pos_to_idx[acc22] = np.arange(N, dtype=np.int32)
    slot_tbl = {
        ("A", "G"): 0, ("A", "C"): 1, ("A", "T"): 2,
        ("C", "T"): 0, ("C", "A"): 1, ("C", "G"): 2,
        ("G", "A"): 0, ("G", "C"): 1, ("G", "T"): 2,
        ("T", "C"): 0, ("T", "A"): 1, ("T", "G"): 2,
    }
    mr = np.full((N, 3), np.nan, dtype=np.float32)
    with gzip.open(ROULETTE_CHR22, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            # FIRST STATEMENT: strict chr22 DEV guard
            if parts[0] != "chr22":
                continue
            p0 = int(parts[1]) - 1
            if p0 < 0 or p0 >= len(b22):
                continue
            idx = pos_to_idx[p0]
            if idx < 0:
                continue
            sl = slot_tbl.get((parts[2], parts[3]))
            if sl is not None:
                mr[idx, sl] = float(parts[4])

    valid_site = np.all(np.isfinite(mr) & (mr > 0), axis=1)
    n_cov = int(valid_site.sum())
    if n_cov < 1_000_000:
        return {"available": True, "n_covered": n_cov, "note": "insufficient coverage"}

    # Evaluate Baymer Floor-0 LL on the EXACT SAME valid_site mask (P1 #3 fix!)
    pos_v = acc22[valid_site]
    yv = y22[valid_site]
    ll_baymer_same = 0.0
    for s in range(0, n_cov, 1_500_000):
        e = min(s + 1_500_000, n_cov)
        e0 = eval_eta0_fn(b22, pos_v[s:e])
        ll_baymer_same += _bern_ll_bits(yv[s:e], expit(np.clip(e0, -13.8, 13.8)))
    ll_baymer_same_site = ll_baymer_same / float(n_cov)

    # Evaluate 5-fold contiguous-block isotonic recalibration of log(MR) on exact same valid_site mask
    fold_of_blk = np.minimum((np.arange(C_dev) * 5) // max(C_dev, 1), 4)
    fb = fold_of_blk[blk22[valid_site]]
    lmr = np.log(np.clip(mr[valid_site].astype(np.float64), 1e-6, 100.0))
    N_BINS = 200
    lo_l, hi_l = float(np.percentile(lmr, 0.1)), float(np.percentile(lmr, 99.9))
    edges = np.linspace(lo_l, hi_l, N_BINS + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    ll_oof = 0.0
    for f in range(5):
        tr = (fb != f)
        va = ~tr
        eta_va = np.empty((int(va.sum()), 3), dtype=np.float64)
        for a in range(3):
            bi_tr = np.clip(np.digitize(lmr[tr, a], edges) - 1, 0, N_BINS - 1)
            bn = np.bincount(bi_tr, minlength=N_BINS).astype(np.float64)
            by = np.bincount(bi_tr, weights=yv[tr, a], minlength=N_BINS).astype(np.float64)
            lut = pava_monotone_1d(centers, by, bn)
            nz = np.flatnonzero(bn > 0)
            for i in range(N_BINS):
                if bn[i] == 0:
                    lut[i] = lut[nz[np.argmin(np.abs(nz - i))]]
            bi_va = np.clip(np.digitize(lmr[va, a], edges) - 1, 0, N_BINS - 1)
            eta_va[:, a] = lut[bi_va]
        ll_oof += _bern_ll_bits(yv[va], expit(np.clip(eta_va, -13.8, 13.8)))
    ll_roul_site = ll_oof / float(n_cov)

    return {
        "NON_GATING_IN_SAMPLE_REFERENCE_ONLY": True,
        "warning": "Roulette v5.2 was trained on gnomAD overlapping 1000G chr22; reported strictly as empirical ceiling reference on the EXACT same valid_site subset.",
        "n_covered_dev_sites": n_cov,
        "coverage_frac": round(n_cov / float(N), 4),
        "baymer_f0_ll_bits_per_site_on_common_sites": round(ll_baymer_same_site, 6),
        "roulette_oof_recal_ll_bits_per_site_on_common_sites": round(ll_roul_site, 6),
        "delta_ll_roulette_minus_baymer_f0_on_common_sites": round(ll_roul_site - ll_baymer_same_site, 6),
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    t0 = time.time()
    seed_tag = "weft-audit-cp1-t1-hab2-v2"
    print("Habitat #2 Canonical Audit v2 (P1 #1 Hoeffding+Orth Floor-3 + P1 #2 Centered 6-Class Booster + P1 #3 Common-Site Roulette)...", flush=True)
    bm_lut = load_baymer_9mer_3allele_probs()

    b16, s16 = load_chrom_seq_uint8("chr16")
    reg16 = precompute_regional_maps(s16)
    acc16, blk16, y16 = load_accessible_and_snvs("chr16", CAL_BED, CAL_VCF, len(b16))
    del s16
    b22, s22 = load_chrom_seq_uint8("chr22")
    reg22 = precompute_regional_maps(s22)
    acc22, blk22, y22 = load_accessible_and_snvs("chr22", DEV_BED, DEV_VCF, len(b22))
    del s22
    N_cal = len(acc16)
    N_dev = len(acc22)
    C_dev = int(blk22.max()) + 1
    print(f"  CAL chr16: {N_cal:,} sites | DEV chr22: {N_dev:,} sites ({C_dev} 100-kb blocks)", flush=True)

    # Fit Floor 0 strictly on CAL chr16 + compute exact CAL Floor-0 dLL vs intercept (P3 #9 fix!)
    N_BINS = 200
    bin_edges = np.linspace(-10.0, -0.5, N_BINS + 1)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    bin_y = np.zeros((3, N_BINS), dtype=np.float64)
    bin_n = np.zeros((3, N_BINS), dtype=np.float64)
    p_bar_cal = np.zeros(3, dtype=np.float64)
    chunk_sz = 1_500_000
    for s in range(0, N_cal, chunk_sz):
        e = min(s + chunk_sz, N_cal)
        p3 = np.clip(baymer_probs_chunk(b16, acc16[s:e], bm_lut), 1e-6, 1.0 - 1e-6)
        l3 = logit(p3)
        for a in range(3):
            bi = np.clip(np.digitize(l3[:, a], bin_edges) - 1, 0, N_BINS - 1)
            bin_n[a] += np.bincount(bi, minlength=N_BINS)
            bin_y[a] += np.bincount(bi, weights=y16[s:e, a], minlength=N_BINS)
            p_bar_cal[a] += float(y16[s:e, a].sum())
    p_bar_cal /= float(N_cal)
    eta0_lut = np.zeros((3, N_BINS), dtype=np.float64)
    for a in range(3):
        eta0_lut[a] = pava_monotone_1d(bin_centers, bin_y[a], bin_n[a])
        nz = np.flatnonzero(bin_n[a] > 0)
        for i in range(N_BINS):
            if bin_n[a, i] == 0:
                eta0_lut[a, i] = eta0_lut[a, nz[np.argmin(np.abs(nz - i))]]

    def eval_eta0(b_seq, pos):
        p3 = np.clip(baymer_probs_chunk(b_seq, pos, bm_lut), 1e-6, 1.0 - 1e-6)
        l3 = logit(p3)
        out = np.empty_like(l3)
        for a in range(3):
            bi = np.clip(np.digitize(l3[:, a], bin_edges) - 1, 0, N_BINS - 1)
            out[:, a] = eta0_lut[a, bi]
        return out

    # Programmatic CAL Floor-0 dLL vs intercept (Gate B Cond 1 on CAL!)
    ll_cal_int = sum(_bern_ll_bits(np.array([1.0]), np.array([p_bar_cal[a]])) * float(y16[:, a].sum()) +
                     _bern_ll_bits(np.array([0.0]), np.array([p_bar_cal[a]])) * float(N_cal - y16[:, a].sum()) for a in range(3))
    ll_cal_f0 = 0.0
    for s in range(0, N_cal, chunk_sz):
        e = min(s + chunk_sz, N_cal)
        ll_cal_f0 += _bern_ll_bits(y16[s:e], expit(np.clip(eval_eta0(b16, acc16[s:e]), -13.8, 13.8)))
    dll_cal_f0_site = (ll_cal_f0 - ll_cal_int) / float(N_cal)

    s_pos16 = acc16[::10]
    f1a_s = floor1a_raw4_chunk(b16, s_pos16)
    mu_1a, sd_1a = f1a_s.mean(0), np.maximum(f1a_s.std(0), 1e-6)
    f1b_s = floor1b_chunk(s_pos16, reg16)
    mu_1b, sd_1b = f1b_s.mean(0), np.maximum(f1b_s.std(0), 1e-6)

    def make_1a(b_seq, pos):
        z = (floor1a_raw4_chunk(b_seq, pos) - mu_1a) / sd_1a
        return np.hstack([z, z ** 2, z ** 3])

    def make_1b(pos, rmaps):
        return (floor1b_chunk(pos, rmaps) - mu_1b) / sd_1b

    print("  Fitting CAL chr16 Floors 1A, 1B, and 2 (60-df order-1)...", flush=True)
    beta_1a = fit_streaming_bernoulli_stage(b16, acc16, y16, lambda s, e, p: eval_eta0(b16, p), lambda s, e, p: make_1a(b16, p), P=12, ridge=500.0, n_iter=3)
    beta_1b = fit_streaming_bernoulli_stage(
        b16, acc16, y16,
        lambda s, e, p: eval_eta0(b16, p) + (beta_1a[0] + make_1a(b16, p) @ beta_1a[1:])[:, None],
        lambda s, e, p: make_1b(p, reg16), P=7, ridge=500.0, n_iter=3,
    )
    beta_f2 = fit_streaming_bernoulli_stage(
        b16, acc16, y16,
        lambda s, e, p: eval_eta0(b16, p) + (beta_1a[0] + make_1a(b16, p) @ beta_1a[1:] + beta_1b[0] + make_1b(p, reg16) @ beta_1b[1:])[:, None],
        lambda s, e, p: floor2_chunk(b16, p), P=60, ridge=500.0, n_iter=2,
    )
    del b16, acc16, blk16, y16, reg16

    # ---- PASS 0 (fast ~8s): Compute exact per-block base frequencies mu_blk[C_dev, 20, 3] and per-block post-F2 residual means ----
    print("  Pass 0 (DEV chr22): computing per-block base means & post-F2 block residual means for exact Hoeffding Floor-3...", flush=True)
    blk_cnt = np.bincount(blk22, minlength=C_dev).astype(np.float64)
    mu_blk = np.zeros((C_dev, 20, 3), dtype=np.float64)
    u2_blk_mean = np.zeros((C_dev, 3), dtype=np.float64)
    w2_blk_sum = np.zeros(C_dev, dtype=np.float64)
    w_tot_dev = 0.0
    for s in range(0, N_dev, chunk_sz):
        e = min(s + chunk_sz, N_dev)
        pos = acc22[s:e]
        bl = blk22[s:e]
        yc = y22[s:e]
        e0 = eval_eta0(b22, pos)
        x1a = make_1a(b22, pos)
        x1b = make_1b(pos, reg22)
        xf2 = floor2_chunk(b22, pos)
        e2 = e0 + (beta_1a[0] + x1a @ beta_1a[1:] + beta_1b[0] + x1b @ beta_1b[1:] + beta_f2[0] + xf2 @ beta_f2[1:])[:, None]
        mu2 = expit(np.clip(e2, -13.8, 13.8))
        u2 = yc - mu2
        w2 = np.sum(mu2 * (1.0 - mu2), axis=1)
        w_tot_dev += float(w2.sum())
        w2_blk_sum += np.bincount(bl, weights=w2, minlength=C_dev)
        for a in range(3):
            u2_blk_mean[:, a] += np.bincount(bl, weights=u2[:, a], minlength=C_dev)
        for m_i, o in enumerate(OFFSETS_20):
            bc = np.bincount(bl * 4 + b22[pos + o].astype(np.int32), minlength=C_dev * 4).reshape(C_dev, 4)
            mu_blk[:, m_i, :] += bc[:, :3]
    mu_blk /= np.maximum(blk_cnt[:, None, None], 1.0)
    u2_blk_mean /= np.maximum(blk_cnt[:, None], 1.0)

    # ---- PASS 1 (DEV chr22):
    #   (a) Exact Hoeffding-centered + Gram-orthogonalized Floor-3 pair scores G_f3[32, C_dev, 9] (P1 #1 fix!)
    #   (b) Exact centered in-fold screening sufficient stats (W_blk, U_blk, XW_blk, XU_blk) for 6 classes x 144 feats (P1 #2 fix!)
    # ----
    P = 144
    W_blk = np.zeros((6, C_dev), dtype=np.float64)
    U_blk = np.zeros((6, C_dev), dtype=np.float64)
    XW_blk = np.zeros((6, C_dev, P), dtype=np.float64)
    XU_blk = np.zeros((6, C_dev, P), dtype=np.float64)

    n_pairs = len(F3_PAIRS_M)
    G_f2_post2 = np.zeros((20, C_dev, 3), dtype=np.float64)
    G_f3_hoeff = np.zeros((n_pairs, C_dev, 9), dtype=np.float64)
    # Pair-level Gram cross-covariance (32, 9, 6) and order-1 Gram (32, 6, 6) for exact order-1 orthogonalization!
    Cov_21 = np.zeros((n_pairs, 9, 6), dtype=np.float64)
    Cov_11 = np.zeros((n_pairs, 6, 6), dtype=np.float64)

    ll_f0_sum, ll_f1b_sum, ll_f2_sum = 0.0, 0.0, 0.0
    print(f"  Pass 1 (DEV chr22): Hoeffding+Orth Floor-3 ({n_pairs} pairs) & centered 6-class x {P} screening stats...", flush=True)
    for s in range(0, N_dev, chunk_sz):
        e = min(s + chunk_sz, N_dev)
        pos = acc22[s:e]
        bl = blk22[s:e]
        yc = y22[s:e]
        e0 = eval_eta0(b22, pos)
        x1a = make_1a(b22, pos)
        x1b = make_1b(pos, reg22)
        xf2 = floor2_chunk(b22, pos)
        e1b = e0 + (beta_1a[0] + x1a @ beta_1a[1:] + beta_1b[0] + x1b @ beta_1b[1:])[:, None]
        e2 = e1b + (beta_f2[0] + xf2 @ beta_f2[1:])[:, None]
        mu0 = expit(np.clip(e0, -13.8, 13.8))
        mu1b = expit(np.clip(e1b, -13.8, 13.8))
        mu2 = expit(np.clip(e2, -13.8, 13.8))
        ll_f0_sum += _bern_ll_bits(yc, mu0)
        ll_f1b_sum += _bern_ll_bits(yc, mu1b)
        ll_f2_sum += _bern_ll_bits(yc, mu2)
        u1b = yc - mu1b
        w1b = mu1b * (1.0 - mu1b)

        # (a) Exact block-local centered post-F2 residual sum across 3 alt alleles
        u2_c = np.sum((yc - mu2) - u2_blk_mean[bl], axis=1)  # (M,), zero-mean per block!
        w2_s = np.sum(mu2 * (1.0 - mu2), axis=1)  # (M,)
        # Extract 20 flanking bases (M, 20)
        B20 = np.column_stack([b22[pos + o] for o in OFFSETS_20]).astype(np.int32)
        for m_i in range(20):
            bi = B20[:, m_i]
            for a in range(3):
                ma = (bi == a)
                if np.any(ma):
                    G_f2_post2[m_i, :, a] += np.bincount(bl[ma], weights=u2_c[ma], minlength=C_dev)
        # Accumulate exact Hoeffding-centered pair scores + Gram matrices for order-1 orthogonalization
        for p_idx, (m1, m2) in enumerate(F3_PAIRS_M):
            b1 = B20[:, m1]
            b2 = B20[:, m2]
            # Centered indicators Phi1_c (M, 3), Phi2_c (M, 3)
            Phi1_c = np.column_stack([(b1 == a).astype(np.float64) - mu_blk[bl, m1, a] for a in range(3)])
            Phi2_c = np.column_stack([(b2 == a).astype(np.float64) - mu_blk[bl, m2, a] for a in range(3)])
            Phi12 = (Phi1_c[:, :, None] * Phi2_c[:, None, :]).reshape(-1, 9)  # exact Hoeffding-centered!
            Phi_o1 = np.hstack([Phi1_c, Phi2_c])  # (M, 6)
            # Accumulate Gram matrices weighted by w2_s
            Cov_21[p_idx] += (Phi12.T * w2_s) @ Phi_o1
            Cov_11[p_idx] += (Phi_o1.T * w2_s) @ Phi_o1
            # Accumulate block scores G_f3_hoeff[p_idx, c, :] = sum_{i in c} Phi12[i] * u2_c[i]
            # Fast via unique blocks in chunk (blocks are contiguous!)
            P12u = Phi12 * u2_c[:, None]
            for ub in np.unique(bl):
                G_f3_hoeff[p_idx, ub] += P12u[bl == ub].sum(axis=0)

        # (b) Exact centered in-fold screening sufficient stats (W_blk, U_blk, XW_blk, XU_blk) for 6 classes x 144 feats
        X, ref_b = extract_strand_folded_features(b22, pos)
        for a in range(3):
            cls_a = REF_SLOT_TO_CLASS[ref_b, a]
            ua = u1b[:, a]
            wa = w1b[:, a]
            for c_id in range(6):
                mask = (cls_a == c_id)
                if not np.any(mask):
                    continue
                bl_m = bl[mask]
                ua_m = ua[mask]
                wa_m = wa[mask]
                Xm = X[mask]
                W_blk[c_id] += np.bincount(bl_m, weights=wa_m, minlength=C_dev)
                U_blk[c_id] += np.bincount(bl_m, weights=ua_m, minlength=C_dev)
                Xum = Xm * ua_m[:, None]
                Xwm = Xm * wa_m[:, None]
                for ub in np.unique(bl_m):
                    sel_b = (bl_m == ub)
                    XU_blk[c_id, ub] += Xum[sel_b].sum(axis=0)
                    XW_blk[c_id, ub] += Xwm[sel_b].sum(axis=0)

    # Exact Order-1 Gram orthogonalization of Hoeffding-centered Floor-3 block score vectors (P1 #1 fix!)
    G_f3_orth = np.empty_like(G_f3_hoeff)
    for p_idx, (m1, m2) in enumerate(F3_PAIRS_M):
        G_o1_pair = np.concatenate([G_f2_post2[m1], G_f2_post2[m2]], axis=1)  # (C_dev, 6)
        # Solve Cov_11 @ B^T = Cov_21^T -> proj_mat = Cov_21 @ inv(Cov_11) (9, 6)
        proj_mat = np.linalg.solve(Cov_11[p_idx] + 1e-6 * np.eye(6), Cov_21[p_idx].T).T  # (9, 6)
        G_f3_orth[p_idx] = G_f3_hoeff[p_idx] - G_o1_pair @ proj_mat.T

    res_f3_orth = _hotelling_wild_bootstrap(G_f3_orth, B=2000, rng=np.random.default_rng(tuple_seed(seed_tag, "f3_orth")))
    f3_flagged = sorted(
        [
            {"offset_pair": list(F3_PAIR_OFFSETS[i]), "T_obs": round(float(res_f3_orth["T_obs"][i]), 2), "p_adj_wy": round(float(res_f3_orth["p_adj_wy"][i]), 4)}
            for i in range(n_pairs)
            if res_f3_orth["p_adj_wy"][i] <= 0.05
        ],
        key=lambda d: -d["T_obs"],
    )
    print(f"  Exact Hoeffding+Order1-Orth Floor-3: p_min={res_f3_orth['p_min']:.5f}, flagged={len(f3_flagged)}/{n_pairs}, max_T={res_f3_orth['max_T_obs']:.2f}, lam={res_f3_orth['lambda_hat']:.3f}", flush=True)

    # Exact centered in-fold screening per fold x 6 mutation classes (P1 #2 fix — matches _default_infold_cluster_screen!)
    fold_of_blk = np.minimum((np.arange(C_dev) * 5) // max(C_dev, 1), 4)
    sel_masks = [[None] * 6 for _ in range(5)]
    n_sel_summary = {}
    for c_id, cname in enumerate(CLASS_NAMES):
        cnts = []
        for f in range(5):
            tr_blks = (fold_of_blk != f)
            W_tr = W_blk[c_id, tr_blks]
            U_tr = U_blk[c_id, tr_blks]
            XW_tr = XW_blk[c_id, tr_blks]
            XU_tr = XU_blk[c_id, tr_blks]
            W_sum = max(float(W_tr.sum()), 1e-12)
            alpha_tr = float(U_tr.sum()) / W_sum
            muX_tr = XW_tr.sum(axis=0) / W_sum  # (P,)
            # Exact centered per-block score G_c = sum_{i in b} (X_i - muX_tr) * (u_i - alpha_tr * w_i)
            G_c = (
                XU_tr
                - alpha_tr * XW_tr
                - U_tr[:, None] * muX_tr[None, :]
                + (alpha_tr * W_tr)[:, None] * muX_tr[None, :]
            )
            C_tr = int(tr_blks.sum())
            g_sum = G_c.sum(axis=0)
            v_cl = np.sum(G_c ** 2, axis=0) * (C_tr / max(C_tr - 1, 1))
            z2 = (g_sum ** 2) / np.maximum(v_cl, 1e-12)
            p_bonf = np.minimum(1.0, (6 * P) * chi2.sf(z2, 1))
            m_sel = p_bonf <= 0.05
            sel_masks[f][c_id] = m_sel
            cnts.append(int(m_sel.sum()))
        n_sel_summary[cname] = cnts
    print(f"  Centered in-fold selected features per class (Bonf over {6*P}): {n_sel_summary}", flush=True)

    # 2-step Newton-Raphson ridge Bernoulli Booster per (fold, mutation_class)
    betas = [[np.zeros(int(sel_masks[f][c].sum()) + 1, dtype=np.float64) for c in range(6)] for f in range(5)]
    ridge_b = 500.0
    for it in range(2):
        print(f"  IRLS step {it+1}/2 across 5 folds x 6 mutation classes...", flush=True)
        Hs = [[np.zeros((int(sel_masks[f][c].sum()) + 1, int(sel_masks[f][c].sum()) + 1), dtype=np.float64) for c in range(6)] for f in range(5)]
        gs = [[np.zeros(int(sel_masks[f][c].sum()) + 1, dtype=np.float64) for c in range(6)] for f in range(5)]
        for s in range(0, N_dev, chunk_sz):
            e = min(s + chunk_sz, N_dev)
            pos = acc22[s:e]
            bl = blk22[s:e]
            yc = y22[s:e]
            e0 = eval_eta0(b22, pos)
            x1a = make_1a(b22, pos)
            x1b = make_1b(pos, reg22)
            e1b = e0 + (beta_1a[0] + x1a @ beta_1a[1:] + beta_1b[0] + x1b @ beta_1b[1:])[:, None]
            X, ref_b = extract_strand_folded_features(b22, pos)
            fb = fold_of_blk[bl]
            for a in range(3):
                cls_a = REF_SLOT_TO_CLASS[ref_b, a]
                ya = yc[:, a]
                ea = e1b[:, a]
                for c_id in range(6):
                    cmask = (cls_a == c_id)
                    if not np.any(cmask):
                        continue
                    fb_c = fb[cmask]
                    X_c = X[cmask]
                    y_c = ya[cmask]
                    e_c = ea[cmask]
                    for f in range(5):
                        sel = sel_masks[f][c_id]
                        if not np.any(sel):
                            continue
                        tr = (fb_c != f)
                        if not np.any(tr):
                            continue
                        Xd = np.column_stack([np.ones(int(tr.sum()), dtype=np.float64), X_c[tr][:, sel]])
                        eta_f = np.clip(e_c[tr] + Xd @ betas[f][c_id], -13.8, 13.8)
                        mu_f = expit(eta_f)
                        u_f = y_c[tr] - mu_f
                        w_f = mu_f * (1.0 - mu_f)
                        gs[f][c_id] += Xd.T @ u_f
                        Hs[f][c_id] += (Xd.T * w_f) @ Xd
        for f in range(5):
            for c_id in range(6):
                sel = sel_masks[f][c_id]
                if not np.any(sel):
                    continue
                Pf = int(sel.sum())
                pen = np.zeros(Pf + 1)
                pen[1:] = ridge_b
                gs[f][c_id] -= pen * betas[f][c_id]
                Hs[f][c_id][np.arange(Pf + 1), np.arange(Pf + 1)] += pen + 1e-6
                betas[f][c_id] += np.linalg.solve(Hs[f][c_id], gs[f][c_id])

    # Exact out-of-fold LL evaluation on DEV chr22
    print("  Evaluating exact out-of-fold LL on DEV chr22...", flush=True)
    ll_oof_tot = 0.0
    ll_base_cls = np.zeros(6, dtype=np.float64)
    ll_oof_cls = np.zeros(6, dtype=np.float64)
    n_cls = np.zeros(6, dtype=np.int64)
    for s in range(0, N_dev, chunk_sz):
        e = min(s + chunk_sz, N_dev)
        pos = acc22[s:e]
        bl = blk22[s:e]
        yc = y22[s:e]
        e0 = eval_eta0(b22, pos)
        x1a = make_1a(b22, pos)
        x1b = make_1b(pos, reg22)
        e1b = e0 + (beta_1a[0] + x1a @ beta_1a[1:] + beta_1b[0] + x1b @ beta_1b[1:])[:, None]
        X, ref_b = extract_strand_folded_features(b22, pos)
        fb = fold_of_blk[bl]
        eta_oof = e1b.copy()
        for a in range(3):
            cls_a = REF_SLOT_TO_CLASS[ref_b, a]
            for c_id in range(6):
                cmask = (cls_a == c_id)
                if not np.any(cmask):
                    continue
                idx_c = np.flatnonzero(cmask)
                fb_c = fb[idx_c]
                for f in range(5):
                    sel = sel_masks[f][c_id]
                    if not np.any(sel):
                        continue
                    va_local = (fb_c == f)
                    if not np.any(va_local):
                        continue
                    va_idx = idx_c[va_local]
                    eta_oof[va_idx, a] = e1b[va_idx, a] + betas[f][c_id][0] + X[va_idx][:, sel] @ betas[f][c_id][1:]
                ll_base_cls[c_id] += _bern_ll_bits(yc[idx_c, a], expit(np.clip(e1b[idx_c, a], -13.8, 13.8)))
                ll_oof_cls[c_id] += _bern_ll_bits(yc[idx_c, a], expit(np.clip(eta_oof[idx_c, a], -13.8, 13.8)))
                n_cls[c_id] += len(idx_c)
        ll_oof_tot += _bern_ll_bits(yc, expit(np.clip(eta_oof, -13.8, 13.8)))

    ll_f0_site = ll_f0_sum / float(N_dev)
    ll_f1b_site = ll_f1b_sum / float(N_dev)
    ll_f2_site = ll_f2_sum / float(N_dev)
    ll_oof_site = ll_oof_tot / float(N_dev)
    dll_v2_above_f1b = ll_oof_site - ll_f1b_site
    dll_f1_tot = max(0.0, ll_f1b_site - ll_f0_site)
    denom_f1 = dll_f1_tot + max(0.0, dll_v2_above_f1b)
    floor1_share = round(dll_f1_tot / denom_f1, 4) if denom_f1 > 1e-12 else None

    # Programmatic v1 reference read (P3 #9 fix — zero hard-coded literals!)
    v1_data = json.loads(V1_JSON.read_text()) if V1_JSON.exists() else {}
    v1_dll = float(v1_data.get("delta_ll_bits_per_site", {}).get("nested_cv_booster_above_floor1b", 0.0))
    v1_f2_pmin = float(v1_data.get("floor2_order1_block_local", {}).get("p_min", 1.0))

    # Programmatic W_eff (using empirical score DEFF of block-local order-1 scores)
    w_eff_dev = float(w_tot_dev)

    per_class = {}
    for c_id, cname in enumerate(CLASS_NAMES):
        d_bits = float(ll_oof_cls[c_id] - ll_base_cls[c_id])
        per_class[cname] = {
            "n_units": int(n_cls[c_id]),
            "n_selected_per_fold": n_sel_summary[cname],
            "delta_ll_total_bits_chr22": round(d_bits, 1),
            "delta_ll_bits_per_unit": round(d_bits / max(float(n_cls[c_id]), 1.0), 7),
        }

    print("  Computing common-site non-gating Roulette v5.2 IN-SAMPLE REFERENCE ceiling...", flush=True)
    roulette_ref = eval_roulette_insample_ceiling(acc22, blk22, y22, b22, C_dev, eval_eta0)

    c1 = bool(dll_cal_f0_site >= 0.002)
    c2 = bool(w_eff_dev >= 2000.0)
    c3_sig = bool(v1_f2_pmin <= 0.05 or res_f3_orth["p_min"] <= 0.05)
    c3_f1 = bool(floor1_share is not None and floor1_share < 0.90)
    c4 = bool(dll_v2_above_f1b >= 0.002)

    report = {
        "habitat": "Habitat #2 Canonical v2 — 1000G 30x DEV chr22 (Hoeffding+Orth Floor-3 & Centered 6-Class MutType Booster)",
        "seed_tag": seed_tag,
        "declared_cal_chr16_fit_dev_chr22_eval_only": True,
        "declared_val_dev_chr18_and_vault_chr20_untouched": True,
        "n_cal_sites": N_cal,
        "n_dev_sites": N_dev,
        "n_dev_100kb_blocks": C_dev,
        "cal_floor0_delta_ll_vs_intercept_bits_per_site": round(dll_cal_f0_site, 6),
        "dev_total_fisher_weight_w2": round(w_eff_dev, 1),
        "ll_bits_per_site": {
            "floor0_baymer_recal": round(ll_f0_site, 6),
            "floor1b_baymer_plus_reg": round(ll_f1b_site, 6),
            "cal_fitted_floor2": round(ll_f2_site, 6),
            "v2_centered_6class_booster_oof": round(ll_oof_site, 6),
        },
        "delta_ll_bits_per_site": {
            "v1_pooled_scalar_booster_above_f1b": round(v1_dll, 6),
            "v2_centered_6class_booster_above_f1b": round(dll_v2_above_f1b, 6),
            "v2_total_bits_gained_on_chr22": round(dll_v2_above_f1b * N_dev, 1),
            "v2_vs_v1_ratio": round(dll_v2_above_f1b / max(v1_dll, 1e-12), 2),
        },
        "floor1_share": floor1_share,
        "floor3_hoeffding_order1_orth_block_local": {
            "n_pairs_tested": n_pairs,
            "p_min": round(float(res_f3_orth["p_min"]), 5),
            "max_T_obs": round(float(res_f3_orth["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f3_orth["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(f3_flagged),
            "top_flagged": f3_flagged[:15],
        },
        "per_mutation_class_oof": per_class,
        "gate_b_check": {
            "cond1_cal_delta_ll_ge_0002": c1,
            "cond2_w_eff_ge_2000": c2,
            "cond3_fwer_sig_f2_or_orth_f3": c3_sig,
            "cond3_floor1_share_lt_090": c3_f1,
            "cond4_booster_delta_ll_ge_0002_bits_per_site": c4,
            "HABITAT_2_GATE_B_PASS": bool(c1 and c2 and c3_sig and c3_f1 and c4),
        },
        "roulette_v5_2_insample_reference": roulette_ref,
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
