#!/usr/bin/env python3
"""CP1-T1 Habitat #2 SANDBOX v2: 6-Class Mutation-Type-Specific Contiguous-Block Nested-CV Booster
on 1000G 30x DEV chr22 (25.24M accessible sites = 75.7M site x allele units, 353 100-kb blocks),
plus non-gating Roulette v5.2 IN-SAMPLE REFERENCE ceiling diagnostic.

Why v2? In v1 (cp1_habitat2_germline_dev.py), the Booster added a single scalar logit shift
identical across all 3 alternate alleles (ts, tv1, tv2) and pooling A:T & C:G central bases ->
+0.000329 bits/site despite massive Floor-2/3 signal (17/20 pos, 23/32 pairs, p=0.0005).
In germline mutagenesis, flanking & motif effects beyond 9-mer are strongly mutation-type-specific
(6 canonical pyrimidine-centered strand-folded classes: C>T, C>A, C>G, T>C, T>A, T>G).

STRICT TWO-VAULT GUARD:
  - First statement in every parser skips VAL_DEV (chr18) and VAULT_FINAL (chr20).
  - Floors 0, 1A, 1B fitted STRICTLY on CAL chr16 (172.8M units).
  - Contiguous-block 5-fold Nested-CV Booster screens and fits STRICTLY inside each DEV training fold.
  - Roulette v5.2 is explicitly tagged NON_GATING_IN_SAMPLE_REFERENCE_ONLY (gnomAD/1000G overlap).
"""
import gzip
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "8")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")

import numpy as np
from scipy.special import expit, logit
from scipy.stats import chi2

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "pilot"))

from cp1_habitat2_germline_dev import (
    CAL_BED,
    CAL_VCF,
    DEV_BED,
    DEV_VCF,
    baymer_probs_chunk,
    fit_streaming_bernoulli_stage,
    floor1a_raw4_chunk,
    floor1b_chunk,
    load_accessible_and_snvs,
    load_baymer_9mer_3allele_probs,
    load_chrom_seq_uint8,
    pava_monotone_1d,
    precompute_regional_maps,
)


def _bern_ll_bits(y: np.ndarray, p: np.ndarray) -> float:
    pc = np.clip(p, 1e-12, 1.0 - 1e-12)
    return float(np.sum(y * np.log2(pc) + (1.0 - y) * np.log2(1.0 - pc)))

ROULETTE_CHR22 = Path("/home/oliver/code/WEFT/data/germline/roulette_chr22.tsv.gz")
OUT_JSON = ROOT / "results/cp1_habitat2_germline_dev_v2_muttype.json"

# 20 flanking offsets [-10..-1, +1..+10] relative to strand-folded pyrimidine center (C or T)
OFFSETS_20 = [-10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
# Top 8 biological interaction pairs (including outside-9-mer pairs flagged in v1 Floor 3!)
KEY_PAIRS = [(-5, 1), (-5, -3), (3, 5), (-1, 1), (-2, -1), (1, 2), (-5, -4), (4, 5)]
CLASS_NAMES = ["C>T", "C>A", "C>G", "T>C", "T>A", "T>G"]
# Mapping from (ref_base in {0:A,1:C,2:G,3:T}, alt_slot in {0:ts,1:tv1,2:tv2}):
# Remember alt_slot order in cp1_habitat2_germline_dev.py:
#   A(0): [G(ts), C(tv1), T(tv2)] -> RC T: [C(T>C), G(T>G), A(T>A)] -> classes [3, 5, 4]
#   C(1): [T(ts), A(tv1), G(tv2)] -> fwd C: [T(C>T), A(C>A), G(C>G)] -> classes [0, 1, 2]
#   G(2): [A(ts), C(tv1), T(tv2)] -> RC C: [T(C>T), G(C>G), A(C>A)] -> classes [0, 2, 1]
#   T(3): [C(ts), A(tv1), G(tv2)] -> fwd T: [C(T>C), A(T>A), G(T>G)] -> classes [3, 4, 5]
REF_SLOT_TO_CLASS = np.array(
    [
        [3, 5, 4],  # A -> RC T
        [0, 1, 2],  # C -> fwd C
        [0, 2, 1],  # G -> RC C
        [3, 4, 5],  # T -> fwd T
    ],
    dtype=np.int8,
)
# Also map raw base (0..3) -> complement base (3-b)
COMP_LUT = np.array([3, 2, 1, 0], dtype=np.int8)


def extract_strand_folded_features(b_seq: np.ndarray, pos: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (X_feat [M, P], ref_b [M]) where 21-bp flanking features are strand-folded so
    central base is always pyrimidine (C or T): if ref in {A(0), G(2)}, reverse-complement window!
    Features (P = 60 + 72 + 12 = 144):
      - 60 order-1 indicators across [-10..-1, +1..+10] (3 bases A,C,G per offset)
      - 72 order-2 indicators across KEY_PAIRS (8 pairs x 9 cells)
      - 12 biological motif/context indicators (CpG at 0/+1, CpG at -1/0, local CpG count,
        local GC, poly-A/T/G/C runs >=4, outside-9-mer [-10..-5] GC, [+5..+10] GC,
        CAAT/TTAA/CG-flank indicators).
    """
    M = len(pos)
    ref_b = b_seq[pos]  # 0:A, 1:C, 2:G, 3:T
    need_rc = (ref_b == 0) | (ref_b == 2)

    # Extract 21-bp window [pos-10 .. pos+10] as (M, 21) in {0,1,2,3}
    offs = np.arange(-10, 11, dtype=np.int64)
    W = b_seq[pos[:, None] + offs[None, :]]  # (M, 21)
    # Strand-fold rows where ref is purine (A or G)
    W_sf = W.copy()
    W_sf[need_rc] = COMP_LUT[W[need_rc, ::-1]]

    # 1. Order-1 (60 cols): offsets != 0 (indices 0..9, 11..20)
    idx_o1 = [10 + o for o in OFFSETS_20]
    cols = []
    for k in idx_o1:
        xk = W_sf[:, k]
        cols.append((xk == 0).astype(np.float32))
        cols.append((xk == 1).astype(np.float32))
        cols.append((xk == 2).astype(np.float32))

    # 2. Order-2 KEY_PAIRS (72 cols)
    for o1, o2 in KEY_PAIRS:
        x1 = W_sf[:, 10 + o1]
        x2 = W_sf[:, 10 + o2]
        for a in range(3):
            m1 = (x1 == a)
            for b in range(3):
                cols.append((m1 & (x2 == b)).astype(np.float32))

    # 3. Motif & flanking structure features (12 cols)
    is_cpg_right = ((W_sf[:, 10] == 1) & (W_sf[:, 11] == 2)).astype(np.float32)
    is_cpg_left = ((W_sf[:, 9] == 1) & (W_sf[:, 10] == 2)).astype(np.float32)
    cpg_cnt = np.sum((W_sf[:, :-1] == 1) & (W_sf[:, 1:] == 2), axis=1).astype(np.float32) / 5.0
    gc_21 = np.mean((W_sf == 1) | (W_sf == 2), axis=1).astype(np.float32)
    gc_up_out = np.mean((W_sf[:, :6] == 1) | (W_sf[:, :6] == 2), axis=1).astype(np.float32)
    gc_dn_out = np.mean((W_sf[:, 15:] == 1) | (W_sf[:, 15:] == 2), axis=1).astype(np.float32)
    # Homopolymer / polypurine / polypyrimidine indicators around center [-4..+4]
    c9 = W_sf[:, 6:15]
    max_same_adj = np.sum(c9[:, :-1] == c9[:, 1:], axis=1).astype(np.float32) / 8.0
    poly_t = (np.sum(W_sf[:, 7:14] == 3, axis=1) >= 5).astype(np.float32)
    poly_a = (np.sum(W_sf[:, 7:14] == 0, axis=1) >= 5).astype(np.float32)
    poly_c = (np.sum(W_sf[:, 7:14] == 1, axis=1) >= 5).astype(np.float32)
    # Alternating CpG / CG-rich outside flank (CpG island proxy)
    cpg_out = np.sum((W_sf[:, :6] == 1) & (W_sf[:, 1:7] == 2), axis=1).astype(np.float32) + np.sum(
        (W_sf[:, 14:20] == 1) & (W_sf[:, 15:21] == 2), axis=1
    ).astype(np.float32)
    at_skew = (np.mean(W_sf == 0, axis=1) - np.mean(W_sf == 3, axis=1)).astype(np.float32)
    cols.extend([is_cpg_right, is_cpg_left, cpg_cnt, gc_21, gc_up_out, gc_dn_out, max_same_adj, poly_t, poly_a, poly_c, cpg_out, at_skew])

    X = np.column_stack(cols).astype(np.float64)
    return X, ref_b


def eval_roulette_insample_ceiling(acc22: np.ndarray, blk22: np.ndarray, y22: np.ndarray, b22: np.ndarray, C_dev: int) -> dict:
    """NON-GATING IN-SAMPLE REFERENCE ONLY: compute Roulette v5.2 LL on the exact same DEV chr22 sites."""
    if not ROULETTE_CHR22.exists():
        return {"available": False}
    t0 = time.time()
    N = len(acc22)
    # Map 0-based genomic position -> index in acc22
    pos_to_idx = np.full(len(b22), -1, dtype=np.int32)
    pos_to_idx[acc22] = np.arange(N, dtype=np.int32)
    # Alt-slot mapping matching cp1_habitat2_germline_dev.py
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

    # Evaluate 5-fold contiguous-block isotonic recalibration of log(MR) on covered DEV sites
    fold_of_blk = np.minimum((np.arange(C_dev) * 5) // max(C_dev, 1), 4)
    fb = fold_of_blk[blk22[valid_site]]
    lmr = np.log(np.clip(mr[valid_site].astype(np.float64), 1e-6, 100.0))
    yv = y22[valid_site]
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

    return {
        "NON_GATING_IN_SAMPLE_REFERENCE_ONLY": True,
        "warning": "Roulette v5.2 was trained on gnomAD overlapping 1000G chr22; reported strictly as empirical upper-bound reference, NEVER as an out-of-sample competitor.",
        "n_covered_dev_sites": n_cov,
        "coverage_frac": round(n_cov / float(N), 4),
        "roulette_oof_recal_ll_bits_per_site": round(ll_oof / float(n_cov), 6),
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    t0 = time.time()
    print("Habitat #2 SANDBOX v2: 6-Class Mutation-Type-Specific Nested-CV Booster (CAL chr16 -> DEV chr22)...", flush=True)
    bm_lut = load_baymer_9mer_3allele_probs()

    b16, s16 = load_chrom_seq_uint8("chr16")
    reg16 = precompute_regional_maps(s16)
    acc16, blk16, y16 = load_accessible_and_snvs("chr16", CAL_BED, CAL_VCF, len(b16))
    del s16
    b22, s22 = load_chrom_seq_uint8("chr22")
    reg22 = precompute_regional_maps(s22)
    acc22, blk22, y22 = load_accessible_and_snvs("chr22", DEV_BED, DEV_VCF, len(b22))
    del s22
    N_dev = len(acc22)
    C_dev = int(blk22.max()) + 1
    print(f"  CAL chr16: {len(acc16):,} sites | DEV chr22: {N_dev:,} sites ({C_dev} 100-kb blocks)", flush=True)

    # Fit Floor 0 + Floor 1A + Floor 1B strictly on CAL chr16 (identical to v1!)
    N_BINS = 200
    bin_edges = np.linspace(-10.0, -0.5, N_BINS + 1)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    bin_y = np.zeros((3, N_BINS), dtype=np.float64)
    bin_n = np.zeros((3, N_BINS), dtype=np.float64)
    chunk_sz = 1_500_000
    for s in range(0, len(acc16), chunk_sz):
        e = min(s + chunk_sz, len(acc16))
        p3 = np.clip(baymer_probs_chunk(b16, acc16[s:e], bm_lut), 1e-6, 1.0 - 1e-6)
        l3 = logit(p3)
        for a in range(3):
            bi = np.clip(np.digitize(l3[:, a], bin_edges) - 1, 0, N_BINS - 1)
            bin_n[a] += np.bincount(bi, minlength=N_BINS)
            bin_y[a] += np.bincount(bi, weights=y16[s:e, a], minlength=N_BINS)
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

    print("  Fitting CAL chr16 Floor 1A & Floor 1B...", flush=True)
    beta_1a = fit_streaming_bernoulli_stage(b16, acc16, y16, lambda s, e, p: eval_eta0(b16, p), lambda s, e, p: make_1a(b16, p), P=12, ridge=500.0, n_iter=3)
    beta_1b = fit_streaming_bernoulli_stage(
        b16, acc16, y16,
        lambda s, e, p: eval_eta0(b16, p) + (beta_1a[0] + make_1a(b16, p) @ beta_1a[1:])[:, None],
        lambda s, e, p: make_1b(p, reg16), P=7, ridge=500.0, n_iter=3,
    )
    del b16, acc16, blk16, y16, reg16

    # Pass 1 on DEV chr22: accumulate per-(class, block) score vectors G_cls[6, C_dev, P] + baseline Floor-1B LL!
    P = 144
    G_cls = np.zeros((6, C_dev, P), dtype=np.float64)
    ll_f0_sum = 0.0
    ll_f1b_sum = 0.0
    print(f"  Pass 1 (DEV chr22): screening 6 mutation classes x {P} strand-folded features across {C_dev} blocks...", flush=True)
    for s in range(0, N_dev, chunk_sz):
        e = min(s + chunk_sz, N_dev)
        pos = acc22[s:e]
        bl = blk22[s:e]
        yc = y22[s:e]
        e0 = eval_eta0(b22, pos)
        x1a = make_1a(b22, pos)
        x1b = make_1b(pos, reg22)
        e1b = e0 + (beta_1a[0] + x1a @ beta_1a[1:] + beta_1b[0] + x1b @ beta_1b[1:])[:, None]
        mu0 = expit(np.clip(e0, -13.8, 13.8))
        mu1b = expit(np.clip(e1b, -13.8, 13.8))
        ll_f0_sum += _bern_ll_bits(yc, mu0)
        ll_f1b_sum += _bern_ll_bits(yc, mu1b)
        u1b = yc - mu1b  # (M, 3)

        X, ref_b = extract_strand_folded_features(b22, pos)  # (M, P)
        # Aggregate per mutation class (6 classes) and 100-kb block
        for a in range(3):
            cls_a = REF_SLOT_TO_CLASS[ref_b, a]  # (M,) in 0..5
            ua = u1b[:, a]
            for c_id in range(6):
                mask = (cls_a == c_id)
                if not np.any(mask):
                    continue
                bl_m = bl[mask]
                Xm = X[mask] * ua[mask, None]
                # Fast per-block sum using bincount? Use sorted block slices (blocks are nearly sorted along chr22!)
                for ub in np.unique(bl_m):
                    G_cls[c_id, ub] += Xm[bl_m == ub].sum(axis=0)

    # Contiguous-block 5-fold CV screening STRICTLY inside each fold for each of the 6 mutation classes!
    fold_of_blk = np.minimum((np.arange(C_dev) * 5) // max(C_dev, 1), 4)
    sel_masks = [[None] * 6 for _ in range(5)]
    n_sel_summary = {}
    for c_id, cname in enumerate(CLASS_NAMES):
        cnts = []
        for f in range(5):
            tr_blks = (fold_of_blk != f)
            G_tr = G_cls[c_id, tr_blks]
            C_tr = int(tr_blks.sum())
            g_sum = G_tr.sum(axis=0)
            G_c = G_tr - G_tr.mean(axis=0, keepdims=True)
            v_cl = np.sum(G_c ** 2, axis=0) * (C_tr / max(C_tr - 1, 1))
            z2 = (g_sum ** 2) / np.maximum(v_cl, 1e-12)
            p_bonf = np.minimum(1.0, (6 * P) * chi2.sf(z2, 1))
            m_sel = p_bonf <= 0.05
            sel_masks[f][c_id] = m_sel
            cnts.append(int(m_sel.sum()))
        n_sel_summary[cname] = cnts
    print(f"  In-fold selected features per mutation class (Bonf over 6x{P}={6*P}): {n_sel_summary}", flush=True)

    # Pass 2-3: 2-step Newton-Raphson ridge Bernoulli Booster per (fold, mutation_class)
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

    # Pass 4: Exact out-of-fold LL evaluation on DEV chr22 (overall + per mutation class!)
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
                # Per-class LL tally
                p_b = expit(np.clip(e1b[idx_c, a], -13.8, 13.8))
                p_o = expit(np.clip(eta_oof[idx_c, a], -13.8, 13.8))
                ll_base_cls[c_id] += _bern_ll_bits(yc[idx_c, a], p_b)
                ll_oof_cls[c_id] += _bern_ll_bits(yc[idx_c, a], p_o)
                n_cls[c_id] += len(idx_c)
        ll_oof_tot += _bern_ll_bits(yc, expit(np.clip(eta_oof, -13.8, 13.8)))

    ll_f0_site = ll_f0_sum / float(N_dev)
    ll_f1b_site = ll_f1b_sum / float(N_dev)
    ll_oof_site = ll_oof_tot / float(N_dev)
    dll_v2_above_f1b = ll_oof_site - ll_f1b_site
    dll_f1_tot = ll_f1b_site - ll_f0_site
    dll_tot_above_f0 = ll_oof_site - ll_f0_site
    floor1_share = round(max(0.0, dll_f1_tot) / max(dll_tot_above_f0, 1e-12), 4) if dll_tot_above_f0 > 0 else 1.0

    per_class = {}
    for c_id, cname in enumerate(CLASS_NAMES):
        d_bits = float(ll_oof_cls[c_id] - ll_base_cls[c_id])
        per_class[cname] = {
            "n_units": int(n_cls[c_id]),
            "n_selected_per_fold": n_sel_summary[cname],
            "delta_ll_total_bits_chr22": round(d_bits, 1),
            "delta_ll_bits_per_unit": round(d_bits / max(float(n_cls[c_id]), 1.0), 7),
        }

    print("  Computing non-gating Roulette v5.2 IN-SAMPLE REFERENCE ceiling on DEV chr22...", flush=True)
    roulette_ref = eval_roulette_insample_ceiling(acc22, blk22, y22, b22, C_dev)
    if roulette_ref.get("roulette_oof_recal_ll_bits_per_site") is not None:
        roulette_ref["delta_ll_roulette_minus_baymer_f0_bits_per_site"] = round(
            roulette_ref["roulette_oof_recal_ll_bits_per_site"] - ll_f0_site, 6
        )

    report = {
        "habitat": "Habitat #2 SANDBOX v2 — 6-Class Mutation-Type-Specific Nested-CV Booster (DEV chr22)",
        "declared_cal_chr16_fit_dev_chr22_eval_only": True,
        "declared_val_dev_chr18_and_vault_chr20_untouched": True,
        "n_dev_sites": N_dev,
        "n_dev_100kb_blocks": C_dev,
        "ll_bits_per_site": {
            "floor0_baymer_recal": round(ll_f0_site, 6),
            "floor1b_baymer_plus_reg": round(ll_f1b_site, 6),
            "v2_muttype_booster_oof": round(ll_oof_site, 6),
        },
        "delta_ll_bits_per_site": {
            "v1_pooled_scalar_booster_above_f1b": 0.000329,
            "v2_muttype_booster_above_f1b": round(dll_v2_above_f1b, 6),
            "v2_total_bits_gained_on_chr22": round(dll_v2_above_f1b * N_dev, 1),
            "v2_vs_v1_ratio": round(dll_v2_above_f1b / 0.000329, 2),
        },
        "floor1_share": floor1_share,
        "per_mutation_class_oof": per_class,
        "gate_b_cond4_0002_pass": bool(dll_v2_above_f1b >= 0.002),
        "roulette_v5_2_insample_reference": roulette_ref,
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
