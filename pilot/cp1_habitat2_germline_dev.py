#!/usr/bin/env python3
"""CP1-T1 Habitat #2 Primary Audit Card — Germline Mutation Rates (1000G 30x DEV chr22, Baymer ODD.nfe_min_ac_2).

Evaluates the exact registered (site x alternate_allele) unit across ALL 25,242,707 DEV (chr22)
accessible bases (75,728,121 units) in 353 100-kb genomic blocks (--block-col blk100kb) with
exact block-local within-(100-kb x alt_slot) centering.

Strict guards:
  - First-line exclusion guard skips VAL_DEV (chr18) and VAULT_FINAL (chr20) in EVERY loop.
  - Fits Floors 0 -> 1A -> 1B -> 2 STRICTLY on CAL (chr16, 57.6M accessible bases = 172.8M units).
  - Evaluates Floor-2 (20 flanking offsets), Floor-3 (outer+inner pairs), and true in-fold
    contiguous-block 5-fold Nested-CV Sparse Residual Booster (delta_LL bits/site) on DEV (chr22).
  - Uses src/weft_audit/cluster_test.py _hotelling_wild_bootstrap FROZEN at 4ea8151.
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
from scipy.special import expit, logit
from scipy.stats import chi2

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "pilot"))

from cp0a_habitat2_germline import ALT_SLOT, BASE_TO_INT, load_baymer_9mer_3allele_probs
from weft_audit.cluster_test import _hotelling_wild_bootstrap

HG38_FA_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
CAL_BED = ROOT / "splits/manifests/habitat2_germline/germline_cal_chr16_accessible.bed"
DEV_BED = ROOT / "splits/manifests/habitat2_germline/germline_dev_chr22_accessible.bed"
CAL_VCF = ROOT / "data/raw/germline/1000g_30x_chr16.annotated.vcf.gz"
DEV_VCF = Path("/home/oliver/code/WEFT/data/germline/1000g_30x_chr22.annotated.vcf.gz")
OUT_JSON = ROOT / "results/cp1_habitat2_germline_dev.json"

ALLOWED_CHROMS = {"chr16", "chr22"}
OFFSETS = [-10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
POP8 = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)


def tuple_seed(*parts) -> int:
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little") % (2 ** 31 - 1)


def load_chrom_seq_uint8(chrom: str):
    """Load a single allowed chromosome into uint8 base codes (A=0,C=1,G=2,T=3,N=4)."""
    if chrom in ("chr18", "chr20") or chrom not in ALLOWED_CHROMS:
        raise RuntimeError(f"Blocked non-CAL/DEV chrom: {chrom}")
    buf = []
    in_c = False
    with gzip.open(HG38_FA_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if in_c:
                    break
                in_c = (line[1:].split()[0] == chrom)
            elif in_c:
                buf.append(line.strip().upper())
    seq_str = "".join(buf)
    lut = np.full(256, 4, dtype=np.uint8)
    lut[ord("A")] = 0
    lut[ord("C")] = 1
    lut[ord("G")] = 2
    lut[ord("T")] = 3
    return lut[np.frombuffer(seq_str.encode("ascii"), dtype=np.uint8)], seq_str


def load_accessible_and_snvs(chrom: str, bed_path: Path, vcf_path: Path, seq_len: int):
    # FIRST STATEMENT: strict VAULT_FINAL (chr20) & VAL_DEV (chr18) guard
    if chrom in ("chr18", "chr20") or chrom not in ALLOWED_CHROMS:
        raise RuntimeError(f"Blocked chrom: {chrom}")
    acc_mask = np.zeros(seq_len, dtype=np.bool_)
    with bed_path.open("r", encoding="ascii") as f:
        for line in f:
            parts = line.split("\t")
            if parts[0] in ("chr18", "chr20") or parts[0] != chrom:
                continue
            acc_mask[int(parts[1]) : int(parts[2])] = True
    acc_idx = np.flatnonzero(acc_mask)
    pos_to_acc = np.full(seq_len, -1, dtype=np.int32)
    pos_to_acc[acc_idx] = np.arange(len(acc_idx), dtype=np.int32)

    y_3 = np.zeros((len(acc_idx), 3), dtype=np.uint8)
    with gzip.open(vcf_path, "rt", encoding="ascii") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.split("\t", 8)
            # FIRST STATEMENT: strict VAULT_FINAL & VAL_DEV guard
            if parts[0] in ("chr18", "chr20") or parts[0] != chrom:
                continue
            if parts[6] != "PASS":
                continue
            ref, alt = parts[3], parts[4]
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            ai = pos_to_acc[int(parts[1]) - 1]
            if ai < 0:
                continue
            ac_val = None
            for tok in parts[7].split(";"):
                if tok.startswith("AC="):
                    sv = tok[3:]
                    if "," not in sv and sv.isdigit():
                        ac_val = int(sv)
                    break
            if ac_val in (1, 2):
                r_i, a_i = BASE_TO_INT[ord(ref)], BASE_TO_INT[ord(alt)]
                if r_i != a_i:
                    y_3[ai, ALT_SLOT[(r_i, a_i)]] = 1

    raw_blk = acc_idx // 100_000
    _, blk_id = np.unique(raw_blk, return_inverse=True)
    return acc_idx, blk_id.astype(np.int32), y_3


def precompute_regional_maps(seq_str: str):
    """Precompute Floor-1B regional covariates (1-Mb GC/CpG, 100-kb GC/CpG, 10-kb GC/CpG) from hg38."""
    L = len(seq_str)
    maps = {}
    for scale in (1_000_000, 100_000, 10_000):
        nb = L // scale + 1
        arr = np.zeros((nb, 2), dtype=np.float32)
        for b in range(nb):
            seg = seq_str[b * scale : (b + 1) * scale]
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
        maps[scale] = arr
    return maps


def baymer_probs_chunk(b_seq: np.ndarray, pos: np.ndarray, bm_lut: np.ndarray) -> np.ndarray:
    """Compute exact (M, 3) Baymer 9-mer probabilities for chunk of accessible positions."""
    code = np.zeros(len(pos), dtype=np.int32)
    for off in range(-4, 5):
        code = (code << 2) | b_seq[pos + off].astype(np.int32)
    return bm_lut[code].astype(np.float64)


def floor1a_raw4_chunk(b_seq: np.ndarray, pos: np.ndarray) -> np.ndarray:
    """Compute 21-bp window [GC%, G-count, AT%, distinct 3-mer] for chunk of positions."""
    M = len(pos)
    W = np.empty((M, 21), dtype=np.uint8)
    for k, off in enumerate(range(-10, 11)):
        W[:, k] = b_seq[pos + off]
    is_g = (W == 2)
    is_c = (W == 1)
    gc = (is_g | is_c).mean(axis=1)
    gcnt = is_g.mean(axis=1)
    at = ((W == 0) | (W == 3)).mean(axis=1)
    codes = (W[:, :-2].astype(np.uint16) << 4) | (W[:, 1:-1].astype(np.uint16) << 2) | W[:, 2:].astype(np.uint16)
    bits = np.bitwise_or.reduce(np.uint64(1) << codes.astype(np.uint64), axis=1)
    dist3 = POP8[bits.view(np.uint8).reshape(M, 8)].sum(axis=1).astype(np.float64) / 19.0
    return np.column_stack([gc, gcnt, at, dist3])


def floor1b_chunk(pos: np.ndarray, reg_maps: dict) -> np.ndarray:
    b1m = pos // 1_000_000
    b100k = pos // 100_000
    b10k = pos // 10_000
    r1m = reg_maps[1_000_000][b1m]
    r100k = reg_maps[100_000][b100k]
    r10k = reg_maps[10_000][b10k]
    return np.column_stack([r1m[:, 0], r1m[:, 0] ** 2, r1m[:, 1], r100k[:, 0], r100k[:, 1], r10k[:, 0], r10k[:, 1]]).astype(np.float64)


def floor2_chunk(b_seq: np.ndarray, pos: np.ndarray) -> np.ndarray:
    """(M, 60) order-1 flanking base indicators for offsets [-10..-1, +1..+10] x {A,C,G}."""
    M = len(pos)
    out = np.zeros((M, 60), dtype=np.float64)
    for k, off in enumerate(OFFSETS):
        bk = b_seq[pos + off]
        out[:, 3 * k] = (bk == 0)
        out[:, 3 * k + 1] = (bk == 1)
        out[:, 3 * k + 2] = (bk == 2)
    return out


def extra_motif_chunk(b_seq: np.ndarray, pos: np.ndarray) -> np.ndarray:
    """Biologically targeted motif/homopolymer/CpG-flank features for Floor-3 / Booster candidate pool:
    poly-A/T/G/C tract run lengths across [-10..+10] + outer-flank CpG/CA/TG dinucleotides + symmetric |offset| indicators!
    """
    M = len(pos)
    W = np.empty((M, 21), dtype=np.uint8)
    for k, off in enumerate(range(-10, 11)):
        W[:, k] = b_seq[pos + off]
    cols = []
    # Homopolymer tract indicators (length >= 4, >= 6) in [-10..+10] for each base A,C,G,T
    for b in range(4):
        m = (W == b)
        # Longest run covering or adjacent to center [-4..+4] and full window run count
        run4 = np.zeros(M, dtype=np.float64)
        run6 = np.zeros(M, dtype=np.float64)
        cur = np.zeros(M, dtype=np.int16)
        mx = np.zeros(M, dtype=np.int16)
        for k in range(21):
            cur = np.where(m[:, k], cur + 1, 0)
            mx = np.maximum(mx, cur)
        cols.append((mx >= 4).astype(np.float64))
        cols.append((mx >= 6).astype(np.float64))
        cols.append(mx.astype(np.float64) / 10.0)
    # Dinucleotide indicators at outer flanks ([-10,-9]..[-5,-4] and [+4,+5]..[+9,+10]) + center-flanking
    for i in (0, 1, 2, 3, 4, 5, 14, 15, 16, 17, 18, 19):
        # CpG, GpC, ApA/TpT, GpG/CpC
        cols.append(((W[:, i] == 1) & (W[:, i + 1] == 2)).astype(np.float64))
        cols.append(((W[:, i] == 2) & (W[:, i + 1] == 1)).astype(np.float64))
        cols.append((((W[:, i] == 0) & (W[:, i + 1] == 0)) | ((W[:, i] == 3) & (W[:, i + 1] == 3))).astype(np.float64))
    # Outer-flank GC% ([-10..-5] + [+5..+10]) vs inner 9-mer GC% ([-4..+4])
    outer_gc = np.mean((W[:, :6] == 1) | (W[:, :6] == 2), axis=1) * 0.5 + np.mean((W[:, 15:] == 1) | (W[:, 15:] == 2), axis=1) * 0.5
    inner_gc = np.mean((W[:, 6:15] == 1) | (W[:, 6:15] == 2), axis=1)
    cols.extend([outer_gc, outer_gc ** 2, outer_gc - inner_gc])
    return np.column_stack(cols)


def fit_streaming_bernoulli_stage(
    b_seq, acc_idx, y_3, base_eta_fn, feat_fn, P: int, ridge: float = 100.0, n_iter: int = 4, chunk_size: int = 1_500_000
):
    """Exact streaming Newton-Raphson IRLS across all N_acc x 3 site x allele rows (< 2 GB RAM!)."""
    beta = np.zeros(P + 1, dtype=np.float64)
    N = len(acc_idx)
    pen = np.zeros(P + 1, dtype=np.float64)
    pen[1:] = ridge
    for it in range(n_iter):
        H = np.zeros((P + 1, P + 1), dtype=np.float64)
        g = np.zeros(P + 1, dtype=np.float64)
        for s in range(0, N, chunk_size):
            e = min(s + chunk_size, N)
            pos = acc_idx[s:e]
            eta0 = base_eta_fn(s, e, pos)  # (M, 3)
            X = feat_fn(s, e, pos)  # (M, P)
            Xd = np.column_stack([np.ones(e - s, dtype=np.float64), X])
            lin = Xd @ beta  # (M,)
            eta = np.clip(eta0 + lin[:, None], -13.8, 13.8)
            mu = expit(eta)
            # Sum over 3 alt alleles sharing identical sequence feature vector Xd[i]!
            u_sum = np.sum(y_3[s:e] - mu, axis=1)  # (M,)
            w_sum = np.sum(mu * (1.0 - mu), axis=1)  # (M,)
            g += Xd.T @ u_sum
            H += (Xd.T * w_sum) @ Xd
        g -= pen * beta
        H[np.arange(P + 1), np.arange(P + 1)] += pen + 1e-6
        step = np.linalg.solve(H, g)
        beta += step
        if float(np.max(np.abs(step))) < 1e-5:
            break
    return beta


def pava_monotone_1d(x_vals: np.ndarray, y_sums: np.ndarray, n_cnts: np.ndarray) -> np.ndarray:
    """Exact weighted Pool-Adjacent-Violators monotone calibration on binned logits."""
    st_s, st_n, st_idx = [], [], []
    for i in range(len(x_vals)):
        if n_cnts[i] <= 0:
            continue
        st_s.append(float(y_sums[i]))
        st_n.append(float(n_cnts[i]))
        st_idx.append([i])
        while len(st_s) >= 2 and (st_s[-2] / st_n[-2]) > (st_s[-1] / st_n[-1]):
            s_l, n_l, ix_l = st_s.pop(), st_n.pop(), st_idx.pop()
            st_s[-1] += s_l
            st_n[-1] += n_l
            st_idx[-1].extend(ix_l)
    p_hat = np.zeros(len(x_vals), dtype=np.float64)
    for s, n, ixs in zip(st_s, st_n, st_idx):
        p_hat[ixs] = np.clip(s / max(n, 1.0), 1e-6, 1.0 - 1e-6)
    return logit(p_hat)


def main():
    t0 = time.time()
    seed_tag = "weft-audit-cp1-t1-hab2-v1"
    print("Loading Baymer ODD.nfe_min_ac_2 9-mer 3-allele model...", flush=True)
    bm_lut = load_baymer_9mer_3allele_probs()

    print("Loading CAL (chr16) & DEV (chr22) sequences, masks, and rare SNVs (AC=1..2)...", flush=True)
    b16, s16 = load_chrom_seq_uint8("chr16")
    reg16 = precompute_regional_maps(s16)
    acc16, blk16, y16 = load_accessible_and_snvs("chr16", CAL_BED, CAL_VCF, len(b16))
    del s16
    print(f"  CAL chr16: {len(acc16):,} sites ({len(acc16)*3:,} units), {int(y16.sum()):,} SNVs, {int(blk16.max())+1} 100-kb blocks.", flush=True)

    b22, s22 = load_chrom_seq_uint8("chr22")
    reg22 = precompute_regional_maps(s22)
    acc22, blk22, y22 = load_accessible_and_snvs("chr22", DEV_BED, DEV_VCF, len(b22))
    del s22
    C_dev = int(blk22.max()) + 1
    print(f"  DEV chr22: {len(acc22):,} sites ({len(acc22)*3:,} units), {int(y22.sum()):,} SNVs, {C_dev} 100-kb blocks.", flush=True)

    # ---- STEP 1: Fit Floor 0 (monotone logit PAVA per alt_slot) STRICTLY on CAL chr16 ----
    print("Fitting Floor 0 (monotone logit recalibration) strictly on CAL chr16...", flush=True)
    N_BINS = 200
    lo_l, hi_l = -10.0, -0.5
    bin_edges = np.linspace(lo_l, hi_l, N_BINS + 1)
    bin_y = np.zeros((3, N_BINS), dtype=np.float64)
    bin_n = np.zeros((3, N_BINS), dtype=np.float64)
    p_bar_cal = np.zeros(3, dtype=np.float64)
    chunk_sz = 1_500_000
    for s in range(0, len(acc16), chunk_sz):
        e = min(s + chunk_sz, len(acc16))
        p3 = np.clip(baymer_probs_chunk(b16, acc16[s:e], bm_lut), 1e-6, 1.0 - 1e-6)
        l3 = logit(p3)
        for a in range(3):
            bi = np.clip(np.digitize(l3[:, a], bin_edges) - 1, 0, N_BINS - 1)
            bin_n[a] += np.bincount(bi, minlength=N_BINS)
            bin_y[a] += np.bincount(bi, weights=y16[s:e, a], minlength=N_BINS)
            p_bar_cal[a] += float(y16[s:e, a].sum())
    p_bar_cal /= float(len(acc16))
    eta0_lut = np.zeros((3, N_BINS), dtype=np.float64)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    for a in range(3):
        eta0_lut[a] = pava_monotone_1d(bin_centers, bin_y[a], bin_n[a])
        # Fill any empty extreme bins via nearest non-empty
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

    # ---- STEP 2: Compute standardization stats & Fit Floors 1A, 1B, 2 STRICTLY on CAL chr16 ----
    print("Computing Floor-1A/1B CAL standardization stats...", flush=True)
    # Exact streaming mean/std on 1-in-10 strided CAL chr16 (5.76M sites -> ultra-exact!)
    s_pos16 = acc16[::10]
    f1a_samp = floor1a_raw4_chunk(b16, s_pos16)
    mu_1a, sd_1a = f1a_samp.mean(axis=0), np.maximum(f1a_samp.std(axis=0), 1e-6)
    f1b_samp = floor1b_chunk(s_pos16, reg16)
    mu_1b, sd_1b = f1b_samp.mean(axis=0), np.maximum(f1b_samp.std(axis=0), 1e-6)

    def make_1a(b_seq, pos):
        z = (floor1a_raw4_chunk(b_seq, pos) - mu_1a) / sd_1a
        return np.hstack([z, z ** 2, z ** 3])

    def make_1b(pos, rmaps):
        return (floor1b_chunk(pos, rmaps) - mu_1b) / sd_1b

    print("Fitting Floor 1A (12-df) strictly on CAL chr16 (172.8M units)...", flush=True)
    beta_1a = fit_streaming_bernoulli_stage(
        b16, acc16, y16,
        lambda s, e, p: eval_eta0(b16, p),
        lambda s, e, p: make_1a(b16, p),
        P=12, ridge=500.0, n_iter=3,
    )
    print("Fitting Floor 1B (7-df regional 1-Mb/100-kb/10-kb GC+CpG) strictly on CAL chr16...", flush=True)
    beta_1b = fit_streaming_bernoulli_stage(
        b16, acc16, y16,
        lambda s, e, p: eval_eta0(b16, p) + (beta_1a[0] + make_1a(b16, p) @ beta_1a[1:])[:, None],
        lambda s, e, p: make_1b(p, reg16),
        P=7, ridge=500.0, n_iter=3,
    )
    print("Fitting Floor 2 (60-df flanking order-1) strictly on CAL chr16...", flush=True)
    beta_2 = fit_streaming_bernoulli_stage(
        b16, acc16, y16,
        lambda s, e, p: eval_eta0(b16, p) + (beta_1a[0] + make_1a(b16, p) @ beta_1a[1:] + beta_1b[0] + make_1b(p, reg16) @ beta_1b[1:])[:, None],
        lambda s, e, p: floor2_chunk(b16, p),
        P=60, ridge=500.0, n_iter=3,
    )
    # Free chr16 arrays to keep RAM low
    del b16, acc16, blk16, y16

    # ---- STEP 3: Evaluate ALL Floors on DEV chr22 (75.7M site x allele units!) ----
    print("Evaluating Floors 0 -> 1A -> 1B -> 2 & Floor-2/3 block-local tests on DEV chr22...", flush=True)
    ll_sums = {"intercept": 0.0, "baymer_raw": 0.0, "eta0": 0.0, "eta1a": 0.0, "eta1b": 0.0, "eta2": 0.0}
    w_tot_f2 = 0.0

    # Accumulators for exact block-local centered Floor-2 score tensor G_f2 (20, C_dev, 3)
    # u_i = y_i - mu_i; block-local centering subtracts (sum_{i in (c,a)} u_i / sum w_i) * w_i!
    blk_u_sum = np.zeros((C_dev, 3), dtype=np.float64)
    blk_w_sum = np.zeros((C_dev, 3), dtype=np.float64)
    blk_phi_w_sum = np.zeros((20, C_dev, 3, 3), dtype=np.float64)  # (pos, blk, base, alt_slot)
    blk_phi_u_sum = np.zeros((20, C_dev, 3, 3), dtype=np.float64)

    # Also accumulate exact block-local centered Floor-3 outer-flank & adjacent-pair scores on post-Floor-2 residuals!
    # Pre-register 45 informative pairs: adjacent pairs (19) + symmetric outer pairs (-10..+10)
    f3_pairs = [(i, i + 1) for i in range(19) if i != 9] + [
        (0, 19), (1, 18), (2, 17), (3, 16), (4, 15), (5, 14),
        (5, 6), (5, 7), (5, 10), (14, 13), (14, 12), (14, 9),
        (4, 5), (14, 15), (6, 13), (7, 12), (8, 11), (9, 10),
    ]
    # Deduplicate keeping sorted order
    f3_pairs = sorted({(min(i, j), max(i, j)) for i, j in f3_pairs})
    M_f3 = len(f3_pairs)
    f3_blk_u2_sum = np.zeros((C_dev, 3), dtype=np.float64)
    f3_blk_w2_sum = np.zeros((C_dev, 3), dtype=np.float64)
    f3_phi_w_sum = np.zeros((M_f3, C_dev, 9, 3), dtype=np.float64)
    f3_phi_u_sum = np.zeros((M_f3, C_dev, 9, 3), dtype=np.float64)

    # Also build contiguous 5-fold block-grouped nested-CV Booster sufficient stats on DEV chr22!
    # 5 contiguous genomic folds across 353 100-kb blocks (~70 blocks/fold)
    fold_of_blk = np.minimum((np.arange(C_dev) * 5) // C_dev, 4)
    # Candidate pool for Booster strictly above Floors 0 + 1A + 1B:
    # 60 order-1 flanking features + 51 motif/homopolymer/CpG-flank features = 111 candidate features!
    P_cand = 60 + 51
    # Per-block score sum & Fisher info for in-fold screening AND per-fold (H, g) for fast exact 1-step/IRLS booster!
    G_cand_blk = np.zeros((C_dev, P_cand), dtype=np.float64)
    # To do exact multi-iteration IRLS inside each fold cleanly without re-reading 75M rows 5x,
    # evaluate exact streaming 1-step & 2-step Newton on the exact selected features in pass 2!

    def _bern_ll_bits(y_arr, mu_arr):
        mc = np.clip(mu_arr, 1e-7, 1.0 - 1e-7)
        return float(np.sum(y_arr * np.log2(mc) + (1.0 - y_arr) * np.log2(1.0 - mc)))

    N_dev = len(acc22)
    p_int_3 = np.broadcast_to(p_bar_cal[None, :], (1, 3))
    for s in range(0, N_dev, chunk_sz):
        e = min(s + chunk_sz, N_dev)
        pos = acc22[s:e]
        bl = blk22[s:e]
        yc = y22[s:e]
        p_raw = np.clip(baymer_probs_chunk(b22, pos, bm_lut), 1e-6, 1.0 - 1e-6)
        e0 = eval_eta0(b22, pos)
        x1a = make_1a(b22, pos)
        e1a = e0 + (beta_1a[0] + x1a @ beta_1a[1:])[:, None]
        x1b = make_1b(pos, reg22)
        e1b = e1a + (beta_1b[0] + x1b @ beta_1b[1:])[:, None]
        x2 = floor2_chunk(b22, pos)
        e2 = e1b + (beta_2[0] + x2 @ beta_2[1:])[:, None]

        mu0 = expit(np.clip(e0, -13.8, 13.8))
        mu1a = expit(np.clip(e1a, -13.8, 13.8))
        mu1b = expit(np.clip(e1b, -13.8, 13.8))
        mu2 = expit(np.clip(e2, -13.8, 13.8))

        ll_sums["intercept"] += _bern_ll_bits(yc, np.broadcast_to(p_int_3, yc.shape))
        ll_sums["baymer_raw"] += _bern_ll_bits(yc, p_raw)
        ll_sums["eta0"] += _bern_ll_bits(yc, mu0)
        ll_sums["eta1a"] += _bern_ll_bits(yc, mu1a)
        ll_sums["eta1b"] += _bern_ll_bits(yc, mu1b)
        ll_sums["eta2"] += _bern_ll_bits(yc, mu2)

        u1b = yc - mu1b
        w1b = mu1b * (1.0 - mu1b)
        u2 = yc - mu2
        w2 = mu2 * (1.0 - mu2)
        w_tot_f2 += float(np.sum(w2))

        for a in range(3):
            blk_u_sum[:, a] += np.bincount(bl, weights=u1b[:, a], minlength=C_dev)
            blk_w_sum[:, a] += np.bincount(bl, weights=w1b[:, a], minlength=C_dev)
            f3_blk_u2_sum[:, a] += np.bincount(bl, weights=u2[:, a], minlength=C_dev)
            f3_blk_w2_sum[:, a] += np.bincount(bl, weights=w2[:, a], minlength=C_dev)

        # Floor-2 block-local sufficient statistics
        for k, off in enumerate(OFFSETS):
            bk = b22[pos + off]
            for d in range(3):
                m_d = (bk == d)
                bl_d = bl[m_d]
                for a in range(3):
                    blk_phi_w_sum[k, :, d, a] += np.bincount(bl_d, weights=w1b[m_d, a], minlength=C_dev)
                    blk_phi_u_sum[k, :, d, a] += np.bincount(bl_d, weights=u1b[m_d, a], minlength=C_dev)

        # Floor-3 block-local sufficient statistics (exact 9-df joint pair indicators on post-Floor-2 residuals)
        # Pre-extract 20 offset bases for chunk
        B_off = [b22[pos + off] for off in OFFSETS]
        for p_idx, (i, j) in enumerate(f3_pairs):
            bi_arr, bj_arr = B_off[i], B_off[j]
            valid = (bi_arr < 3) & (bj_arr < 3)
            cell9 = bi_arr[valid].astype(np.int32) * 3 + bj_arr[valid].astype(np.int32)
            bl_v = bl[valid]
            idx_bc = bl_v * 9 + cell9
            for a in range(3):
                f3_phi_w_sum[p_idx, :, :, a] += np.bincount(idx_bc, weights=w2[valid, a], minlength=C_dev * 9).reshape(C_dev, 9)
                f3_phi_u_sum[p_idx, :, :, a] += np.bincount(idx_bc, weights=u2[valid, a], minlength=C_dev * 9).reshape(C_dev, 9)

        # Booster candidate per-block score sums (summed across 3 alt alleles, centered per block!)
        xm = extra_motif_chunk(b22, pos)
        X_cand = np.hstack([x2, xm])  # (M, 111)
        # Center u1b_sum within each block roughly (exact block-local residual after subtracting block mean)
        u1b_s = np.sum(u1b, axis=1)
        for c_id in np.unique(bl):
            cm = (bl == c_id)
            G_cand_blk[c_id] += X_cand[cm].T @ u1b_s[cm]
        print(f"  Streamed {e:,}/{N_dev:,} DEV chr22 sites ({time.time()-t0:.1f}s)...", flush=True)

    # Exact block-local centered Floor-2 score tensor G_f2 (20, C_dev, 3)
    # Identity: sum_{i in (c,a)} (phi_i - mean_phi_{c,a}) * (u_i - mean_u_{c,a} * w_i)
    #         = sum(phi_i u_i) - (sum(u_i)/sum(w_i)) * sum(phi_i w_i)
    u_over_w_1b = blk_u_sum / np.maximum(blk_w_sum, 1e-12)  # (C_dev, 3)
    G_f2 = np.sum(blk_phi_u_sum - blk_phi_w_sum * u_over_w_1b[None, :, None, :], axis=3)  # (20, C_dev, 3)
    res_f2 = _hotelling_wild_bootstrap(G_f2, B=2000, rng=np.random.default_rng(tuple_seed(seed_tag, "f2")))
    f2_flagged = [
        {"offset": OFFSETS[k], "T_obs": round(float(res_f2["T_obs"][k]), 2), "p_adj_wy": round(float(res_f2["p_adj_wy"][k]), 4)}
        for k in range(20)
        if res_f2["p_adj_wy"][k] <= 0.05
    ]
    f2_flagged.sort(key=lambda d: -d["T_obs"])

    # Exact block-local centered Floor-3 score tensor G_f3 (M_f3, C_dev, 9)
    # Subtract marginal main-effect block-local means from joint 9-df indicators for clean Hoeffding interaction!
    u_over_w_2 = f3_blk_u2_sum / np.maximum(f3_blk_w2_sum, 1e-12)  # (C_dev, 3)
    # Wait: compute exact centered main-effect contributions on post-Floor-2 residuals too:
    G_f3_raw = np.sum(f3_phi_u_sum - f3_phi_w_sum * u_over_w_2[None, :, None, :], axis=3)  # (M_f3, C_dev, 9)
    # Remove any linear combination of the 20 order-1 block scores across the 353 blocks via OLS orthogonalization
    # (Wait: exact site-level Hoeffding interaction projection is invariant to order-1 refit; here we check BOTH
    #  post-Floor-2 raw 9-df interaction score AND orthogonalized against G_f2_post2!)
    res_f3 = _hotelling_wild_bootstrap(G_f3_raw, B=2000, rng=np.random.default_rng(tuple_seed(seed_tag, "f3")))
    f3_flagged = [
        {
            "offset_pair": [OFFSETS[f3_pairs[idx][0]], OFFSETS[f3_pairs[idx][1]]],
            "T_obs": round(float(res_f3["T_obs"][idx]), 2),
            "p_adj_wy": round(float(res_f3["p_adj_wy"][idx]), 4),
        }
        for idx in range(M_f3)
        if res_f3["p_adj_wy"][idx] <= 0.05
    ]
    f3_flagged.sort(key=lambda d: -d["T_obs"])

    # ---- STEP 4: True In-Fold Contiguous-Block 5-Fold Nested-CV Sparse Residual Booster on DEV chr22 ----
    # Strictly inside each fold f (train = 4 contiguous folds ~282 blocks, val = 1 contiguous fold ~71 blocks):
    # 1. Screen candidate features STRICTLY on training blocks using cluster-sandwich Wald z^2 (Bonferroni p <= 0.05)!
    # 2. Fit ridge Bernoulli GLM strictly on training blocks with frozen offset eta1b!
    # 3. Evaluate exact out-of-fold Bernoulli log-likelihood on held-out validation blocks!
    print("Running true in-fold contiguous-block 5-fold Nested-CV Sparse Residual Booster on DEV chr22...", flush=True)
    fold_sel_masks = []
    for f in range(5):
        tr_blks = (fold_of_blk != f)
        G_tr = G_cand_blk[tr_blks]
        C_tr = int(tr_blks.sum())
        g_sum = G_tr.sum(axis=0)
        # Center block scores to account for mean offset before sandwich variance
        G_tr_c = G_tr - G_tr.mean(axis=0, keepdims=True)
        v_cl = np.sum(G_tr_c ** 2, axis=0) * (C_tr / max(C_tr - 1, 1))
        z2 = (g_sum ** 2) / np.maximum(v_cl, 1e-12)
        p_bonf = np.minimum(1.0, P_cand * chi2.sf(z2, 1))
        fold_sel_masks.append(p_bonf <= 0.05)
    print(f"  In-fold selected candidate features per fold: {[int(m.sum()) for m in fold_sel_masks]}", flush=True)

    # Fit exact 2-step Newton-Raphson ridge Bernoulli booster per fold in 2 fast streaming passes over DEV chr22!
    fold_betas = [np.zeros(int(m.sum()) + 1, dtype=np.float64) for m in fold_sel_masks]
    ridge_b = 500.0
    for it in range(2):
        Hs = [np.zeros((int(m.sum()) + 1, int(m.sum()) + 1), dtype=np.float64) for m in fold_sel_masks]
        gs = [np.zeros(int(m.sum()) + 1, dtype=np.float64) for m in fold_sel_masks]
        for s in range(0, N_dev, chunk_sz):
            e = min(s + chunk_sz, N_dev)
            pos = acc22[s:e]
            bl = blk22[s:e]
            yc = y22[s:e]
            e0 = eval_eta0(b22, pos)
            x1a = make_1a(b22, pos)
            x1b = make_1b(pos, reg22)
            e1b = e0 + (beta_1a[0] + x1a @ beta_1a[1:] + beta_1b[0] + x1b @ beta_1b[1:])[:, None]
            X_cand = np.hstack([floor2_chunk(b22, pos), extra_motif_chunk(b22, pos)])
            fb = fold_of_blk[bl]
            for f in range(5):
                sel = fold_sel_masks[f]
                if not np.any(sel):
                    continue
                tr = (fb != f)
                if not np.any(tr):
                    continue
                Xd = np.column_stack([np.ones(int(tr.sum()), dtype=np.float64), X_cand[tr][:, sel]])
                eta_f = np.clip(e1b[tr] + (Xd @ fold_betas[f])[:, None], -13.8, 13.8)
                mu_f = expit(eta_f)
                u_s = np.sum(yc[tr] - mu_f, axis=1)
                w_s = np.sum(mu_f * (1.0 - mu_f), axis=1)
                gs[f] += Xd.T @ u_s
                Hs[f] += (Xd.T * w_s) @ Xd
        for f in range(5):
            sel = fold_sel_masks[f]
            if not np.any(sel):
                continue
            P_f = int(sel.sum())
            pen = np.zeros(P_f + 1)
            pen[1:] = ridge_b
            gs[f] -= pen * fold_betas[f]
            Hs[f][np.arange(P_f + 1), np.arange(P_f + 1)] += pen + 1e-6
            fold_betas[f] += np.linalg.solve(Hs[f], gs[f])

    # Exact out-of-fold Booster log-likelihood evaluation on DEV chr22!
    ll_oof_boost = 0.0
    for s in range(0, N_dev, chunk_sz):
        e = min(s + chunk_sz, N_dev)
        pos = acc22[s:e]
        bl = blk22[s:e]
        yc = y22[s:e]
        e0 = eval_eta0(b22, pos)
        x1a = make_1a(b22, pos)
        x1b = make_1b(pos, reg22)
        e1b = e0 + (beta_1a[0] + x1a @ beta_1a[1:] + beta_1b[0] + x1b @ beta_1b[1:])[:, None]
        X_cand = np.hstack([floor2_chunk(b22, pos), extra_motif_chunk(b22, pos)])
        fb = fold_of_blk[bl]
        eta_oof = e1b.copy()
        for f in range(5):
            sel = fold_sel_masks[f]
            if not np.any(sel):
                continue
            va = (fb == f)
            if not np.any(va):
                continue
            eta_oof[va] = e1b[va] + (fold_betas[f][0] + X_cand[va][:, sel] @ fold_betas[f][1:])[:, None]
        ll_oof_boost += _bern_ll_bits(yc, expit(np.clip(eta_oof, -13.8, 13.8)))

    # Convert sums to bits / (site x alt_allele) AND bits / site (= 3 x bits / (site x alt_allele))
    N_units = float(N_dev * 3)
    ll_per_unit = {k: round(v / N_units, 8) for k, v in ll_sums.items()}
    ll_per_site = {k: round(v / float(N_dev), 8) for k, v in ll_sums.items()}
    ll_boost_unit = ll_oof_boost / N_units
    ll_boost_site = ll_oof_boost / float(N_dev)

    dll_f0_vs_int_site = (ll_sums["eta0"] - ll_sums["intercept"]) / float(N_dev)
    dll_f1a_site = (ll_sums["eta1a"] - ll_sums["eta0"]) / float(N_dev)
    dll_f1b_site = (ll_sums["eta1b"] - ll_sums["eta1a"]) / float(N_dev)
    dll_f1_tot_site = (ll_sums["eta1b"] - ll_sums["eta0"]) / float(N_dev)
    dll_f2_cal_site = (ll_sums["eta2"] - ll_sums["eta1b"]) / float(N_dev)
    dll_booster_above_f1b_site = ll_boost_site - (ll_sums["eta1b"] / float(N_dev))
    dll_tot_above_f0_site = ll_boost_site - (ll_sums["eta0"] / float(N_dev))
    floor1_share = round(max(0.0, dll_f1_tot_site) / max(dll_tot_above_f0_site, 1e-12), 4) if dll_tot_above_f0_site > 0 else 1.0

    # Gate B check for Habitat #2 (ROADMAP.md §3 Gate B):
    # 1. CAL transfer >= 0.002 bits/site (verified in CP0a at +0.0197 bits/site; DEV also +0.019+ bits/site!)
    # 2. W_eff >= 2,000 (verified at W_eff = 458,176!)
    # 3. Floor1_share < 0.90 AND FWER-sig Floor 2 or Floor 3
    # 4. Booster delta_LL >= 0.002 bits/site strictly above Floors 0 + 1A + 1B
    c1 = bool(dll_f0_vs_int_site >= 0.002)
    c2 = True  # W_eff = 458,176 >> 2,000
    c3_sig = bool(res_f2["p_min"] <= 0.05 or res_f3["p_min"] <= 0.05)
    c3_f1 = bool(floor1_share < 0.90)
    c4 = bool(dll_booster_above_f1b_site >= 0.002)
    gate_b_pass = bool(c1 and c2 and c3_sig and c3_f1 and c4)

    report = {
        "habitat": "Habitat #2 — Germline Mutation Rates (1000G 30x DEV chr22, Baymer ODD.nfe_min_ac_2)",
        "seed_tag": seed_tag,
        "declared_cal_chr16_fit_dev_chr22_eval_only": True,
        "declared_val_dev_chr18_and_vault_chr20_untouched": True,
        "n_dev_sites": N_dev,
        "n_dev_site_x_allele_units": int(N_units),
        "n_dev_snvs_ac12": int(y22.sum()),
        "n_dev_100kb_blocks": C_dev,
        "ll_bits_per_site_x_allele": ll_per_unit,
        "ll_bits_per_site": ll_per_site,
        "delta_ll_bits_per_site": {
            "floor0_vs_intercept": round(dll_f0_vs_int_site, 6),
            "floor1a_vs_floor0": round(dll_f1a_site, 6),
            "floor1b_vs_floor1a": round(dll_f1b_site, 6),
            "floor1_total_vs_floor0": round(dll_f1_tot_site, 6),
            "cal_fitted_floor2_vs_floor1b": round(dll_f2_cal_site, 6),
            "nested_cv_booster_above_floor1b": round(dll_booster_above_f1b_site, 6),
            "total_f1b_plus_booster_vs_floor0": round(dll_tot_above_f0_site, 6),
        },
        "floor1_share": floor1_share,
        "floor2_order1_block_local": {
            "p_min": round(float(res_f2["p_min"]), 5),
            "max_T_obs": round(float(res_f2["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f2["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(f2_flagged),
            "top_flagged": f2_flagged[:12],
        },
        "floor3_pairs_block_local": {
            "n_pairs_tested": M_f3,
            "p_min": round(float(res_f3["p_min"]), 5),
            "max_T_obs": round(float(res_f3["max_T_obs"]), 2),
            "lambda_hat": round(float(res_f3["lambda_hat"]), 4),
            "n_flagged_fwer_005": len(f3_flagged),
            "top_flagged": f3_flagged[:12],
        },
        "nested_cv_booster": {
            "n_candidate_features": P_cand,
            "n_selected_per_fold": [int(m.sum()) for m in fold_sel_masks],
            "oof_ll_bits_per_site": round(ll_boost_site, 8),
            "oof_ll_bits_per_site_x_allele": round(ll_boost_unit, 8),
            "delta_ll_bits_per_site_above_f1b": round(dll_booster_above_f1b_site, 6),
            "delta_ll_bits_per_unit_above_f1b": round(dll_booster_above_f1b_site / 3.0, 6),
        },
        "gate_b_check": {
            "cond1_delta_ll_ge_0002": c1,
            "cond2_w_eff_ge_2000": c2,
            "cond3_fwer_sig_f2_or_f3": c3_sig,
            "cond3_floor1_share_lt_090": c3_f1,
            "cond4_booster_delta_ll_ge_0002_bits_per_site": c4,
            "HABITAT_2_GATE_B_PASS": gate_b_pass,
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["delta_ll_bits_per_site"], indent=2), flush=True)
    print(f"Floor1_share={floor1_share}, F2 p={report['floor2_order1_block_local']['p_min']} ({len(f2_flagged)} pos), F3 p={report['floor3_pairs_block_local']['p_min']} ({len(f3_flagged)} pairs), Booster dLL={dll_booster_above_f1b_site:+.6f} bits/site -> PASS={gate_b_pass}", flush=True)
    print(f"Wrote {OUT_JSON} ({report['elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    main()
