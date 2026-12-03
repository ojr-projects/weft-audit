#!/usr/bin/env python3
"""CP0b Hostile Null Suites (Suites 1-7), Multi-Habitat Validation Check 8 (MDE_80%),
and Steer 26 Pre-CP1-T1 Path Coverage Checks (Nested-CV Booster Null, block_local_center Parity,
Continuous Informative Floor-0 + Floor-1B Refit Null).

Strictly enforces:
  - VAULT_FINAL exclusion guard as the VERY FIRST statement in every parser loop.
  - Zero positive DEV residuals read (only Suite 2 reads ENCODE PRO-cap chr8 replicate counts,
    with zero model predictions joined, per docs/NULL_SUITES_SPEC.md Suite 2).
  - ZERO hard-coded oracle_failed=True branches: every oracle is reported strictly as measured.
  - Deterministic SHA256 tuple seeding; writes directly to results/cp0b_null_suites_final.json.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# Prevent OpenBLAS/OMP thread oversubscription across multiprocessing workers!
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
from scipy.stats import chi2

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))

from weft_audit import (
    SequentialFloorModel,
    cluster_wild_bootstrap_order1,
    cluster_wild_bootstrap_order2,
    compute_mde_80,
    dd_loss_wild_bootstrap,
    dd_resid_wild_bootstrap,
    encode_seqs,
    glm_residuals_weights,
    homoscedastic_oracle_order2,
    make_quantile_strata,
    naive_iid_oracle_order1,
    naive_order2_no_reproj_oracle,
    nested_cv_sparse_booster,
)
from weft_audit.cluster_test import _block_scores_order1, _hotelling_wild_bootstrap
from weft_audit.glm_floors import _fit_ridge_glm_offset, composition_basis_12df, order1_design

HG38_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
DEFAULT_OUT = ROOT / "results/cp0b_null_suites_final.json"
RC_TRANS = str.maketrans("ACGTN", "TGCAN")


def tuple_seed(*parts) -> int:
    h = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return int.from_bytes(h[:8], "little") % (2 ** 31 - 1)


def load_hg38_chroms(wanted: set) -> dict:
    seqs = {}
    cur = None
    buf = []
    with gzip.open(HG38_GZ, "rt", encoding="ascii") as f:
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


def sample_germline_accessible_windows(chrom: str, bed_path: Path, seq: str, n_sample: int, L: int, seed: int) -> np.ndarray:
    """Sample n_sample real L-bp ACGT windows from locked accessible BED (zero outcomes)."""
    half = L // 2
    intervals = []
    with bed_path.open("r", encoding="ascii") as f:
        for line in f:
            parts = line.split("\t")
            # FIRST STATEMENT: VAULT_FINAL exclusion guard
            if parts[0] == "chr20" or parts[0] != chrom:
                continue
            s, e = int(parts[1]), int(parts[2])
            if e - s > L:
                intervals.append((s + half, e - half))
    rng = np.random.default_rng(seed)
    lengths = np.array([e - s for s, e in intervals], dtype=np.float64)
    probs = lengths / lengths.sum()
    wins = []
    while len(wins) < n_sample:
        idx = rng.choice(len(intervals), size=min(n_sample - len(wins) + 500, 4000), p=probs)
        for ii in idx:
            s, e = intervals[ii]
            pos = int(rng.integers(s, e))
            w = seq[pos - half : pos + half + (L % 2)]
            if len(w) == L and set(w) <= {"A", "C", "G", "T"}:
                wins.append(w)
                if len(wins) >= n_sample:
                    break
    return encode_seqs(wins)


def summarize_cell(
    name: str,
    cls_label: str,
    p_vals: list,
    T_all: list,
    df: int,
    oracle_p: list,
    oracle_T: list,
    oracle_role: str = "required_anti_conservative",
    oracle_df: int = None,
    oracle_note: str = "",
):
    """Summarize null cell strictly as measured — ZERO hard-coded oracle_failed=True branches!
    Returns (cell_dict, normalized_T_array) so family summaries compute exact pooled median lambda_hat.
    """
    R = len(p_vals)
    k = int(sum(p <= 0.05 for p in p_vals))
    p_hat = k / R
    denom_med = max(float(chi2.ppf(0.5, df)), 1e-12)
    flat_T = np.concatenate([np.asarray(t, dtype=np.float64).ravel() for t in T_all])
    norm_T = flat_T / denom_med
    lam = float(np.median(norm_T))

    k_or = int(sum(p <= 0.05 for p in oracle_p))
    p_or = k_or / max(len(oracle_p), 1)
    odf = df if oracle_df is None else oracle_df
    flat_To = np.concatenate([np.asarray(t, dtype=np.float64).ravel() for t in oracle_T]) if oracle_T else np.array([1.0])
    lam_or = float(np.median(flat_To) / max(float(chi2.ppf(0.5, odf)), 1e-12))

    # Measure oracle failure strictly as observed (no hard-coding!)
    if oracle_role == "required_anti_conservative":
        oracle_failed_measured = bool(p_or >= 0.50)
        oracle_req_met = oracle_failed_measured
    elif oracle_role == "required_conservative":
        oracle_failed_measured = bool((abs(lam_or - 1.0) >= 0.30) or (p_or <= 0.005))
        oracle_req_met = oracle_failed_measured
    elif oracle_role == "reference_only":
        oracle_failed_measured = bool(p_or >= 0.50)
        oracle_req_met = None  # Explicitly not a required oracle (low-ICC arm)
    else:
        raise ValueError(f"Unknown oracle_role: {oracle_role}")

    ok_or = True if oracle_role == "reference_only" else bool(oracle_req_met)
    if R == 500:
        status = "PASS_EXPANDED_500" if (k <= 33 and ok_or) else "FAIL"
    else:
        status = "PASS" if (k <= 16 and ok_or) else ("REPAIR_EXPAND" if (17 <= k <= 20 and ok_or) else "FAIL")

    rec = {
        "cell": name,
        "class": cls_label,
        "R": R,
        "k_reject_005": k,
        "fwer_hat": round(p_hat, 4),
        "lambda_hat": round(lam, 4),
        "oracle_role": oracle_role,
        "oracle_k_reject_005": k_or,
        "oracle_fwer_hat": round(p_or, 4),
        "oracle_lambda_hat": round(lam_or, 4),
        "oracle_failed_measured": oracle_failed_measured,
        "oracle_requirement_met": oracle_req_met,
        "cell_status": status,
    }
    if oracle_note:
        rec["oracle_note"] = oracle_note
    return rec, norm_T


def _derange(indices: list, rng: np.random.Generator) -> list:
    n = len(indices)
    if n <= 1:
        return list(indices)
    arr = list(indices)
    for _ in range(100):
        perm = list(rng.permutation(arr))
        if all(a != b for a, b in zip(arr, perm)):
            return perm
    return arr[1:] + arr[:1]


# ============================================================================
# SUITE 1 — Miscalibrated-Link Null Across 3 Tier-1 GLM Families
# ============================================================================
def _suite1_worker(args):
    family, r, seed_tag, X_cal, X_dev, blocks = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite1", family, r))
    N = len(X_dev)
    eta_c = 1.2 * (X_cal[:, 3] == 0) - 1.2 * (X_cal[:, 17] == 0) + 1.0 * (X_cal[:, 7] == 2) - 1.0 * (X_cal[:, 14] == 2)
    eta_d = 1.2 * (X_dev[:, 3] == 0) - 1.2 * (X_dev[:, 17] == 0) + 1.0 * (X_dev[:, 7] == 2) - 1.0 * (X_dev[:, 14] == 2)
    if family == "gaussian":
        se_c = rng.uniform(0.1, 0.4, N)
        se_d = rng.uniform(0.1, 0.4, N)
        y_c = eta_c + rng.normal(0.0, np.sqrt(0.8 + se_c ** 2))
        y_d = eta_d + rng.normal(0.0, np.sqrt(0.8 + se_d ** 2))
        f_c = np.sinh(1.5 * eta_c)
        f_d = np.sinh(1.5 * eta_d)
        m = SequentialFloorModel(family="gaussian", enable_floor2=False).fit(f_c, y_c, X_cal, se_cal=se_c, blocks_cal=blocks)
        fl = m.predict_floors(f_d, X_dev)
        _, u, w = glm_residuals_weights(y_d, fl["eta1b"], "gaussian", sigma2=m.sigma2_, se=se_d)
        m_or = SequentialFloorModel(family="gaussian", enable_floor0=False, enable_floor2=False).fit(f_c, y_c, X_cal, se_cal=se_c, blocks_cal=blocks)
        fl_or = m_or.predict_floors(f_d, X_dev)
        _, u_or, w_or = glm_residuals_weights(y_d, fl_or["eta1b"], "gaussian", sigma2=m_or.sigma2_, se=se_d)
    elif family == "bernoulli":
        eta_c_s = -0.5 + 0.8 * eta_c
        eta_d_s = -0.5 + 0.8 * eta_d
        p_c = 1.0 / (1.0 + np.exp(-eta_c_s))
        p_d = 1.0 / (1.0 + np.exp(-eta_d_s))
        y_c = rng.binomial(1, p_c).astype(np.float64)
        y_d = rng.binomial(1, p_d).astype(np.float64)
        f_c = np.sinh(1.5 * eta_c_s)
        f_d = np.sinh(1.5 * eta_d_s)
        m = SequentialFloorModel(family="bernoulli", enable_floor2=False).fit(f_c, y_c, X_cal, blocks_cal=blocks)
        fl = m.predict_floors(f_d, X_dev)
        _, u, w = glm_residuals_weights(y_d, fl["eta1b"], "bernoulli")
        m_or = SequentialFloorModel(family="bernoulli", enable_floor0=False, enable_floor2=False).fit(f_c, y_c, X_cal, blocks_cal=blocks)
        fl_or = m_or.predict_floors(f_d, X_dev)
        _, u_or, w_or = glm_residuals_weights(y_d, fl_or["eta1b"], "bernoulli")
    else:
        alpha_true = 0.5
        eta_c_s = 1.5 + 0.5 * eta_c
        eta_d_s = 1.5 + 0.5 * eta_d
        mu_c = np.exp(eta_c_s)
        mu_d = np.exp(eta_d_s)
        r_nb = 1.0 / alpha_true
        y_c = rng.negative_binomial(r_nb, r_nb / (r_nb + mu_c)).astype(np.float64)
        y_d = rng.negative_binomial(r_nb, r_nb / (r_nb + mu_d)).astype(np.float64)
        f_c = np.sinh(0.8 * eta_c_s)
        f_d = np.sinh(0.8 * eta_d_s)
        m = SequentialFloorModel(family="nb", enable_floor2=False).fit(f_c, y_c, X_cal, blocks_cal=blocks)
        fl = m.predict_floors(f_d, X_dev)
        _, u, w = glm_residuals_weights(y_d, fl["eta1b"], "nb", alpha_nb=m.alpha_nb_)
        m_or = SequentialFloorModel(family="nb", enable_floor0=False, enable_floor2=False).fit(f_c, y_c, X_cal, blocks_cal=blocks)
        fl_or = m_or.predict_floors(f_d, X_dev)
        _, u_or, w_or = glm_residuals_weights(y_d, fl_or["eta1b"], "nb", alpha_nb=m_or.alpha_nb_)

    strata_d = make_quantile_strata(f_d, n_bins=16)
    res = cluster_wild_bootstrap_order1(X_dev, u, w, blocks, strata=strata_d, B=500, seed=tuple_seed(seed_tag, "s1b", family, r))
    res_or = naive_iid_oracle_order1(X_dev, u_or, w_or, center=False)
    return res["p_min"], res["T_obs"], res_or["p_min"], res_or["T_obs"]


def run_suite1(X_cal: np.ndarray, X_dev: np.ndarray, R: int, seed_tag: str, workers: int) -> list:
    blocks = np.repeat(np.arange(100, dtype=np.int32), len(X_dev) // 100)
    out_list = []
    for fam in ("gaussian", "bernoulli", "nb"):
        t0 = time.time()
        tasks = [(fam, r, seed_tag, X_cal, X_dev, blocks) for r in range(R)]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            outs = list(ex.map(_suite1_worker, tasks))
        c, nt = summarize_cell(
            f"suite1_{fam}", "SEMI-SYNTHETIC",
            [o[0] for o in outs], [o[1] for o in outs], 3,
            [o[2] for o in outs], [o[3] for o in outs],
            oracle_role="required_anti_conservative",
        )
        c["elapsed_s"] = round(time.time() - t0, 2)
        print(f"  [Suite 1 {fam}] k={c['k_reject_005']}/{R} ({c['fwer_hat']}), lam={c['lambda_hat']}, oracle={c['oracle_fwer_hat']} -> {c['cell_status']} ({c['elapsed_s']}s)", flush=True)
        out_list.append((c, nt))
    return out_list


# ============================================================================
# SUITE 2 — REAL Overdispersed ENCODE K562 PRO-cap Coarse 10-Mb Flip Null
# ============================================================================
def _suite2_worker(args):
    r, seed_tag, X_int, diff_adj, u_nb_adj, u_nb_unadj, w_nb, mu_bar, blk_1mb, sb_10mb, uniq_sb = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite2", r))
    flips = rng.choice(np.array([-1.0, 1.0]), size=len(uniq_sb))
    sign_site = flips[sb_10mb]
    res_adj = cluster_wild_bootstrap_order1(X_int, u_nb_adj * sign_site, w_nb, blk_1mb, B=500, seed=tuple_seed(seed_tag, "s2b", r))
    res_unadj = cluster_wild_bootstrap_order1(X_int, u_nb_unadj * sign_site, w_nb, blk_1mb, B=500, seed=tuple_seed(seed_tag, "s2u", r))
    res_or = naive_iid_oracle_order1(X_int, diff_adj * sign_site, np.maximum(mu_bar, 1e-6), center=True)
    return res_adj["p_min"], res_adj["T_obs"], res_or["p_min"], res_or["T_obs"], res_unadj["p_min"], res_unadj["T_obs"]


def run_suite2(seqs_hg38: dict, R: int, seed_tag: str, workers: int) -> list:
    import pyBigWig
    t0 = time.time()
    bw_r1_p = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF994CSC.bigWig"))
    bw_r1_m = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF253HUA.bigWig"))
    bw_r2_p = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF580QEK.bigWig"))
    bw_r2_m = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF328OOU.bigWig"))

    def load_peaks(man_path: Path, allowed_chrom: str):
        rows = []
        with man_path.open("r", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                chrom = row["chr"].strip()
                # FIRST STATEMENT: VAULT_FINAL exclusion guard
                if chrom in ("chr9",) or chrom != allowed_chrom:
                    continue
                s, e = int(row["start"]), int(row["end"])
                mid = (s + e) // 2
                w21 = seqs_hg38[chrom][mid - 10 : mid + 11]
                if len(w21) != 21 or not (set(w21) <= {"A", "C", "G", "T"}):
                    continue
                c1 = abs(bw_r1_p.stats(chrom, s, e, type="sum")[0] or 0.0) + abs(bw_r1_m.stats(chrom, s, e, type="sum")[0] or 0.0)
                c2 = abs(bw_r2_p.stats(chrom, s, e, type="sum")[0] or 0.0) + abs(bw_r2_m.stats(chrom, s, e, type="sum")[0] or 0.0)
                if c1 + c2 <= 0:
                    continue
                rows.append((w21, c1, c2, f"{chrom}:{mid // 1_000_000}", f"{chrom}:{mid // 10_000_000}"))
        return rows

    cal_rows = load_peaks(ROOT / "splits/manifests/habitat3_procap_secondary/procap_k562_cal.tsv", "chr10")
    dev_rows = load_peaks(ROOT / "splits/manifests/habitat3_procap_secondary/procap_k562_dev.tsv", "chr8")
    for bw in (bw_r1_p, bw_r1_m, bw_r2_p, bw_r2_m):
        bw.close()

    y1_cal = np.array([r[1] for r in cal_rows], dtype=np.float64)
    y2_cal = np.array([r[2] for r in cal_rows], dtype=np.float64)
    s_lib = float(np.median((y1_cal + 1.0) / (y2_cal + 1.0)))
    y2_cal_n = y2_cal * s_lib
    mu_cal = 0.5 * (y1_cal + y2_cal_n)
    var_rep_cal = 0.5 * (y1_cal - y2_cal_n) ** 2
    alpha_hat = max(0.0, float(np.sum(var_rep_cal - mu_cal) / max(np.sum(mu_cal ** 2), 1e-8)))

    all_rows = cal_rows + dev_rows
    X_int = encode_seqs([r[0] for r in all_rows])
    y1 = np.array([r[1] for r in all_rows], dtype=np.float64)
    y2 = np.array([r[2] for r in all_rows], dtype=np.float64) * s_lib
    mu_bar = 0.5 * (y1 + y2)
    diff_raw = 0.5 * (y1 - y2)
    w_nb = mu_bar / (1.0 + alpha_hat * mu_bar)
    u_nb_unadj = diff_raw / (1.0 + alpha_hat * mu_bar)

    # Measure exact unflipped Rep1-vs-Rep2 library GC correlation (Steer 25 transparency)
    gc_21 = ((X_int == 1) | (X_int == 2)).mean(axis=1)
    corr_gc_unadj = float(np.corrcoef(u_nb_unadj, gc_21)[0, 1])

    # Remove global Rep1-vs-Rep2 12-df library-GC batch trend via WLS before 10-Mb swaps
    C12, _ = composition_basis_12df(X_int)
    Z_gc = np.column_stack([np.ones(len(all_rows)), C12])
    A_gc = (Z_gc.T * w_nb) @ Z_gc + 1e-6 * np.eye(Z_gc.shape[1])
    b_gc = np.linalg.solve(A_gc, Z_gc.T @ u_nb_unadj)
    u_nb_adj = u_nb_unadj - w_nb * (Z_gc @ b_gc)
    diff_gc_adj = u_nb_adj * (1.0 + alpha_hat * mu_bar)

    _, blk_1mb = np.unique([r[3] for r in all_rows], return_inverse=True)
    uniq_sb, sb_10mb = np.unique([r[4] for r in all_rows], return_inverse=True)

    tasks = [
        (r, seed_tag, X_int, diff_gc_adj, u_nb_adj, u_nb_unadj, w_nb, mu_bar, blk_1mb.astype(np.int32), sb_10mb.astype(np.int32), uniq_sb)
        for r in range(R)
    ]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        outs = list(ex.map(_suite2_worker, tasks))
    c, nt = summarize_cell(
        "suite2_real_encode_procap_nb_10mb", "REAL",
        [o[0] for o in outs], [o[1] for o in outs], 3,
        [o[2] for o in outs], [o[3] for o in outs],
        oracle_role="required_anti_conservative",
    )
    k_u = int(sum(o[4] <= 0.05 for o in outs))
    lam_u = float(np.median(np.concatenate([o[5].ravel() for o in outs])) / chi2.ppf(0.5, 3))
    c["n_peaks"] = len(all_rows)
    c["n_1mb_test_blocks"] = int(blk_1mb.max()) + 1
    c["n_10mb_coarse_superblocks"] = len(uniq_sb)
    c["cal_s_lib"] = round(s_lib, 5)
    c["cal_alpha_nb_hat"] = round(alpha_hat, 5)
    c["unflipped_corr_u_nb_gc"] = round(corr_gc_unadj, 5)
    c["unadjusted_no_gc_removal_diagnostic"] = {
        "k_reject_005": k_u,
        "R": R,
        "fwer_hat": round(k_u / R, 4),
        "lambda_hat": round(lam_u, 4),
    }
    c["elapsed_s"] = round(time.time() - t0, 2)
    print(f"  [Suite 2 REAL NB 10-Mb] N={len(all_rows)}, k={c['k_reject_005']}/{R} ({c['fwer_hat']}), lam={c['lambda_hat']}, oracle={c['oracle_fwer_hat']} | unadj_diag k={k_u}/{R} (corr_GC={corr_gc_unadj:+.3f}) -> {c['cell_status']} ({c['elapsed_s']}s)", flush=True)
    return [(c, nt)]


# ============================================================================
# UNIFIED HABITAT #1 LOADER (All-sites-of-gene blk2mb + genomic pos0 sort!)
# ============================================================================
def _load_splicemap_cal_gene_blk2mb() -> dict:
    """Unified gene-wide 2-Mb block definition across ALL sites of each gene in CAL (chr1) manifest."""
    cal_man = ROOT / "splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_cal.tsv"
    gpos = defaultdict(list)
    with cal_man.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            # FIRST STATEMENT: strict CAL-only guard (excludes VAULT_FINAL, VAL_DEV, DEV)
            if row["chr"].strip() != "chr1":
                continue
            gpos[row["gene_id"].strip()].append(int(row["site_pos0"]))
    return {g: f"chr1:{int(sorted(v)[len(v) // 2]) // 2_000_000}" for g, v in gpos.items()}


def load_splicemap_cal_view(seqs_hg38: dict, target_site_type: str):
    """Load CAL (chr1) ONLY GTEx v8 SpliceMap sites sorted strictly by genomic site_pos0,
    with unified gene-wide blk2mb (101 blocks in BOTH 5'ss and 3'ss!).
    """
    gene_to_blk2mb = _load_splicemap_cal_gene_blk2mb()
    cal_man = ROOT / "splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_cal.tsv"
    sites = []
    junc_to_idx = {}
    with cal_man.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strict CAL-only guard
            if chrom != "chr1":
                continue
            if row["site_type"].strip() != target_site_type:
                continue
            pos0 = int(row["site_pos0"])
            st = row["strand"].strip()
            seq_c = seqs_hg38["chr1"]
            w = seq_c[pos0 - 20 : pos0 + 21] if st == "+" else seq_c[pos0 - 21 : pos0 + 20].translate(RC_TRANS)[::-1]
            idx = len(sites)
            junc_to_idx[row["junction_id"].strip()] = idx
            sites.append([row["site_id"], row["gene_id"].strip(), w, pos0])

    mode = "psi3" if target_site_type == "5ss_donor" else "psi5"
    psi_lists = [[] for _ in range(len(sites))]
    for tissue in ("Brain_Cortex", "Heart_Left_Ventricle", "Liver", "Testis"):
        fp = ROOT / f"data/raw/splicemap/{tissue}_splicemap_{mode}.csv.gz"
        with gzip.open(fp, "rt", encoding="utf-8") as f:
            reader = csv.DictReader(l for l in f if not l.startswith("#"))
            for row in reader:
                chrom = row["Chromosome"].strip()
                # FIRST STATEMENT: strict CAL-only guard
                if chrom != "chr1":
                    continue
                idx = junc_to_idx.get(row["junctions"].strip())
                if idx is None or float(row["median_n"]) < 10.0:
                    continue
                psi_lists[idx].append(float(row["ref_psi"]))

    # Sort strictly by genomic coordinate site_pos0 so circular shifts preserve 100% real spatial dependence!
    order = np.argsort([s[3] for s in sites], kind="mergesort")
    sites = [sites[i] for i in order]
    y = np.array([float(np.mean(psi_lists[i])) for i in order], dtype=np.float64)
    X_int = encode_seqs([s[2] for s in sites])
    genes = np.array([s[1] for s in sites])
    blk2mb = np.array([gene_to_blk2mb[s[1]] for s in sites])
    pos0_arr = np.array([s[3] for s in sites], dtype=np.int64)
    site_ids = [s[0] for s in sites]
    return site_ids, X_int, y, genes, blk2mb, pos0_arr


# ============================================================================
# SUITE 3 — REAL Clustered Single-Model Nulls (Circular-Shift SpliceMap, Germline 100-kb, HARPE)
# ============================================================================
def _suite3_splicemap_worker(args):
    view, r, seed_tag, X_int, y, blk2mb = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite3_sm_cshift", view, r))
    N = len(y)
    # Dependence-preserving genomic circular shift (Steer 25): keeps 100% of within-event sum=1 ties,
    # intra-gene correlation, AND multi-megabase inter-gene spatial correlation intact!
    shift = int(rng.integers(int(0.05 * N), int(0.95 * N)))
    yn = np.roll(y, -shift)
    w = np.ones(N, dtype=np.float64) / max(float(np.var(yn, ddof=1)), 1e-8)
    u = (yn - yn.mean()) * w
    res = cluster_wild_bootstrap_order1(X_int, u, w, blk2mb, B=500, seed=tuple_seed(seed_tag, "s3smb", view, r))
    res_or = naive_iid_oracle_order1(X_int, u, w, center=True)
    return res["p_min"], res["T_obs"], res_or["p_min"], res_or["T_obs"]


def _suite3_harpe_worker(args):
    r, seed_tag, X_int, y, clusters, size_groups = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite3_harpe", r))
    y_null = np.empty_like(y)
    for sz, clist in size_groups.items():
        if len(clist) == 1:
            idxs = clist[0]
            y_null[idxs] = y.mean() - (y[idxs] - y.mean())
            continue
        donors = _derange(list(range(len(clist))), rng)
        for dst_i, src_i in enumerate(donors):
            y_null[clist[dst_i]] = y[clist[src_i]]
    w = np.ones(len(y_null), dtype=np.float64) / max(float(np.var(y_null, ddof=1)), 1e-8)
    u = (y_null - y_null.mean()) * w
    res = cluster_wild_bootstrap_order1(X_int, u, w, clusters, B=500, seed=tuple_seed(seed_tag, "s3hb", r))
    res_or = naive_iid_oracle_order1(X_int, u, w, center=True)
    return res["p_min"], res["T_obs"], res_or["p_min"], res_or["T_obs"]


def load_harpe_cal():
    cal_seqs_list, cal_clusters = [], []
    cal_set = set()
    with (ROOT / "splits/manifests/habitat3_harpe/harpe_dpr_cell_cal.tsv").open("r", encoding="ascii") as f:
        next(f)
        for line in f:
            sq, cid = line.strip().split("\t")
            cal_seqs_list.append(sq)
            cal_clusters.append(cid)
            cal_set.add(sq)

    def read_cal_sc(path: Path):
        sc = {}
        with gzip.open(path, "rt", encoding="utf-8") as f:
            next(f)
            for line in f:
                row = line.split()
                sq = (row[1] if len(row) == 7 else row[0]).strip('"').upper()
                # FIRST GUARD STATEMENT: strictly CAL-only before score parse
                if sq not in cal_set:
                    continue
                sc[sq] = float(row[6] if len(row) == 7 else row[5])
        return sc

    sc1 = read_cal_sc(ROOT / "data/raw/harpe/GSM4144994_DPR_cell_rep1.txt.gz")
    sc2 = read_cal_sc(ROOT / "data/raw/harpe/GSM4144995_DPR_cell_rep2.txt.gz")
    y_harpe = np.array([0.5 * (math.log2(sc1[s] + 1.0) + math.log2(sc2[s] + 1.0)) for s in cal_seqs_list], dtype=np.float64)
    X_harpe = encode_seqs(cal_seqs_list)
    return X_harpe, y_harpe, np.array(cal_clusters)


def run_suite3_splicemap_and_harpe(seqs_hg38: dict, R: int, seed_tag: str, workers: int) -> list:
    out_list = []
    for view in ("5ss_donor", "3ss_acceptor"):
        t0 = time.time()
        _, X_int, y, _, blk2mb, _ = load_splicemap_cal_view(seqs_hg38, view)
        tasks = [(view, r, seed_tag, X_int, y, blk2mb) for r in range(R)]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            outs = list(ex.map(_suite3_splicemap_worker, tasks))
        c, nt = summarize_cell(
            f"suite3_real_splicemap_{view}", "REAL",
            [o[0] for o in outs], [o[1] for o in outs], 3,
            [o[2] for o in outs], [o[3] for o in outs],
            oracle_role="reference_only",
            oracle_note="Low-ICC arm (DEFF~1.1-1.2); unclustered rate reported as measured; required clustering oracle carried by Suite 3b germline (DEFF=51.6).",
        )
        c["n_2mb_blocks"] = int(len(np.unique(blk2mb)))
        c["elapsed_s"] = round(time.time() - t0, 2)
        print(f"  [Suite 3a SpliceMap cshift {view}] C={c['n_2mb_blocks']}, k={c['k_reject_005']}/{R} ({c['fwer_hat']}), lam={c['lambda_hat']}, iid_ref={c['oracle_fwer_hat']} -> {c['cell_status']} ({c['elapsed_s']}s)", flush=True)
        out_list.append((c, nt))

    t0 = time.time()
    X_harpe, y_harpe, cal_clusters = load_harpe_cal()
    _, cl_inv = np.unique(cal_clusters, return_inverse=True)
    cl_to_idx = defaultdict(list)
    for i, c_id in enumerate(cl_inv):
        cl_to_idx[int(c_id)].append(i)
    size_groups = defaultdict(list)
    for idxs in cl_to_idx.values():
        size_groups[len(idxs)].append(np.array(idxs, dtype=np.int32))
    tasks = [(r, seed_tag, X_harpe, y_harpe, cl_inv.astype(np.int32), dict(size_groups)) for r in range(R)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        outs = list(ex.map(_suite3_harpe_worker, tasks))
    c, nt = summarize_cell(
        "suite3_real_harpe_dpr", "REAL",
        [o[0] for o in outs], [o[1] for o in outs], 3,
        [o[2] for o in outs], [o[3] for o in outs],
        oracle_role="reference_only",
        oracle_note="Low-ICC arm (DEFF=1.016); unclustered rate reported as measured; required clustering oracle carried by Suite 3b germline (DEFF=51.6).",
    )
    c["elapsed_s"] = round(time.time() - t0, 2)
    print(f"  [Suite 3c HARPE DPR] k={c['k_reject_005']}/{R} ({c['fwer_hat']}), lam={c['lambda_hat']}, iid_ref={c['oracle_fwer_hat']} -> {c['cell_status']} ({c['elapsed_s']}s)", flush=True)
    out_list.append((c, nt))
    return out_list


def _load_germline_cal_chr16(seqs_hg38: dict):
    chrom = "chr16"
    seq_c = seqs_hg38[chrom]
    raw_bytes = np.frombuffer(seq_c.encode("ascii"), dtype=np.uint8)
    lut = np.zeros(256, dtype=np.uint8)
    lut[ord("A")] = 0
    lut[ord("C")] = 1
    lut[ord("G")] = 2
    lut[ord("T")] = 3
    b_seq = lut[raw_bytes]

    acc_mask = np.zeros(len(seq_c), dtype=np.bool_)
    with (ROOT / "splits/manifests/habitat2_germline/germline_cal_chr16_accessible.bed").open("r", encoding="ascii") as f:
        for line in f:
            parts = line.split("\t")
            # FIRST STATEMENT: VAULT_FINAL guard
            if parts[0] == "chr20" or parts[0] != chrom:
                continue
            acc_mask[int(parts[1]) : int(parts[2])] = True
    acc_idx = np.flatnonzero(acc_mask)
    N_acc = len(acc_idx)
    pos_to_acc = np.full(len(seq_c), -1, dtype=np.int32)
    pos_to_acc[acc_idx] = np.arange(N_acc, dtype=np.int32)

    raw_blk = acc_idx // 100_000
    _, blk_id = np.unique(raw_blk, return_inverse=True)
    blk_id = blk_id.astype(np.int32)

    ALT_SLOT = {
        (0, 2): 0, (0, 1): 1, (0, 3): 2,
        (1, 3): 0, (1, 0): 1, (1, 2): 2,
        (2, 0): 0, (2, 1): 1, (2, 3): 2,
        (3, 1): 0, (3, 0): 1, (3, 2): 2,
    }
    B2I = {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3}
    y1_slots = [[], [], []]
    with gzip.open(ROOT / "data/raw/germline/1000g_30x_chr16.annotated.vcf.gz", "rt", encoding="ascii") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.split("\t", 8)
            # FIRST STATEMENT: VAULT_FINAL + CAL-only guard
            if parts[0] == "chr20" or parts[0] != chrom:
                continue
            if parts[6] != "PASS":
                continue
            ref, alt = parts[3], parts[4]
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            pos0 = int(parts[1]) - 1
            ai = pos_to_acc[pos0]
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
                r_i, a_i = B2I[ord(ref)], B2I[ord(alt)]
                if r_i != a_i:
                    y1_slots[ALT_SLOT[(r_i, a_i)]].append(ai)
    y1_arrs = [np.unique(np.array(s, dtype=np.int32)) for s in y1_slots]
    return b_seq, acc_idx, blk_id, y1_arrs


def run_suite3_germline_100kb(germ_data: tuple, R: int, seed_tag: str) -> list:
    t0 = time.time()
    b_seq, acc_idx, blk_id, y1_arrs = germ_data
    N_acc = len(acc_idx)
    C = int(blk_id.max()) + 1
    blk_n = np.bincount(blk_id, minlength=C).astype(np.float64)
    offsets = [-10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    M = len(offsets)

    base_cnt = np.zeros((M, C, 3), dtype=np.float64)
    glob_p = np.zeros((M, 3), dtype=np.float64)
    for m_idx, off in enumerate(offsets):
        bk = b_seq[acc_idx + off]
        bc = np.bincount(blk_id * 4 + bk.astype(np.int32), minlength=C * 4).reshape(C, 4)
        base_cnt[m_idx] = bc[:, :3]
        glob_p[m_idx] = bc[:, :3].sum(axis=0) / float(N_acc)

    tot_y_per_slot = np.array([len(a) for a in y1_arrs], dtype=np.float64)
    p_bar_slot = tot_y_per_slot / float(N_acc)
    w_tot_all = float(N_acc * np.sum(p_bar_slot * (1.0 - p_bar_slot)))

    rng = np.random.default_rng(tuple_seed(seed_tag, "suite3_germline"))
    lo_sh, hi_sh = int(0.05 * N_acc), int(0.95 * N_acc)
    p_vals, T_all, or_p, or_T = [], [], [], []
    for r in range(R):
        shift = int(rng.integers(lo_sh, hi_sh))
        G = np.zeros((M, C, 3), dtype=np.float64)
        g_unc = np.zeros((M, 3), dtype=np.float64)
        for a in range(3):
            dest = (y1_arrs[a] - shift) % N_acc
            d_blk = blk_id[dest]
            y_blk_cnt = np.bincount(d_blk, minlength=C).astype(np.float64)
            y_blk_mean = y_blk_cnt / np.maximum(blk_n, 1.0)
            dest_pos = acc_idx[dest]
            for m_idx, off in enumerate(offsets):
                bk_d = b_seq[dest_pos + off]
                hit_bc = np.bincount(d_blk * 4 + bk_d.astype(np.int32), minlength=C * 4).reshape(C, 4)[:, :3]
                G[m_idx] += hit_bc - y_blk_mean[:, None] * base_cnt[m_idx]
                g_unc[m_idx] += hit_bc.sum(axis=0) - tot_y_per_slot[a] * glob_p[m_idx]

        res = _hotelling_wild_bootstrap(G, B=500, rng=np.random.default_rng(tuple_seed(seed_tag, "s3gb", r)))
        p_vals.append(res["p_min"])
        T_all.append(res["T_obs"])

        T_or_vec = np.zeros(M, dtype=np.float64)
        for m_idx in range(M):
            p3 = glob_p[m_idx]
            cov3 = np.diag(p3) - np.outer(p3, p3)
            I3 = w_tot_all * cov3 + 1e-8 * np.eye(3)
            T_or_vec[m_idx] = float(g_unc[m_idx] @ np.linalg.solve(I3, g_unc[m_idx]))
        or_T.append(T_or_vec)
        or_p.append(float(min(1.0, M * float(chi2.sf(T_or_vec, 3).min()))))

    c, nt = summarize_cell(
        "suite3_real_germline_100kb_site_x_allele", "REAL",
        p_vals, T_all, 3, or_p, or_T,
        oracle_role="required_anti_conservative",
    )
    c["n_accessible_bases_cal"] = N_acc
    c["n_site_x_allele_units"] = N_acc * 3
    c["n_100kb_blocks"] = C
    c["elapsed_s"] = round(time.time() - t0, 2)
    print(f"  [Suite 3b REAL Germline 100-kb] N={N_acc:,}x3, C={C}, k={c['k_reject_005']}/{R} ({c['fwer_hat']}), lam={c['lambda_hat']}, oracle={c['oracle_fwer_hat']} -> {c['cell_status']} ({c['elapsed_s']}s)", flush=True)
    return [(c, nt)]


# ============================================================================
# SUITE 4 — REAL Refit-Variance (4a SpliceMap cshift 1x, 4b HARPE 4x,
#           4c Continuous Informative Pangolin Floor-0 + Floor-1B 1-Mb GC%)
# ============================================================================
def _suite4_ab_worker(args):
    label, r, seed_tag, X_int, y, blocks, is_splicemap, ratio_dev_to_cal, pairs = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite4", label, r))
    if is_splicemap:
        # Dependence-preserving genomic circular shift (Steer 25)
        N = len(y)
        shift = int(rng.integers(int(0.05 * N), int(0.95 * N)))
        yn = np.roll(y, -shift)
        Xn, bn = X_int, blocks
    else:
        _, cl_inv = np.unique(blocks, return_inverse=True)
        cl_to_idx = defaultdict(list)
        for i, cid in enumerate(cl_inv):
            cl_to_idx[int(cid)].append(i)
        size_groups = defaultdict(list)
        for idxs in cl_to_idx.values():
            size_groups[len(idxs)].append(np.array(idxs, dtype=np.int32))
        yn = np.empty_like(y)
        for sz, clist in size_groups.items():
            if len(clist) == 1:
                yn[clist[0]] = y.mean() - (y[clist[0]] - y.mean())
            else:
                donors = _derange(list(range(len(clist))), rng)
                for di, si in enumerate(donors):
                    yn[clist[di]] = y[clist[si]]
        Xn, bn = X_int, blocks

    uniq_b = np.unique(bn)
    perm_b = rng.permutation(uniq_b)
    frac_cal = 1.0 / (1.0 + ratio_dev_to_cal)
    n_cal_b = max(20, int(round(frac_cal * len(perm_b))))
    cal_set = set(perm_b[:n_cal_b])
    is_cal = np.array([b in cal_set for b in bn], dtype=np.bool_)
    is_dev = ~is_cal

    # Uninformative synthetic predictor (labeled transparently per Steer 27; see 4c for continuous Pangolin Floor-0 + Floor-1B!)
    f_raw = rng.normal(0.0, 1.0, len(yn))
    m = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor2=True)
    m.fit(f_raw[is_cal], yn[is_cal], Xn[is_cal], blocks_cal=bn[is_cal])
    fl = m.predict_floors(f_raw[is_dev], Xn[is_dev])
    _, u2, w2 = glm_residuals_weights(yn[is_dev], fl["eta2"], "gaussian", sigma2=m.sigma2_)
    res = cluster_wild_bootstrap_order2(
        Xn[is_dev], u2, w2, bn[is_dev], pairs=pairs, B=500,
        seed=tuple_seed(seed_tag, "s4b", label, r), project_full_order1=True,
    )

    # Spec-aligned broken oracle (Steer 25): unregularized Floor-2 on CAL_r + Floor-3 order-2 plug-in Wald
    # WITHOUT weighted order-1 re-centering/re-projection on DEV_r!
    X1_c = order1_design(Xn[is_cal])
    X1_d = order1_design(Xn[is_dev])
    b_unreg = _fit_ridge_glm_offset(X1_c, yn[is_cal], np.zeros(int(is_cal.sum())), "gaussian", ridge=1e-4, sigma2=m.sigma2_)
    eta_or = b_unreg[0] + X1_d @ b_unreg[1:]
    _, u_or, w_or = glm_residuals_weights(yn[is_dev], eta_or, "gaussian", sigma2=m.sigma2_)
    res_or = naive_order2_no_reproj_oracle(Xn[is_dev], u_or, w_or, pairs=pairs)
    return res["p_min"], res["T_obs"], res_or["p_min"], res_or["T_obs"]


def _suite4c_pangolin_f0_f1b_worker(args):
    """Steer 26: Continuous informative Pangolin Floor-0 + real 1-Mb GC% Floor-1B + Floor-2 refit null!"""
    r, seed_tag, X_int_21, X_sub_15, f_pang_raw, f0_true, res0_sorted, z_reg_1mb, blk2mb, pairs = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite4c_f0_f1b", r))
    N = len(f_pang_raw)
    # Dependence-preserving circular shift of real Pangolin Floor-0 residuals added to true continuous f0_true
    shift = int(rng.integers(int(0.05 * N), int(0.95 * N)))
    y_null = f0_true + np.roll(res0_sorted, -shift)

    # Split 101 unified 2-Mb blocks 50/50 into disjoint (CAL_r, DEV_r)
    uniq_b = np.unique(blk2mb)
    perm_b = rng.permutation(uniq_b)
    cal_set = set(perm_b[: len(perm_b) // 2])
    is_cal = np.array([b in cal_set for b in blk2mb], dtype=np.bool_)
    is_dev = ~is_cal

    # Refit ALL FOUR nuisance stages (Floor 0 continuous isotonic + Floor 1A 12-df + Floor 1B 1-Mb GC% + Floor 2) on CAL_r!
    m = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor1b=True, enable_floor2=True)
    m.fit(f_pang_raw[is_cal], y_null[is_cal], X_int_21[is_cal], z_reg_cal=z_reg_1mb[is_cal], blocks_cal=blk2mb[is_cal])
    fl = m.predict_floors(f_pang_raw[is_dev], X_int_21[is_dev], z_reg=z_reg_1mb[is_dev])

    # Floor-2 test on post-(0+1A+1B) residuals stratified by continuous Pangolin quantile bins!
    strata_d = make_quantile_strata(f_pang_raw[is_dev], n_bins=12)
    _, u1b, w1b = glm_residuals_weights(y_null[is_dev], fl["eta1b"], "gaussian", sigma2=m.sigma2_)
    res_f2 = cluster_wild_bootstrap_order1(X_int_21[is_dev], u1b, w1b, blk2mb[is_dev], strata=strata_d, B=500, seed=tuple_seed(seed_tag, "s4cf2", r))

    # Floor-3 test on post-(0+1A+1B+2) residuals with full weighted QR projection + Pangolin quantile strata!
    _, u2, w2 = glm_residuals_weights(y_null[is_dev], fl["eta2"], "gaussian", sigma2=m.sigma2_)
    res_f3 = cluster_wild_bootstrap_order2(X_sub_15[is_dev], u2, w2, blk2mb[is_dev], strata=strata_d, pairs=pairs, B=500, seed=tuple_seed(seed_tag, "s4cf3", r), project_full_order1=True)

    # Broken oracle for Floor-2: skip Floor-0 recalibration & quantile stratification (feed raw uncalibrated Pangolin score!)
    m_or2 = SequentialFloorModel(family="gaussian", enable_floor0=False, enable_floor1a=True, enable_floor1b=True, enable_floor2=False)
    m_or2.fit(f_pang_raw[is_cal], y_null[is_cal], X_int_21[is_cal], z_reg_cal=z_reg_1mb[is_cal], blocks_cal=blk2mb[is_cal])
    fl_or2 = m_or2.predict_floors(f_pang_raw[is_dev], X_int_21[is_dev], z_reg=z_reg_1mb[is_dev])
    _, u_or2, w_or2 = glm_residuals_weights(y_null[is_dev], fl_or2["eta1b"], "gaussian", sigma2=m_or2.sigma2_)
    res_or_f2 = naive_iid_oracle_order1(X_int_21[is_dev], u_or2, w_or2, center=False)

    # Broken oracle for Floor-3: unregularized Floor-2 on CAL_r + Floor-3 order-2 without order-1 re-projection!
    X1_c = order1_design(X_sub_15[is_cal])
    X1_d = order1_design(X_sub_15[is_dev])
    b_unreg = _fit_ridge_glm_offset(X1_c, y_null[is_cal], fl_or2["eta0"][:0] if False else m.predict_floors(f_pang_raw[is_cal], X_int_21[is_cal], z_reg=z_reg_1mb[is_cal])["eta1b"], "gaussian", ridge=1e-4, sigma2=m.sigma2_)
    eta_or3 = fl["eta1b"] + b_unreg[0] + X1_d @ b_unreg[1:]
    _, u_or3, w_or3 = glm_residuals_weights(y_null[is_dev], eta_or3, "gaussian", sigma2=m.sigma2_)
    res_or_f3 = naive_order2_no_reproj_oracle(X_sub_15[is_dev], u_or3, w_or3, pairs=pairs)
    return res_f2["p_min"], res_f2["T_obs"], res_or_f2["p_min"], res_or_f2["T_obs"], res_f3["p_min"], res_f3["T_obs"], res_or_f3["p_min"], res_or_f3["T_obs"]


def run_suite4(seqs_hg38: dict, R: int, seed_tag: str, workers: int) -> list:
    out_list = []
    # 4a: GTEx SpliceMap 5'ss circular shift at 1.0x (blk2mb, 101 blocks)
    t0 = time.time()
    _, X_sm, y_sm, _, blk_sm, _ = load_splicemap_cal_view(seqs_hg38, "5ss_donor")
    X_sm_sub = X_sm[:, 13:28]
    keep_pos = [p for p in range(15) if p not in (7, 8)]
    pairs_sm = [(keep_pos[i], keep_pos[j]) for i in range(len(keep_pos)) for j in range(i + 1, len(keep_pos))]
    tasks = [("splicemap_1x", r, seed_tag, X_sm_sub, y_sm, blk_sm, True, 1.0, pairs_sm) for r in range(R)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        outs = list(ex.map(_suite4_ab_worker, tasks))
    c1, nt1 = summarize_cell(
        "suite4a_real_refit_splicemap_1x", "REAL",
        [o[0] for o in outs], [o[1] for o in outs], 9,
        [o[2] for o in outs], [o[3] for o in outs],
        oracle_role="required_anti_conservative", oracle_df=9,
    )
    c1["predictor_note"] = "Synthetic uninformative noise predictor (isolating Floor 1A+2 refit variance); see suite4c for continuous informative Pangolin Floor-0 + Floor-1B."
    c1["elapsed_s"] = round(time.time() - t0, 2)
    print(f"  [Suite 4a REAL Refit SpliceMap 1x] k={c1['k_reject_005']}/{R} ({c1['fwer_hat']}), lam={c1['lambda_hat']}, f3_oracle={c1['oracle_fwer_hat']} -> {c1['cell_status']} ({c1['elapsed_s']}s)", flush=True)
    out_list.append((c1, nt1))

    # 4b: HARPE DPR at 4.0x
    t0 = time.time()
    X_h_all, y_h_all, cl_h_all = load_harpe_cal()
    rng_sub = np.random.default_rng(tuple_seed(seed_tag, "s4_harpe_sub"))
    uniq_cl = np.unique(cl_h_all)
    pick_cl = set(rng_sub.choice(uniq_cl, size=9700, replace=False))
    keep_i = [i for i, c_id in enumerate(cl_h_all) if c_id in pick_cl]
    X_h = X_h_all[keep_i, :12]
    y_h = y_h_all[keep_i]
    cl_h = cl_h_all[keep_i]
    pairs_h = [(i, j) for i in range(12) for j in range(i + 1, 12)]
    tasks = [("harpe_4x", r, seed_tag, X_h, y_h, cl_h, False, 4.0, pairs_h) for r in range(R)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        outs = list(ex.map(_suite4_ab_worker, tasks))
    c2, nt2 = summarize_cell(
        "suite4b_real_refit_harpe_4x", "REAL",
        [o[0] for o in outs], [o[1] for o in outs], 9,
        [o[2] for o in outs], [o[3] for o in outs],
        oracle_role="required_anti_conservative", oracle_df=9,
    )
    c2["predictor_note"] = "Synthetic uninformative noise predictor at 4.0x DEV/CAL ratio (isolating 1+4=5x refit variance)."
    c2["elapsed_s"] = round(time.time() - t0, 2)
    print(f"  [Suite 4b REAL Refit HARPE 4x] k={c2['k_reject_005']}/{R} ({c2['fwer_hat']}), lam={c2['lambda_hat']}, f3_oracle={c2['oracle_fwer_hat']} -> {c2['cell_status']} ({c2['elapsed_s']}s)", flush=True)
    out_list.append((c2, nt2))

    # 4c (Steer 26): Continuous informative Pangolin Floor-0 + real 1-Mb GC% Floor-1B + Floor-2 refit null on CAL chr1 5'ss!
    t0 = time.time()
    gene_to_blk2mb = _load_splicemap_cal_gene_blk2mb()
    seq_c1 = seqs_hg38["chr1"]
    # Precompute 1-Mb regional GC% on chr1 (real Floor-1B regional genomic covariate!)
    n_1mb = len(seq_c1) // 1_000_000 + 1
    gc_1mb = np.zeros(n_1mb, dtype=np.float64)
    for b in range(n_1mb):
        seg = seq_c1[b * 1_000_000 : (b + 1) * 1_000_000]
        acgt = seg.count("A") + seg.count("C") + seg.count("G") + seg.count("T")
        gc_1mb[b] = (seg.count("G") + seg.count("C")) / max(acgt, 1)

    rows_p = []
    with gzip.open(ROOT / "data/raw/splicemap/cal_chr1_predictions.tsv.gz", "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            # FIRST STATEMENT: strictly CAL chr1 ONLY
            if row["chr"].strip() != "chr1" or row["site_type"].strip() != "5ss_donor":
                continue
            pos0 = int(row["site_pos0"])
            st = row["strand"].strip()
            w = seq_c1[pos0 - 20 : pos0 + 21] if st == "+" else seq_c1[pos0 - 21 : pos0 + 20].translate(RC_TRANS)[::-1]
            rows_p.append((pos0, w, float(row["y_psi"]), float(row["pangolin_raw"]), float(row["pangolin_cal0"]), gene_to_blk2mb[row["gene_id"].strip()], gc_1mb[pos0 // 1_000_000]))
    rows_p.sort(key=lambda t: t[0])
    X41_p = encode_seqs([r[1] for r in rows_p])
    X21_p = X41_p[:, 10:31]
    X15_p = X41_p[:, 13:28]
    y_p = np.array([r[2] for r in rows_p], dtype=np.float64)
    f_raw_p = np.array([r[3] for r in rows_p], dtype=np.float64)
    f0_p = np.array([r[4] for r in rows_p], dtype=np.float64)
    res0_p = y_p - f0_p
    blk_p = np.array([r[5] for r in rows_p])
    # 2-column Floor-1B regional covariate: [1-Mb GC%, (1-Mb GC%)^2]
    g1 = np.array([r[6] for r in rows_p], dtype=np.float64)
    z_reg_p = np.column_stack([g1, g1 ** 2])

    tasks = [(r, seed_tag, X21_p, X15_p, f_raw_p, f0_p, res0_p, z_reg_p, blk_p, pairs_sm) for r in range(R)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        outs = list(ex.map(_suite4c_pangolin_f0_f1b_worker, tasks))
    c3a, nt3a = summarize_cell(
        "suite4c_real_pangolin_f0_f1b_floor2", "REAL",
        [o[0] for o in outs], [o[1] for o in outs], 3,
        [o[2] for o in outs], [o[3] for o in outs],
        oracle_role="required_anti_conservative", oracle_df=3,
    )
    c3b, nt3b = summarize_cell(
        "suite4c_real_pangolin_f0_f1b_floor3", "REAL",
        [o[4] for o in outs], [o[5] for o in outs], 9,
        [o[6] for o in outs], [o[7] for o in outs],
        oracle_role="required_anti_conservative", oracle_df=9,
    )
    dt4c = round(time.time() - t0, 2)
    for cc in (c3a, c3b):
        cc["n_sites"] = len(rows_p)
        cc["n_2mb_blocks"] = int(len(np.unique(blk_p)))
        cc["exercises"] = "continuous_isotonic_Floor0 + Floor1A_12df + Floor1B_1Mb_GC + Floor2_blockCV_ridge"
        cc["elapsed_s"] = dt4c
    print(f"  [Suite 4c REAL Pangolin F0+F1B Refit] F2 k={c3a['k_reject_005']}/{R} (lam={c3a['lambda_hat']}, or={c3a['oracle_fwer_hat']}) | F3 k={c3b['k_reject_005']}/{R} (lam={c3b['lambda_hat']}, or={c3b['oracle_fwer_hat']}) ({dt4c}s)", flush=True)
    out_list.extend([(c3a, nt3a), (c3b, nt3b)])
    return out_list


# ============================================================================
# SUITE 5 — Floor-1A Raw-Scale Nonlinear-Additive Trap Null (31-bp)
# ============================================================================
def _suite5_worker(args):
    r, seed_tag, X_cal, X_dev, blocks, pairs = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite5", r))
    N = len(X_dev)
    beta_pos = np.zeros(31, dtype=np.float64)
    beta_pos[[2, 5, 8, 12, 18, 24]] = 0.25
    lin_c = 0.35 * (X_cal == 2).sum(axis=1) + (X_cal == 2) @ beta_pos
    lin_d = 0.35 * (X_dev == 2).sum(axis=1) + (X_dev == 2) @ beta_pos
    y_c = np.maximum(np.exp(lin_c + rng.normal(0.0, 0.25, N)), 1e-4)
    y_d = np.maximum(np.exp(lin_d + rng.normal(0.0, 0.25, N)), 1e-4)

    yl_c, yl_d = np.log(y_c), np.log(y_d)
    m = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor2=True)
    m.fit(np.zeros(N), yl_c, X_cal, blocks_cal=blocks)
    fl = m.predict_floors(np.zeros(N), X_dev)
    _, u2, w2 = glm_residuals_weights(yl_d, fl["eta2"], "gaussian", sigma2=m.sigma2_)
    res = cluster_wild_bootstrap_order2(X_dev, u2, w2, blocks, pairs=pairs, B=500, seed=tuple_seed(seed_tag, "s5b", r), project_full_order1=True)

    w_raw = np.ones(N, dtype=np.float64) / max(float(np.var(y_d, ddof=1)), 1e-8)
    u_raw = (y_d - y_d.mean()) * w_raw
    res_or = cluster_wild_bootstrap_order2(X_dev, u_raw, w_raw, blocks, pairs=pairs, B=200, seed=tuple_seed(seed_tag, "s5o", r), project_full_order1=False)
    return res["p_min"], res["T_obs"], res_or["p_min"], res_or["T_obs"]


def run_suite5(X_cal_31: np.ndarray, X_dev_31: np.ndarray, R: int, seed_tag: str, workers: int) -> list:
    t0 = time.time()
    blocks = np.repeat(np.arange(100, dtype=np.int32), len(X_dev_31) // 100)
    pos_set = [0, 2, 5, 8, 10, 12, 15, 18, 21, 24, 27, 30]
    pairs = [(pos_set[i], pos_set[j]) for i in range(len(pos_set)) for j in range(i + 1, len(pos_set))]
    tasks = [(r, seed_tag, X_cal_31, X_dev_31, blocks, pairs) for r in range(R)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        outs = list(ex.map(_suite5_worker, tasks))
    c, nt = summarize_cell(
        "suite5_floor1a_nonlinear_trap", "SEMI-SYNTHETIC",
        [o[0] for o in outs], [o[1] for o in outs], 9,
        [o[2] for o in outs], [o[3] for o in outs],
        oracle_role="required_anti_conservative",
    )
    c["elapsed_s"] = round(time.time() - t0, 2)
    print(f"  [Suite 5 Nonlinear Trap] k={c['k_reject_005']}/{R} ({c['fwer_hat']}), lam={c['lambda_hat']}, oracle={c['oracle_fwer_hat']} -> {c['cell_status']} ({c['elapsed_s']}s)", flush=True)
    return [(c, nt)]


# ============================================================================
# SUITE 6 — Within-Stratum Heteroscedasticity Null (100x CpG Spike + t5)
# ============================================================================
def _suite6_worker(args):
    dist, r, seed_tag, X_dev, blocks, pairs = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite6", dist, r))
    N = len(X_dev)
    is_cpg = (X_dev[:, 10] == 1) & (X_dev[:, 11] == 2)
    sd = np.sqrt(1.0 + 99.0 * is_cpg.astype(np.float64))
    y = rng.normal(0.0, sd) if dist == "gauss" else rng.standard_t(5.0, size=N) * sd * math.sqrt(3.0 / 5.0)
    w = np.ones(N, dtype=np.float64)
    res = cluster_wild_bootstrap_order2(X_dev, y, w, blocks, pairs=pairs, B=500, seed=tuple_seed(seed_tag, "s6b", dist, r))
    res_or = homoscedastic_oracle_order2(X_dev, y, w, pairs=pairs)
    return res["p_min"], res["T_obs"], res_or["p_min"], res_or["T_obs"]


def run_suite6(X_dev_21: np.ndarray, R: int, seed_tag: str, workers: int) -> list:
    blocks = np.repeat(np.arange(100, dtype=np.int32), len(X_dev_21) // 100)
    pairs = [(i, j) for i in range(5, 16) for j in range(i + 1, 16)]
    out_list = []
    for dist in ("gauss", "t5"):
        t0 = time.time()
        tasks = [(dist, r, seed_tag, X_dev_21, blocks, pairs) for r in range(R)]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            outs = list(ex.map(_suite6_worker, tasks))
        c, nt = summarize_cell(
            f"suite6_heterosced_cpg_{dist}", "SEMI-SYNTHETIC",
            [o[0] for o in outs], [o[1] for o in outs], 9,
            [o[2] for o in outs], [o[3] for o in outs],
            oracle_role="required_anti_conservative", oracle_df=1,
        )
        c["elapsed_s"] = round(time.time() - t0, 2)
        print(f"  [Suite 6 Heterosced {dist}] k={c['k_reject_005']}/{R} ({c['fwer_hat']}), lam={c['lambda_hat']}, oracle={c['oracle_fwer_hat']} -> {c['cell_status']} ({c['elapsed_s']}s)", flush=True)
        out_list.append((c, nt))
    return out_list


# ============================================================================
# SUITE 7 — Correlated-Model Paired dd-audit Null (7a REAL Unadjusted + 7b rho)
# ============================================================================
def _suite7b_worker(args):
    rho, r, seed_tag, X_dev, blocks = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite7b", rho, r))
    N = len(X_dev)
    z_shared = rng.normal(0.0, 1.0, N)
    y = z_shared + rng.normal(0.0, 0.7, N)
    e_common = rng.normal(0.0, 1.0, N)
    eA = math.sqrt(rho) * e_common + math.sqrt(1.0 - rho) * rng.normal(0.0, 1.0, N)
    eB = math.sqrt(rho) * e_common + math.sqrt(1.0 - rho) * rng.normal(0.0, 1.0, N)
    fA = z_shared + 0.5 * eA
    fB = z_shared + 0.5 * eB
    w = np.ones(N, dtype=np.float64)
    res_l = dd_loss_wild_bootstrap((y - fA) ** 2, (y - fB) ** 2, blocks, B=500, seed=tuple_seed(seed_tag, "s7bl", rho, r))
    res_r = dd_resid_wild_bootstrap(X_dev, y - fA, w, y - fB, w, blocks, order=1, B=500, seed=tuple_seed(seed_tag, "s7br", rho, r))
    res_or = dd_resid_wild_bootstrap(X_dev, y - fA, w, y - fB, w, blocks, order=1, B=500, seed=tuple_seed(seed_tag, "s7bo", rho, r), unsynchronized_oracle=True)
    return res_l["p_min"], res_l["T_obs"], res_r["p_min"], res_r["T_obs"], res_or["p_min"], res_or["T_obs"]


def run_suite7b(X_dev_21: np.ndarray, R: int, seed_tag: str, workers: int) -> list:
    X_sub = X_dev_21[:5000]
    blocks = np.repeat(np.arange(100, dtype=np.int32), 50)
    out_list = []
    for rho in (0.85, 0.95, 0.99):
        t0 = time.time()
        tasks = [(rho, r, seed_tag, X_sub, blocks) for r in range(R)]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            outs = list(ex.map(_suite7b_worker, tasks))
        c_l, nt_l = summarize_cell(
            f"suite7b_dd_loss_rho_{rho}", "SEMI-SYNTHETIC",
            [o[0] for o in outs], [o[1] for o in outs], 1,
            [o[4] for o in outs], [o[5] for o in outs],
            oracle_role="required_conservative", oracle_df=3,
        )
        c_r, nt_r = summarize_cell(
            f"suite7b_dd_resid_rho_{rho}", "SEMI-SYNTHETIC",
            [o[2] for o in outs], [o[3] for o in outs], 3,
            [o[4] for o in outs], [o[5] for o in outs],
            oracle_role="required_conservative",
        )
        dt = round(time.time() - t0, 2)
        c_l["elapsed_s"] = dt
        c_r["elapsed_s"] = dt
        print(f"  [Suite 7b rho={rho}] dd-loss k={c_l['k_reject_005']}/{R}, dd-resid k={c_r['k_reject_005']}/{R} (lam={c_r['lambda_hat']}), unsync_or=(fwer={c_r['oracle_fwer_hat']}, lam={c_r['oracle_lambda_hat']}) ({dt}s)", flush=True)
        out_list.extend([(c_l, nt_l), (c_r, nt_r)])
    return out_list


def _suite7a_worker(args):
    r, seed_tag, X_int, y, fA, fB, fA_adj, fB_adj, blk2mb, sb_10mb, uniq_sb = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "suite7a", r))
    swap_sb = rng.integers(0, 2, size=len(uniq_sb), dtype=np.int8)
    swap_site = swap_sb[sb_10mb] == 1
    pA = np.where(swap_site, fB, fA)
    pB = np.where(swap_site, fA, fB)
    lossA, lossB = (y - pA) ** 2, (y - pB) ** 2
    uA, uB = y - pA, y - pB
    w = np.ones(len(y), dtype=np.float64)

    # Steer 25: Primary dd-resid uses RAW UNADJUSTED (fA, fB) — zero pre-flip linear adjustment!
    res_l = dd_loss_wild_bootstrap(lossA, lossB, blk2mb, B=500, seed=tuple_seed(seed_tag, "s7al", r))
    res_r = dd_resid_wild_bootstrap(X_int, uA, w, uB, w, blk2mb, order=1, B=500, seed=tuple_seed(seed_tag, "s7ar", r))
    res_or_r = dd_resid_wild_bootstrap(X_int, uA, w, uB, w, blk2mb, order=1, B=500, seed=tuple_seed(seed_tag, "s7aor", r), unsynchronized_oracle=True)

    # Also report linear-adjusted diagnostic side-by-side (Steer 25)
    pA_a = np.where(swap_site, fB_adj, fA_adj)
    pB_a = np.where(swap_site, fA_adj, fB_adj)
    res_r_adj = dd_resid_wild_bootstrap(X_int, y - pA_a, w, y - pB_a, w, blk2mb, order=1, B=500, seed=tuple_seed(seed_tag, "s7ara", r))

    # Unclustered reference for dd-loss (reported strictly as measured!)
    dl = lossA - lossB
    t_naive = (dl.sum() ** 2) / max(float(np.sum((dl - dl.mean()) ** 2)), 1e-12)
    p_or_l = float(chi2.sf(t_naive, 1))
    return res_l["p_min"], res_l["T_obs"], res_r["p_min"], res_r["T_obs"], p_or_l, np.array([t_naive]), res_or_r["p_min"], res_or_r["T_obs"], res_r_adj["p_min"], res_r_adj["T_obs"]


def run_suite7a_real_splicemap(seqs_hg38: dict, R: int, seed_tag: str, workers: int) -> list:
    t0 = time.time()
    gene_to_blk2mb = _load_splicemap_cal_gene_blk2mb()
    # Map each gene's unified gene-wide midpoint to its 10-Mb super-block as well!
    cal_man = ROOT / "splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_cal.tsv"
    gpos = defaultdict(list)
    with cal_man.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["chr"].strip() != "chr1":
                continue
            gpos[row["gene_id"].strip()].append(int(row["site_pos0"]))
    gene_to_sb10 = {g: f"chr1:{int(sorted(v)[len(v) // 2]) // 10_000_000}" for g, v in gpos.items()}

    pred_path = ROOT / "data/raw/splicemap/cal_chr1_spliceai_rep1_vs_rep2.tsv.gz"
    rows = []
    with gzip.open(pred_path, "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            # FIRST STATEMENT: strictly CAL chr1 ONLY
            if row["chr"].strip() != "chr1":
                continue
            pos0 = int(row["site_pos0"])
            st = row["strand"].strip()
            seq_c = seqs_hg38["chr1"]
            w = seq_c[pos0 - 20 : pos0 + 21] if st == "+" else seq_c[pos0 - 21 : pos0 + 20].translate(RC_TRANS)[::-1]
            gid = row["gene_id"].strip()
            rows.append((w, float(row["y_psi"]), float(row["rep1_cal0"]), float(row["rep2_cal0"]), gene_to_blk2mb[gid], gene_to_sb10[gid]))

    X_int = encode_seqs([r[0] for r in rows])[:, 10:31]
    y = np.array([r[1] for r in rows], dtype=np.float64)
    fA = np.array([r[2] for r in rows], dtype=np.float64)
    fB = np.array([r[3] for r in rows], dtype=np.float64)
    Z1 = np.column_stack([np.ones(len(y)), order1_design(X_int)])
    d_lin = Z1 @ np.linalg.lstsq(Z1, fA - fB, rcond=None)[0]
    fA_adj, fB_adj = fA - 0.5 * d_lin, fB + 0.5 * d_lin

    _, blk2mb = np.unique([r[4] for r in rows], return_inverse=True)
    uniq_sb, sb_10mb = np.unique([r[5] for r in rows], return_inverse=True)
    rho_obs = float(np.corrcoef(fA, fB)[0, 1])

    tasks = [(r, seed_tag, X_int, y, fA, fB, fA_adj, fB_adj, blk2mb.astype(np.int32), sb_10mb.astype(np.int32), uniq_sb) for r in range(R)]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        outs = list(ex.map(_suite7a_worker, tasks))
    c_l, nt_l = summarize_cell(
        "suite7a_real_dd_loss_splicemap_10mb", "REAL",
        [o[0] for o in outs], [o[1] for o in outs], 1,
        [o[4] for o in outs], [o[5] for o in outs],
        oracle_role="reference_only",
        oracle_note="Low squared-loss-diff ICC; unclustered rate reported as measured; required clustering oracle carried by Suite 3b germline and required paired oracle by Suite 7a/7b dd-resid.",
    )
    c_r, nt_r = summarize_cell(
        "suite7a_real_dd_resid_splicemap_10mb", "REAL",
        [o[2] for o in outs], [o[3] for o in outs], 3,
        [o[6] for o in outs], [o[7] for o in outs],
        oracle_role="required_conservative",
    )
    k_adj = int(sum(o[8] <= 0.05 for o in outs))
    lam_adj = float(np.median(np.concatenate([o[9].ravel() for o in outs])) / chi2.ppf(0.5, 3))
    c_r["primary_uses_raw_unadjusted_models"] = True
    c_r["linear_adjusted_diagnostic"] = {"k_reject_005": k_adj, "R": R, "fwer_hat": round(k_adj / R, 4), "lambda_hat": round(lam_adj, 4)}
    dt = round(time.time() - t0, 2)
    for c in (c_l, c_r):
        c["n_sites_cal_5ss"] = len(rows)
        c["n_2mb_test_blocks"] = int(blk2mb.max()) + 1
        c["n_10mb_coarse_superblocks"] = len(uniq_sb)
        c["rho_obs_rep1_vs_rep2"] = round(rho_obs, 4)
        c["elapsed_s"] = dt
    print(f"  [Suite 7a REAL SpliceMap 10-Mb (UNADJUSTED, blk2mb C={int(blk2mb.max())+1})] dd-loss k={c_l['k_reject_005']}/{R} (lam={c_l['lambda_hat']}), dd-resid k={c_r['k_reject_005']}/{R} (lam={c_r['lambda_hat']}, adj_diag={k_adj}/{R}, or_lam={c_r['oracle_lambda_hat']}) ({dt}s)", flush=True)
    return [(c_l, nt_l), (c_r, nt_r)]


# ============================================================================
# STEER 26 PRE-CP1-T1 PATH CHECKS (Nested-CV Booster Null + block_local_center Parity)
# ============================================================================
def run_steer26_checks(seqs_hg38: dict, germ_data: tuple, seed_tag: str) -> dict:
    t0 = time.time()
    rng = np.random.default_rng(tuple_seed(seed_tag, "steer26"))

    # 26(a): True in-fold Nested-CV Sparse Residual Booster Null Check (Gaussian HARPE CAL + NB PRO-cap CAL!)
    X_h, y_h, cl_h = load_harpe_cal()
    sub_idx = rng.choice(len(y_h), size=4000, replace=False)
    X_h_sub = order1_design(X_h[sub_idx, :12])
    y_h_sub = y_h[sub_idx]
    cl_h_sub = cl_h[sub_idx]
    eta_h_base = np.full(len(y_h_sub), float(y_h_sub.mean()), dtype=np.float64)
    gauss_deltas = []
    for r in range(40):
        # Null permutation across clusters
        yp = rng.permutation(y_h_sub)
        out_b = nested_cv_sparse_booster(
            X_h_sub, yp, eta_h_base, cl_h_sub, family="gaussian", n_folds=5,
            sigma2=float(np.var(yp, ddof=1)), alpha_screen=0.10,
        )
        gauss_deltas.append(out_b["delta"])

    # NB Booster null on real ENCODE K562 PRO-cap CAL (chr10 ONLY!)
    import pyBigWig
    bw_p = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF994CSC.bigWig"))
    bw_m = pyBigWig.open(str(ROOT / "data/raw/procap/ENCFF253HUA.bigWig"))
    nb_rows = []
    with (ROOT / "splits/manifests/habitat3_procap_secondary/procap_k562_cal.tsv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strictly CAL chr10 ONLY (excludes VAULT_FINAL chr9 & DEV chr8)
            if chrom != "chr10":
                continue
            s, e = int(row["start"]), int(row["end"])
            mid = (s + e) // 2
            w21 = seqs_hg38["chr10"][mid - 10 : mid + 11]
            if len(w21) != 21 or not (set(w21) <= {"A", "C", "G", "T"}):
                continue
            c1 = abs(bw_p.stats(chrom, s, e, type="sum")[0] or 0.0) + abs(bw_m.stats(chrom, s, e, type="sum")[0] or 0.0)
            nb_rows.append((w21, c1, mid // 1_000_000))
    bw_p.close()
    bw_m.close()
    X_nb = order1_design(encode_seqs([r[0] for r in nb_rows]))
    y_nb = np.array([r[1] for r in nb_rows], dtype=np.float64)
    blk_nb = np.array([r[2] for r in nb_rows], dtype=np.int32)
    mu_nb_0 = max(float(y_nb.mean()), 1.0)
    alpha_nb_cal = max(0.05, float((np.var(y_nb) - mu_nb_0) / (mu_nb_0 ** 2)))
    eta_nb_base = np.full(len(y_nb), math.log(mu_nb_0), dtype=np.float64)
    nb_deltas = []
    for r in range(40):
        yp = rng.permutation(y_nb)
        out_b = nested_cv_sparse_booster(
            X_nb, yp, eta_nb_base, blk_nb, family="nb", n_folds=5,
            alpha_nb=alpha_nb_cal, alpha_screen=0.10,
        )
        nb_deltas.append(out_b["delta"])

    g_mean = float(np.mean(gauss_deltas))
    nb_mean = float(np.mean(nb_deltas))
    booster_ok = (g_mean <= 0.001) and (nb_mean <= 0.0005)

    # 26(b): Exact numerical parity test (< 1e-10) between src/ _block_scores_order1(block_local_center=True)
    # and Suite 3b's vectorized sparse implementation on a strided real CAL chr16 50,000-site (150,000 site x allele)
    # subsample spanning ALL 785 100-kb blocks on chr16!
    b_seq, acc_idx, blk_id, y1_arrs = germ_data
    N_sub = 50_000
    stride_p = len(acc_idx) // N_sub
    pick_p = np.arange(0, len(acc_idx), stride_p)[:N_sub]
    sub_acc = acc_idx[pick_p]
    sub_blk = blk_id[pick_p]
    _, sub_blk = np.unique(sub_blk, return_inverse=True)
    sub_blk = sub_blk.astype(np.int32)
    C_sub = int(sub_blk.max()) + 1
    blk_n_sub = np.bincount(sub_blk, minlength=C_sub).astype(np.float64)
    offsets = [-10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    M = len(offsets)

    # Map original chr16 accessible index -> subsample index (-1 if not in subsample)
    orig_to_sub = np.full(len(acc_idx), -1, dtype=np.int32)
    orig_to_sub[pick_p] = np.arange(N_sub, dtype=np.int32)

    X_site = np.column_stack([b_seq[sub_acc + off] for off in offsets]).astype(np.int8)
    X_dense = np.vstack([X_site, X_site, X_site])
    blk_dense = np.concatenate([sub_blk, sub_blk, sub_blk])
    strata_dense = np.concatenate([
        np.zeros(N_sub, dtype=np.int32),
        np.ones(N_sub, dtype=np.int32),
        np.full(N_sub, 2, dtype=np.int32),
    ])
    y_dense = np.zeros(3 * N_sub, dtype=np.float64)
    y1_sub = []
    for a in range(3):
        mapped = orig_to_sub[y1_arrs[a]]
        hits_a = mapped[mapped >= 0]
        y1_sub.append(hits_a)
        y_dense[a * N_sub + hits_a] = 1.0
    w_dense = np.ones(3 * N_sub, dtype=np.float64)

    # Path 1: src/weft_audit/cluster_test.py _block_scores_order1(block_local_center=True)
    G_src = _block_scores_order1(X_dense, y_dense, w_dense, blk_dense, strata_dense, block_local_center=True)
    res_src = _hotelling_wild_bootstrap(G_src, B=500, rng=np.random.default_rng(12345))

    # Path 2: Suite 3b sparse vectorized identity on exact same sites
    G_sparse = np.zeros((M, C_sub, 3), dtype=np.float64)
    base_cnt = np.zeros((M, C_sub, 3), dtype=np.float64)
    for m_idx in range(M):
        bc = np.bincount(sub_blk * 4 + X_site[:, m_idx].astype(np.int32), minlength=C_sub * 4).reshape(C_sub, 4)
        base_cnt[m_idx] = bc[:, :3]
    for a in range(3):
        d_blk = sub_blk[y1_sub[a]]
        y_blk_mean = np.bincount(d_blk, minlength=C_sub).astype(np.float64) / np.maximum(blk_n_sub, 1.0)
        for m_idx in range(M):
            bk_d = X_site[y1_sub[a], m_idx]
            hit_bc = np.bincount(d_blk * 4 + bk_d.astype(np.int32), minlength=C_sub * 4).reshape(C_sub, 4)[:, :3]
            G_sparse[m_idx] += hit_bc - y_blk_mean[:, None] * base_cnt[m_idx]
    res_sparse = _hotelling_wild_bootstrap(G_sparse, B=500, rng=np.random.default_rng(12345))

    max_G_diff = float(np.max(np.abs(G_src - G_sparse)))
    max_T_diff = float(np.max(np.abs(res_src["T_obs"] - res_sparse["T_obs"])))
    p_diff = abs(res_src["p_min"] - res_sparse["p_min"])
    parity_ok = (max_G_diff < 1e-10) and (max_T_diff < 1e-10) and (p_diff == 0.0)

    out = {
        "nested_cv_booster_null": {
            "R": 40,
            "alpha_screen_stress": 0.10,
            "gaussian_harpe_cal": {
                "metric": "delta_R2",
                "mean_delta": round(g_mean, 6),
                "max_delta": round(float(np.max(gauss_deltas)), 6),
                "pass": bool(g_mean <= 0.001),
            },
            "nb_procap_cal": {
                "metric": "delta_LL_bits",
                "mean_delta": round(nb_mean, 6),
                "max_delta": round(float(np.max(nb_deltas)), 6),
                "pass": bool(nb_mean <= 0.0005),
            },
            "pass": bool(booster_ok),
        },
        "block_local_center_parity": {
            "n_sites_chr16_cal": N_sub,
            "n_site_x_allele_rows": 3 * N_sub,
            "n_100kb_blocks": C_sub,
            "max_abs_diff_G_tensor": max_G_diff,
            "max_abs_diff_T_obs": max_T_diff,
            "abs_diff_p_min": p_diff,
            "pass": bool(parity_ok),
        },
        "overall_pass": bool(booster_ok and parity_ok),
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(f"  [Steer 26 Booster Null] Gauss mean_dR2={g_mean:+.6f}, NB mean_dLL={nb_mean:+.6f} -> {'PASS' if booster_ok else 'FAIL'}", flush=True)
    print(f"  [Steer 26 block_local Parity] max|G_src-G_sp|={max_G_diff:.2e}, max|T_diff|={max_T_diff:.2e} -> {'PASS' if parity_ok else 'FAIL'}", flush=True)
    return out


# ============================================================================
# VALIDATION CHECK 8 — Multi-Habitat MDE_80% Power-Certificate Calibration (Steer 24)
# Tests ALL 3 Primary Habitats' real CAL block structures with R8=200 (+ R8=500 expand rule)!
# ============================================================================
def _check8_worker(args):
    hab, mode, mult, r, seed_tag, X_use, y_base, blocks, shift_mode, size_groups, beta_mde, ind_target, pairs, blc = args
    rng = np.random.default_rng(tuple_seed(seed_tag, "check8", hab, mode, mult, r))
    N = len(y_base)
    if shift_mode == "cshift":
        sh = int(rng.integers(int(0.05 * N), int(0.95 * N)))
        y = np.roll(y_base, -sh).copy()
    else:
        y = np.empty_like(y_base)
        for sz, clist in size_groups.items():
            if len(clist) == 1:
                y[clist[0]] = y_base.mean() - (y_base[clist[0]] - y_base.mean())
            else:
                donors = _derange(list(range(len(clist))), rng)
                for di, si in enumerate(donors):
                    y[clist[di]] = y_base[clist[si]]
    y = y + (mult * beta_mde) * ind_target
    w = np.ones(N, dtype=np.float64) / max(float(np.var(y_base, ddof=1)), 1e-8)
    u = (y - y.mean()) * w
    if mode == "order1":
        res = cluster_wild_bootstrap_order1(X_use, u, w, blocks, B=500, seed=tuple_seed(seed_tag, "c8b", hab, mode, mult, r), block_local_center=blc)
    else:
        res = cluster_wild_bootstrap_order2(X_use, u, w, blocks, pairs=pairs, B=500, seed=tuple_seed(seed_tag, "c8b", hab, mode, mult, r), project_full_order1=True, block_local_center=blc)
    return res["p_min"] <= 0.05


def _eval_check8_arm(hab, mode, R8, seed_tag, X_use, y_base, blocks, shift_mode, size_groups, ind_target, pairs, blc, workers):
    N = len(y_base)
    uniq_b, inv_b = np.unique(blocks, return_inverse=True)
    C = len(uniq_b)
    rng = np.random.default_rng(tuple_seed(seed_tag, "c8_init", hab, mode))
    var_y = max(float(np.var(y_base, ddof=1)), 1e-8)
    w0 = np.ones(N, dtype=np.float64) / var_y

    # Measure stable empirical Westfall-Young c_0.05 averaged over 5 null draws
    crits = []
    for d in range(5):
        if shift_mode == "cshift":
            y0 = np.roll(y_base, -int(rng.integers(int(0.05 * N), int(0.95 * N))))
        else:
            y0 = rng.permutation(y_base)
        u0 = (y0 - y0.mean()) * w0
        if mode == "order1":
            crits.append(cluster_wild_bootstrap_order1(X_use, u0, w0, blocks, B=1000, seed=tuple_seed(seed_tag, "c8wy", hab, mode, d), block_local_center=blc)["crit_95"])
        else:
            crits.append(cluster_wild_bootstrap_order2(X_use, u0, w0, blocks, pairs=pairs, B=1000, seed=tuple_seed(seed_tag, "c8wy", hab, mode, d), project_full_order1=True, block_local_center=blc)["crit_95"])
    crit = float(np.mean(crits))

    # Compute exact orthogonalized target indicator variance (and block DEFF!)
    if mode == "order1":
        if blc:
            # Subtract block-local mean of indicator
            bm = np.bincount(inv_b, weights=ind_target, minlength=C) / np.maximum(np.bincount(inv_b, minlength=C), 1)
            ind_o = ind_target - bm[inv_b]
        else:
            # Project orthogonal to [1, C_12df] matching _block_scores_order1(project_floor1a=True)!
            Z_1a = np.column_stack([np.ones(N), composition_basis_12df(X_use)[0]])
            Q_1a, _ = np.linalg.qr(Z_1a, mode="reduced")
            ind_o = ind_target - Q_1a @ (Q_1a.T @ ind_target)
    else:
        Z_nuis = np.column_stack([np.ones(N), order1_design(X_use), composition_basis_12df(X_use)[0]])
        if blc:
            # Subtract block-local means before QR
            bm_i = np.bincount(inv_b, weights=ind_target, minlength=C) / np.maximum(np.bincount(inv_b, minlength=C), 1)
            ind_loc = ind_target - bm_i[inv_b]
            Q_n, _ = np.linalg.qr(Z_nuis, mode="reduced")
            ind_o = ind_loc - Q_n @ (Q_n.T @ ind_loc)
        else:
            Q_n, _ = np.linalg.qr(Z_nuis, mode="reduced")
            ind_o = ind_target - Q_n @ (Q_n.T @ ind_target)

    # Measure empirical cluster DEFF on shifted/permuted real residuals for exact cluster-adjusted W_eff_cell!
    deffs = []
    for d in range(10):
        y0 = np.roll(y_base, -int(rng.integers(int(0.05 * N), int(0.95 * N)))) if shift_mode == "cshift" else rng.permutation(y_base)
        sc = ind_o * ((y0 - y0.mean()) / var_y)
        v_iid = float(np.sum(sc ** 2))
        bs = np.bincount(inv_b, weights=sc, minlength=C)
        deffs.append(float(np.sum(bs ** 2)) / max(v_iid, 1e-12))
    deff_emp = max(float(np.mean(deffs)), 1.0)
    mc = np.bincount(inv_b, minlength=C).astype(np.float64)
    c_eff = float((mc.sum() ** 2) / max(float(np.sum(mc ** 2)), 1.0))
    w_eff_cell = float(np.sum(ind_o ** 2)) / (var_y * deff_emp)
    df = 3 if mode == "order1" else 9
    n_cells = X_use.shape[1] if mode == "order1" else len(pairs)
    mde_obj = compute_mde_80(w_eff_cell, df=df, n_cells=n_cells, crit_override=crit, n_blocks=C, c_eff=c_eff)

    def _run_mult(m_val, R_use, s_tag):
        tasks = [(hab, mode, m_val, r, s_tag, X_use, y_base, blocks, shift_mode, size_groups, mde_obj["mde_80_beta"], ind_target, pairs, blc) for r in range(R_use)]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            hits = list(ex.map(_check8_worker, tasks))
        return int(sum(hits)), round(float(np.mean(hits)), 4)

    powers = {}
    k0 = 0
    for mult in (0.0, 0.5, 1.0, 2.0):
        k_m, p_m = _run_mult(mult, R8, seed_tag)
        powers[str(mult)] = p_m
        if mult == 0.0:
            k0 = k_m

    # Registered Steer 24 §3 expansion rule (matching §1.4): if 0.0x lands in [17, 20]/200, expand 0.0x on fresh seed to R=500!
    null_expanded = None
    null_ok = (k0 <= 16) if R8 == 200 else (powers["0.0"] <= 0.08)
    if R8 == 200 and 17 <= k0 <= 20:
        exp_seed = f"{seed_tag}-c8-expand500"
        k0_500, p0_500 = _run_mult(0.0, 500, exp_seed)
        null_expanded = {"initial_k_200": k0, "expanded_k_500": k0_500, "expanded_p_500": p0_500, "seed_tag": exp_seed}
        null_ok = k0_500 <= 33
        powers["0.0_expanded_500"] = p0_500

    ok = (
        0.70 <= powers["1.0"] <= 0.90
        and (powers["1.0"] - powers["0.5"]) >= 0.25
        and null_ok
        and powers["2.0"] >= 0.98
    )
    out = {
        "n_sites": N,
        "n_blocks": C,
        "block_local_center": blc,
        "empirical_block_deff": round(deff_emp, 4),
        "analytical_mde": mde_obj,
        "empirical_power": powers,
        "null_expansion_r500": null_expanded,
        "pass": bool(ok),
    }
    print(f"  [Check 8 {hab} {mode}] N={N}, C={C}, DEFF={deff_emp:.3f}, beta_MDE={mde_obj['mde_80_beta']:.4f}, power={powers} -> {'PASS' if ok else 'FAIL'}", flush=True)
    return out


def run_check8(seqs_hg38: dict, germ_data: tuple, R8: int, seed_tag: str, workers: int) -> dict:
    """Steer 24: Multi-Habitat Check 8 across ALL 3 Primary habitats' real CAL block structures!"""
    t0 = time.time()
    arms = {}

    # 1. Habitat #1: GTEx v8 SpliceMap CAL chr1 5'ss (N=8,750, 101 unequal blk2mb blocks, circular-shifted Pangolin Floor-0 residuals)
    gene_to_blk2mb = _load_splicemap_cal_gene_blk2mb()
    seq_c1 = seqs_hg38["chr1"]
    rows_h1 = []
    with gzip.open(ROOT / "data/raw/splicemap/cal_chr1_predictions.tsv.gz", "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["chr"].strip() != "chr1" or row["site_type"].strip() != "5ss_donor":
                continue
            pos0 = int(row["site_pos0"])
            st = row["strand"].strip()
            w = seq_c1[pos0 - 20 : pos0 + 21] if st == "+" else seq_c1[pos0 - 21 : pos0 + 20].translate(RC_TRANS)[::-1]
            rows_h1.append((pos0, w, float(row["y_psi"]) - float(row["pangolin_cal0"]), gene_to_blk2mb[row["gene_id"].strip()]))
    rows_h1.sort(key=lambda t: t[0])
    X_h1_21 = encode_seqs([r[1] for r in rows_h1])[:, 10:31]
    X_h1_13 = np.delete(X_h1_21[:, 3:18], [7, 8], axis=1)  # 13 variable flanking positions around 5'ss (78 pairs)
    y_h1 = np.array([r[2] for r in rows_h1], dtype=np.float64)
    y_h1 = (y_h1 - y_h1.mean()) / max(y_h1.std(ddof=1), 1e-8)
    blk_h1 = np.array([r[3] for r in rows_h1])
    pairs_h1 = [(i, j) for i in range(13) for j in range(i + 1, 13)]
    arms["habitat1_splicemap_blk2mb_order1"] = _eval_check8_arm(
        "hab1_sm", "order1", R8, seed_tag, X_h1_21, y_h1, blk_h1, "cshift", None,
        (X_h1_21[:, 5] == 0).astype(np.float64), None, False, workers,
    )
    arms["habitat1_splicemap_blk2mb_order2"] = _eval_check8_arm(
        "hab1_sm", "order2", R8, seed_tag, X_h1_13, y_h1, blk_h1, "cshift", None,
        ((X_h1_13[:, 2] == 0) & (X_h1_13[:, 9] == 2)).astype(np.float64), pairs_h1, False, workers,
    )

    # 2. Habitat #2: 1000G Germline CAL chr16 subsample (N=20,000 accessible sites across real 100-kb blk100kb blocks, block_local_center=True!)
    b_seq, acc_idx, blk_id, y1_arrs = germ_data
    # Strided 20,000 accessible sites spanning all 785 100-kb blocks on chr16!
    stride = len(acc_idx) // 20_000
    pick_g = np.arange(0, len(acc_idx), stride)[:20_000]
    pos_g = acc_idx[pick_g]
    blk_g = blk_id[pick_g]
    # Keep blocks with >= 10 sites for clean within-block centering
    bc_g = np.bincount(blk_g)
    keep_g = bc_g[blk_g] >= 10
    pos_g = pos_g[keep_g]
    blk_g = blk_g[keep_g]
    offsets_21 = [-10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    X_h2_20 = np.column_stack([b_seq[pos_g + off] for off in offsets_21]).astype(np.int8)
    # Real CAL chr16 rare SNV indicator (any alt) on these exact accessible positions, standardized!
    y1_any = np.zeros(len(acc_idx), dtype=np.float64)
    for a in range(3):
        y1_any[y1_arrs[a]] = 1.0
    y_h2 = y1_any[pick_g[keep_g]]
    y_h2 = (y_h2 - y_h2.mean()) / max(y_h2.std(ddof=1), 1e-8)
    pairs_h2 = [(i, j) for i in range(12) for j in range(i + 1, 12)]
    arms["habitat2_germline_blk100kb_order1"] = _eval_check8_arm(
        "hab2_germ", "order1", R8, seed_tag, X_h2_20, y_h2, blk_g, "cshift", None,
        (X_h2_20[:, 5] == 0).astype(np.float64), None, True, workers,
    )
    arms["habitat2_germline_blk100kb_order2"] = _eval_check8_arm(
        "hab2_germ", "order2", R8, seed_tag, X_h2_20[:, :12], y_h2, blk_g, "cshift", None,
        ((X_h2_20[:, 3] == 0) & (X_h2_20[:, 7] == 2)).astype(np.float64), pairs_h2, True, workers,
    )

    # 3. Habitat #3: HARPE DPR CAL (N=10,000 sequences across real unequal seq_cluster blocks, block-intact derangement)
    X_h3_all, y_h3_all, cl_h3_all = load_harpe_cal()
    rng_h3 = np.random.default_rng(tuple_seed(seed_tag, "c8_harpe_sub"))
    uniq_cl = np.unique(cl_h3_all)
    pick_cl = set(rng_h3.choice(uniq_cl, size=9700, replace=False))
    keep_i = [i for i, cid in enumerate(cl_h3_all) if cid in pick_cl]
    X_h3 = X_h3_all[keep_i]
    y_h3 = y_h3_all[keep_i]
    y_h3 = (y_h3 - y_h3.mean()) / max(y_h3.std(ddof=1), 1e-8)
    cl_h3 = cl_h3_all[keep_i]
    _, cl_inv = np.unique(cl_h3, return_inverse=True)
    cl_to_idx = defaultdict(list)
    for i, cid in enumerate(cl_inv):
        cl_to_idx[int(cid)].append(i)
    sg_h3 = defaultdict(list)
    for idxs in cl_to_idx.values():
        sg_h3[len(idxs)].append(np.array(idxs, dtype=np.int32))
    # Group fine clusters into 200 macro-blocks for fast sandwich (keeping exact seq_clusters strictly intact!)
    macro_blk_h3 = (cl_inv % 200).astype(np.int32)
    pairs_h3 = [(i, j) for i in range(12) for j in range(i + 1, 12)]
    arms["habitat3_harpe_seqcluster_order1"] = _eval_check8_arm(
        "hab3_harpe", "order1", R8, seed_tag, X_h3, y_h3, macro_blk_h3, "derange", dict(sg_h3),
        (X_h3[:, 5] == 0).astype(np.float64), None, False, workers,
    )
    arms["habitat3_harpe_seqcluster_order2"] = _eval_check8_arm(
        "hab3_harpe", "order2", R8, seed_tag, X_h3[:, :12], y_h3, macro_blk_h3, "derange", dict(sg_h3),
        ((X_h3[:, 3] == 0) & (X_h3[:, 7] == 2)).astype(np.float64), pairs_h3, False, workers,
    )

    overall = all(v["pass"] for v in arms.values())
    return {
        "R": R8,
        "arms": arms,
        "overall_pass": bool(overall),
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suites", default="1,2,3,4,5,6,7a,7b,8,26", help="Comma-separated suite IDs: 1,2,3,3a,3b,4,5,6,7a,7b,8,26")
    ap.add_argument("--R", type=int, default=200)
    ap.add_argument("--R8", type=int, default=200)
    ap.add_argument("--seed-tag", default="weft-audit-cp0b-r2-confirm-v1")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out-path", default=str(DEFAULT_OUT))
    args = ap.parse_args()

    wanted = {s.strip() for s in args.suites.split(",") if s.strip()}
    need_chroms = set()
    if wanted & {"1", "5", "6", "7b"}:
        need_chroms |= {"chr16", "chr22"}
    if wanted & {"3", "3b", "8", "26"}:
        need_chroms.add("chr16")
    if wanted & {"3", "3a", "4", "7a", "8"}:
        need_chroms.add("chr1")
    if "2" in wanted:
        need_chroms |= {"chr8", "chr10"}
    if "26" in wanted:
        need_chroms.add("chr10")

    print(f"Loading hg38 chroms {sorted(need_chroms)} for suites {sorted(wanted)} (R={args.R}, R8={args.R8}, seed={args.seed_tag})...", flush=True)
    seqs_hg38 = load_hg38_chroms(need_chroms)

    X_cal_21 = X_dev_21 = X_cal_31 = X_dev_31 = None
    if wanted & {"1", "6", "7b"}:
        X_cal_21 = sample_germline_accessible_windows("chr16", ROOT / "splits/manifests/habitat2_germline/germline_cal_chr16_accessible.bed", seqs_hg38["chr16"], 10000, 21, tuple_seed(args.seed_tag, "xcal21"))
        X_dev_21 = sample_germline_accessible_windows("chr22", ROOT / "splits/manifests/habitat2_germline/germline_dev_chr22_accessible.bed", seqs_hg38["chr22"], 10000, 21, tuple_seed(args.seed_tag, "xdev21"))
    if "5" in wanted:
        X_cal_31 = sample_germline_accessible_windows("chr16", ROOT / "splits/manifests/habitat2_germline/germline_cal_chr16_accessible.bed", seqs_hg38["chr16"], 10000, 31, tuple_seed(args.seed_tag, "xcal31"))
        X_dev_31 = sample_germline_accessible_windows("chr22", ROOT / "splits/manifests/habitat2_germline/germline_dev_chr22_accessible.bed", seqs_hg38["chr22"], 10000, 31, tuple_seed(args.seed_tag, "xdev31"))

    germ_data = None
    if wanted & {"3", "3b", "8", "26"}:
        germ_data = _load_germline_cal_chr16(seqs_hg38)

    cell_pairs = []  # list of (cell_dict, norm_T_array)
    if "1" in wanted:
        cell_pairs.extend(run_suite1(X_cal_21, X_dev_21, args.R, args.seed_tag, args.workers))
    if "2" in wanted:
        cell_pairs.extend(run_suite2(seqs_hg38, args.R, args.seed_tag, args.workers))
    if "3" in wanted or "3a" in wanted:
        cell_pairs.extend(run_suite3_splicemap_and_harpe(seqs_hg38, args.R, args.seed_tag, args.workers))
    if "3" in wanted or "3b" in wanted:
        cell_pairs.extend(run_suite3_germline_100kb(germ_data, args.R, args.seed_tag))
    if "4" in wanted:
        cell_pairs.extend(run_suite4(seqs_hg38, args.R, args.seed_tag, args.workers))
    if "5" in wanted:
        cell_pairs.extend(run_suite5(X_cal_31, X_dev_31, args.R, args.seed_tag, args.workers))
    if "6" in wanted:
        cell_pairs.extend(run_suite6(X_dev_21, args.R, args.seed_tag, args.workers))
    if "7a" in wanted:
        cell_pairs.extend(run_suite7a_real_splicemap(seqs_hg38, args.R, args.seed_tag, args.workers))
    if "7b" in wanted:
        cell_pairs.extend(run_suite7b(X_dev_21, args.R, args.seed_tag, args.workers))

    steer26_res = run_steer26_checks(seqs_hg38, germ_data, args.seed_tag) if "26" in wanted else None
    check8_res = run_check8(seqs_hg38, germ_data, args.R8, args.seed_tag, args.workers) if "8" in wanted else None

    # Gate A §1.4 automatic R=500 fresh-seed expansion for any cell in [17, 20]/200 (never for k >= 21!)
    exp_seed = f"{args.seed_tag}-expand500"
    expanded = []
    if args.R == 200:
        for idx, (c, nt) in enumerate(cell_pairs):
            if c["cell_status"] != "REPAIR_EXPAND":
                continue
            cname = c["cell"]
            print(f"  [§1.4 AUTO-EXPAND R=500] {cname} had k={c['k_reject_005']}/200 -> running fresh seed {exp_seed} at R=500...", flush=True)
            new_pair = None
            if cname.startswith("suite1_"):
                fam = cname.split("_", 1)[1]
                blocks_1 = np.repeat(np.arange(100, dtype=np.int32), len(X_dev_21) // 100)
                with ProcessPoolExecutor(max_workers=args.workers) as ex:
                    outs = list(ex.map(_suite1_worker, [(fam, r, exp_seed, X_cal_21, X_dev_21, blocks_1) for r in range(500)]))
                new_pair = summarize_cell(cname, "SEMI-SYNTHETIC", [o[0] for o in outs], [o[1] for o in outs], 3, [o[2] for o in outs], [o[3] for o in outs], oracle_role="required_anti_conservative")
            elif cname == "suite2_real_encode_procap_nb_10mb":
                new_pair = run_suite2(seqs_hg38, 500, exp_seed, args.workers)[0]
            elif cname.startswith("suite3_real_splicemap_"):
                view = cname.replace("suite3_real_splicemap_", "")
                _, X_int_s, y_s, _, blk_s, _ = load_splicemap_cal_view(seqs_hg38, view)
                with ProcessPoolExecutor(max_workers=args.workers) as ex:
                    outs = list(ex.map(_suite3_splicemap_worker, [(view, r, exp_seed, X_int_s, y_s, blk_s) for r in range(500)]))
                new_pair = summarize_cell(cname, "REAL", [o[0] for o in outs], [o[1] for o in outs], 3, [o[2] for o in outs], [o[3] for o in outs], oracle_role="reference_only", oracle_note=c.get("oracle_note", ""))
            elif cname == "suite3_real_germline_100kb_site_x_allele":
                new_pair = run_suite3_germline_100kb(germ_data, 500, exp_seed)[0]
            elif cname == "suite3_real_harpe_dpr":
                new_pair = [p for p in run_suite3_splicemap_and_harpe(seqs_hg38, 500, exp_seed, args.workers) if p[0]["cell"] == cname][0]
            elif cname.startswith("suite4"):
                new_pair = [p for p in run_suite4(seqs_hg38, 500, exp_seed, args.workers) if p[0]["cell"] == cname][0]
            elif cname == "suite5_floor1a_nonlinear_trap":
                new_pair = run_suite5(X_cal_31, X_dev_31, 500, exp_seed, args.workers)[0]
            elif cname.startswith("suite6_heterosced_cpg_"):
                dist = cname.rsplit("_", 1)[1]
                blocks_6 = np.repeat(np.arange(100, dtype=np.int32), len(X_dev_21) // 100)
                pairs_6 = [(i, j) for i in range(5, 16) for j in range(i + 1, 16)]
                with ProcessPoolExecutor(max_workers=args.workers) as ex:
                    outs = list(ex.map(_suite6_worker, [(dist, r, exp_seed, X_dev_21, blocks_6, pairs_6) for r in range(500)]))
                new_pair = summarize_cell(cname, "SEMI-SYNTHETIC", [o[0] for o in outs], [o[1] for o in outs], 9, [o[2] for o in outs], [o[3] for o in outs], oracle_role="required_anti_conservative", oracle_df=1)
            elif cname.startswith("suite7a_"):
                new_pair = [p for p in run_suite7a_real_splicemap(seqs_hg38, 500, exp_seed, args.workers) if p[0]["cell"] == cname][0]
            elif cname.startswith("suite7b_"):
                rho = float(cname.rsplit("_", 1)[1])
                X_sub = X_dev_21[:5000]
                blocks_7 = np.repeat(np.arange(100, dtype=np.int32), 50)
                with ProcessPoolExecutor(max_workers=args.workers) as ex:
                    outs = list(ex.map(_suite7b_worker, [(rho, r, exp_seed, X_sub, blocks_7) for r in range(500)]))
                if "dd_loss" in cname:
                    new_pair = summarize_cell(cname, "SEMI-SYNTHETIC", [o[0] for o in outs], [o[1] for o in outs], 1, [o[4] for o in outs], [o[5] for o in outs], oracle_role="required_conservative", oracle_df=3)
                else:
                    new_pair = summarize_cell(cname, "SEMI-SYNTHETIC", [o[2] for o in outs], [o[3] for o in outs], 3, [o[4] for o in outs], [o[5] for o in outs], oracle_role="required_conservative")
            if new_pair is not None:
                nc, nnt = new_pair
                nc["initial_r200_k"] = c["k_reject_005"]
                nc["initial_r200_fwer"] = c["fwer_hat"]
                nc["expanded_seed_tag"] = exp_seed
                print(f"  [§1.4 EXPANDED R=500 RESULT] {cname}: k={nc['k_reject_005']}/500 ({nc['fwer_hat']}), lam={nc['lambda_hat']} -> {nc['cell_status']}", flush=True)
                cell_pairs[idx] = (nc, nnt)
                expanded.append(cname)

    # Gate A family-calibrated summary (docs/NULL_SUITES_SPEC.md §1.4-1.5, exact pooled median lambda_hat!)
    real_pairs = [(c, nt) for c, nt in cell_pairs if c["class"] == "REAL"]
    semi_pairs = [(c, nt) for c, nt in cell_pairs if c["class"] == "SEMI-SYNTHETIC"]

    def _pool(pairs_list):
        if not pairs_list:
            return None
        cs = [c for c, _ in pairs_list]
        tot_k = sum(c["k_reject_005"] for c in cs)
        tot_r = sum(c["R"] for c in cs)
        pooled_lam = float(np.median(np.concatenate([nt for _, nt in pairs_list])))
        req_oracles = [c for c in cs if c["oracle_role"].startswith("required")]
        ref_oracles = [c for c in cs if c["oracle_role"] == "reference_only"]
        return {
            "n_cells": len(cs),
            "pooled_k": tot_k,
            "pooled_R": tot_r,
            "pooled_fwer": round(tot_k / tot_r, 4),
            "pooled_median_lambda_hat": round(pooled_lam, 4),
            "mean_cell_lambda_hat": round(float(np.mean([c["lambda_hat"] for c in cs])), 4),
            "all_cells_passed_1_4": all(c["cell_status"] in ("PASS", "PASS_EXPANDED_500") for c in cs),
            "n_required_oracles": len(req_oracles),
            "n_reference_only_oracles": len(ref_oracles),
            "all_required_oracles_failed": all(bool(c["oracle_requirement_met"]) for c in req_oracles),
        }

    pr = _pool(real_pairs)
    ps = _pool(semi_pairs)
    c8_ok = True if check8_res is None else bool(check8_res["overall_pass"])
    s26_ok = True if steer26_res is None else bool(steer26_res["overall_pass"])
    gate_a_pass = (
        (pr is None or (pr["all_cells_passed_1_4"] and pr["pooled_fwer"] <= 0.065 and 0.95 <= pr["pooled_median_lambda_hat"] <= 1.08 and pr["all_required_oracles_failed"]))
        and (ps is None or (ps["all_cells_passed_1_4"] and ps["pooled_fwer"] <= 0.065 and 0.95 <= ps["pooled_median_lambda_hat"] <= 1.08 and ps["all_required_oracles_failed"]))
        and c8_ok
        and s26_ok
    )

    results = {
        "command_line": " ".join(sys.argv),
        "seed_tag": args.seed_tag,
        "R": args.R,
        "R8": args.R8,
        "cells": [c for c, _ in cell_pairs],
        "expanded_cells_r500": expanded,
        "steer26_checks": steer26_res,
        "check8": check8_res,
        "gate_a_summary": {
            "REAL": pr,
            "SEMI-SYNTHETIC": ps,
            "steer26_checks_pass": s26_ok,
            "check8_pass": c8_ok,
            "GATE_A_PASS": bool(gate_a_pass),
        },
    }

    out_path = Path(args.out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2) + "\n")
    print("GATE A SUMMARY:", json.dumps(results["gate_a_summary"], indent=2), flush=True)
    print(f"Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
