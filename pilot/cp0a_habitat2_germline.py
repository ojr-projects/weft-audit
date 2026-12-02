#!/usr/bin/env python3
"""CP0a Habitat #2 (Germline Mutation Rates — Baymer ODD.nfe_min_ac_2):
Deterministic SHA256 accessible-interval manifests + CAL-only (chr16) spatial ACF (40-5000 bp),
1-Mb block ICC, Baymer CAL log-loss sanity check, and prediction-only DEV (chr22) W_eff & MDE_80%.

Strict guards enforced:
1. First-line VAULT_FINAL exclusion guard (chr20 VCF is NEVER opened; manifest stores accessible coordinate intervals only).
2. Steer 15 DEV-outcome guard: chr22 VCF is NEVER opened in CP0a! DEV computes ONLY accessible base counts,
   1-Mb block structure, and Baymer prediction-only Fisher weights scaled by CAL rare-SNV rate.
3. All outcome rates, spatial ACF (40-5000 bp), and 1-Mb block ICC are computed strictly on CAL (chr16).
4. ZERO estimator or null-suite code.
"""
import csv
import gzip
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2, ncx2

HG38_FA_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
STRICT_MASK_BED = Path("/home/oliver/code/weft-audit/data/raw/germline/20160622.allChr.mask.bed")
UMAP_K50_GZ = Path("/home/oliver/code/weft-audit/data/raw/annotations/k50.umap.bed.gz")
CAL_VCF_GZ = Path("/home/oliver/code/weft-audit/data/raw/germline/1000g_30x_chr16.annotated.vcf.gz")
BAYMER_ODD_CSV = Path(
    "/home/oliver/code/WEFT/data/germline/AdamsEA_Bayer_model_data/"
    "NFE_min_ac_2/ODD.nfe_min_ac_2.nc_accessibility_mask.summary_json_converted.csv"
)

MANIFEST_DIR = Path("/home/oliver/code/weft-audit/splits/manifests/habitat2_germline")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_habitat2_germline.json")
MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

# Authoritative Habitat #2 split (splits/SPLIT_PROTOCOL.md)
SPLIT_CHROMS = {
    "chr16": "CAL",
    "chr22": "DEV",
    "chr18": "VAL_DEV",
    "chr20": "VAULT_FINAL",
}
VAULT_CHROMS = {"chr20"}
BASE_TO_INT = {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3}
RC_TRANS = str.maketrans("ACGT", "TGCA")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def solve_ncp_80(df: int, crit: float) -> float:
    lo, hi = 0.0, max(50.0, crit * 3.0)
    while ncx2.sf(crit, df, hi) < 0.80:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if ncx2.sf(crit, df, mid) < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def load_hg38_chroms(target_chroms: set) -> dict:
    seqs = {}
    cur = None
    chunks = []
    with gzip.open(HG38_FA_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if cur in target_chroms:
                    seqs[cur] = "".join(chunks).upper()
                cur = line[1:].split()[0]
                chunks = []
            elif cur in target_chroms:
                chunks.append(line.strip())
    if cur in target_chroms:
        seqs[cur] = "".join(chunks).upper()
    return seqs


def load_bed_mask(bed_path: Path, chrom_lens: dict, is_gz: bool = False) -> dict:
    masks = {c: np.zeros(n, dtype=np.bool_) for c, n in chrom_lens.items()}
    opener = gzip.open if is_gz else open
    with opener(bed_path, "rt", encoding="ascii") as f:
        for line in f:
            if not line or line[0] in ("#", "t", "b"):
                continue
            parts = line.split("\t")
            c = parts[0]
            if c not in masks:
                continue
            s = max(0, int(parts[1]))
            e = min(chrom_lens[c], int(parts[2]))
            if e > s:
                masks[c][s:e] = True
    return masks


def load_baymer_9mer_total_mut_prob() -> np.ndarray:
    """Load Baymer ODD.nfe_min_ac_2 9-mer total substitution probability table (4^9 entries).

    Baymer CSV stores pyrimidine-centered (central base C or T) 9-mers with 3 alt probs per context.
    Purine-centered (A or G) 9-mers map via reverse complement.
    """
    probs = np.zeros(4 ** 9, dtype=np.float64)
    # Sum p across the 3 alternate alleles for each 9-mer context
    ctx_sum = defaultdict(float)
    with BAYMER_ODD_CSV.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row["mer_size"] != "9":
                continue
            ctx = row["context"].strip().upper()
            if len(ctx) == 9:
                ctx_sum[ctx] += float(row["p"])

    def encode_9mer(s: str) -> int:
        v = 0
        for ch in s:
            v = (v << 2) | BASE_TO_INT[ord(ch)]
        return v

    for ctx, p_tot in ctx_sum.items():
        probs[encode_9mer(ctx)] = p_tot
        rc = ctx.translate(RC_TRANS)[::-1]
        probs[encode_9mer(rc)] = p_tot
    return probs


def mask_to_intervals(mask: np.ndarray):
    padded = np.concatenate(([False], mask, [False]))
    diff = np.diff(padded.astype(np.int8))
    starts = np.flatnonzero(diff == 1)
    ends = np.flatnonzero(diff == -1)
    return starts, ends


def main():
    print("Loading hg38 target chromosomes (chr16, chr18, chr20, chr22)...", flush=True)
    target_chroms = set(SPLIT_CHROMS.keys())
    seqs = load_hg38_chroms(target_chroms)
    chrom_lens = {c: len(seqs[c]) for c in target_chroms}

    print("Loading 1000G StrictMask and Hoffman umap k50==1.0...", flush=True)
    strict_masks = load_bed_mask(STRICT_MASK_BED, chrom_lens, is_gz=False)
    umap_masks = load_bed_mask(UMAP_K50_GZ, chrom_lens, is_gz=True)

    # Build combined accessibility mask (StrictMask & umap k50 & valid ACGT across +-10bp window)
    acc_masks = {}
    manifest_info = {}
    for chrom, sp in SPLIT_CHROMS.items():
        raw_bytes = np.frombuffer(seqs[chrom].encode("ascii"), dtype=np.uint8)
        valid_acgt = (raw_bytes == ord("A")) | (raw_bytes == ord("C")) | (raw_bytes == ord("G")) | (raw_bytes == ord("T"))
        # Require all 21 bases [-10, +10] to be ACGT
        csum = np.concatenate(([0], np.cumsum(valid_acgt, dtype=np.int32)))
        win21_ok = np.zeros(len(raw_bytes), dtype=np.bool_)
        win21_ok[10:-10] = (csum[21:] - csum[:-21]) == 21
        acc = strict_masks[chrom] & umap_masks[chrom] & win21_ok
        acc_masks[chrom] = acc

        # Write deterministic BED manifest of accessible intervals + 1-Mb block counts (ZERO VCF data!)
        starts, ends = mask_to_intervals(acc)
        out_p = MANIFEST_DIR / f"germline_{sp.lower()}_{chrom}_accessible.bed"
        with out_p.open("w", encoding="ascii", newline="\n") as out:
            for s, e in zip(starts, ends):
                out.write(f"{chrom}\t{int(s)}\t{int(e)}\n")

        # 1-Mb block distribution
        n_mb = (len(raw_bytes) + 999_999) // 1_000_000
        block_counts = np.add.reduceat(acc.astype(np.int32), np.arange(0, len(raw_bytes), 1_000_000))
        nz = block_counts[block_counts > 0].astype(np.float64)
        m_eff = float((nz ** 2).sum() / nz.sum()) if len(nz) else 0.0
        manifest_info[sp] = {
            "chrom": chrom,
            "path": str(out_p),
            "n_accessible_bases": int(acc.sum()),
            "n_intervals": int(len(starts)),
            "n_1mb_blocks_nonempty": int(len(nz)),
            "m_eff_bases_per_block": round(m_eff, 1),
            "sha256": sha256_file(out_p),
        }
        print(f"  {sp} ({chrom}): {int(acc.sum()):,} accessible bases across {len(nz)} 1-Mb blocks", flush=True)

    # Load Baymer ODD 9-mer total substitution probabilities
    print("Loading Baymer ODD.nfe_min_ac_2 9-mer lookup table...", flush=True)
    baymer_lut = load_baymer_9mer_total_mut_prob()

    def compute_baymer_probs_for_chrom(chrom: str):
        raw_bytes = np.frombuffer(seqs[chrom].encode("ascii"), dtype=np.uint8)
        lut_base = np.full(256, 0, dtype=np.int32)
        lut_base[ord("A")] = 0
        lut_base[ord("C")] = 1
        lut_base[ord("G")] = 2
        lut_base[ord("T")] = 3
        b = lut_base[raw_bytes]
        acc_idx = np.flatnonzero(acc_masks[chrom])
        # Vectorized 9-mer encoding at acc_idx [-4..+4]
        code = np.zeros(len(acc_idx), dtype=np.int32)
        for off in range(-4, 5):
            code = (code << 2) | b[acc_idx + off]
        return acc_idx, baymer_lut[code]

    # Pass 2: CAL-ONLY (chr16) rare SNV outcomes (AC in {1, 2}), spatial ACF (40-5000 bp), 1-Mb block ICC, CAL log-loss
    print("Reading CAL-ONLY VCF (chr16) for rare SNVs (AC=1..2), ACF, and block ICC...", flush=True)
    cal_chrom = "chr16"
    cal_y_full = np.zeros(chrom_lens[cal_chrom], dtype=np.uint8)
    n_vcf_pass_snv_ac12 = 0
    with gzip.open(CAL_VCF_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.split("\t", 8)
            chrom = parts[0]
            # FIRST STATEMENT IN PARSER LOOP: strict VAULT_FINAL + CAL-only guard
            if chrom in VAULT_CHROMS or chrom != cal_chrom:
                continue
            if parts[6] != "PASS":
                continue
            ref, alt = parts[3], parts[4]
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            info = parts[7]
            # Parse AC= efficiently
            ac_val = None
            for tok in info.split(";"):
                if tok.startswith("AC="):
                    sval = tok[3:]
                    if "," not in sval and sval.isdigit():
                        ac_val = int(sval)
                    break
            if ac_val in (1, 2):
                pos0 = int(parts[1]) - 1
                if 0 <= pos0 < chrom_lens[cal_chrom]:
                    cal_y_full[pos0] = 1
                    n_vcf_pass_snv_ac12 += 1

    cal_idx, cal_baymer_raw = compute_baymer_probs_for_chrom(cal_chrom)
    cal_y = cal_y_full[cal_idx].astype(np.float64)
    p_obs_cal = float(cal_y.mean())
    mean_baymer_cal = float(cal_baymer_raw.mean())
    # Linear rate calibration factor from Baymer gnomAD NFE AC>=2 scale to 1000G AC=1..2 scale on CAL
    scale_factor = p_obs_cal / max(mean_baymer_cal, 1e-12)
    cal_p_scaled = np.clip(cal_baymer_raw * scale_factor, 1e-6, 1.0 - 1e-6)

    # CAL log-loss sanity check (Steer 13 transfer bar: must beat intercept by >= 0.002 bits/site)
    eps = 1e-12
    ll_intercept = -(p_obs_cal * math.log2(p_obs_cal + eps) + (1.0 - p_obs_cal) * math.log2(1.0 - p_obs_cal + eps))
    ll_baymer = -float(np.mean(cal_y * np.log2(cal_p_scaled) + (1.0 - cal_y) * np.log2(1.0 - cal_p_scaled)))
    delta_ll_cal_bits = ll_intercept - ll_baymer

    # CAL spatial autocorrelation (ACF) across lags 40..5,000 bp on accessible residuals r_i = y_i - p_i
    cal_resid_full = np.zeros(chrom_lens[cal_chrom], dtype=np.float32)
    cal_resid_full[cal_idx] = (cal_y - cal_p_scaled).astype(np.float32)
    cal_acc = acc_masks[cal_chrom]
    var_r_cal = float(np.var(cal_y - cal_p_scaled))
    acf_lags = {}
    for lag in (40, 100, 250, 500, 1000, 2500, 5000):
        both = cal_acc[:-lag] & cal_acc[lag:]
        n_pairs = int(both.sum())
        if n_pairs > 1000 and var_r_cal > 0:
            r1 = cal_resid_full[:-lag][both]
            r2 = cal_resid_full[lag:][both]
            cov = float(np.mean(r1 * r2) - np.mean(r1) * np.mean(r2))
            acf_lags[str(lag)] = {"n_pairs": n_pairs, "acf": round(cov / var_r_cal, 6)}
        else:
            acf_lags[str(lag)] = {"n_pairs": n_pairs, "acf": None}

    # CAL 1-Mb block cluster variance ratio PRE-Floor-1B (raw Baymer residuals: captures megabase regional shift!)
    cal_blocks = cal_idx // 1_000_000
    n_cal_blocks_total = int(cal_blocks.max()) + 1
    r_pre = cal_y - cal_p_scaled
    block_sums = np.bincount(cal_blocks, weights=r_pre, minlength=n_cal_blocks_total)
    block_sq_sums = np.bincount(cal_blocks, weights=r_pre ** 2, minlength=n_cal_blocks_total)
    deff_cal_1mb_pre = float((block_sums ** 2).sum() / max(block_sq_sums.sum(), 1e-12))

    # CAL post-Floor-1B proxy (1-Mb GC% + 1-Mb block-centered residuals) spatial ACF (40..5000 bp) & 100-kb sub-block DEFF
    block_counts = np.bincount(cal_blocks, minlength=n_cal_blocks_total)
    block_means = block_sums / np.maximum(block_counts, 1)
    r_post1b = r_pre - block_means[cal_blocks]
    cal_resid_post = np.zeros(chrom_lens[cal_chrom], dtype=np.float32)
    cal_resid_post[cal_idx] = r_post1b.astype(np.float32)
    var_r_post = float(np.var(r_post1b))
    acf_lags_post1b = {}
    for lag in (40, 100, 250, 500, 1000, 2500, 5000):
        both = cal_acc[:-lag] & cal_acc[lag:]
        n_pairs = int(both.sum())
        if n_pairs > 1000 and var_r_post > 0:
            r1 = cal_resid_post[:-lag][both]
            r2 = cal_resid_post[lag:][both]
            cov = float(np.mean(r1 * r2) - np.mean(r1) * np.mean(r2))
            acf_lags_post1b[str(lag)] = {"n_pairs": n_pairs, "acf": round(cov / var_r_post, 6)}
        else:
            acf_lags_post1b[str(lag)] = {"n_pairs": n_pairs, "acf": None}

    sub100k_blocks = cal_idx // 100_000
    n_sub = int(sub100k_blocks.max()) + 1
    sub_sums = np.bincount(sub100k_blocks, weights=r_post1b, minlength=n_sub)
    sub_sq = np.bincount(sub100k_blocks, weights=r_post1b ** 2, minlength=n_sub)
    deff_cal_100kb_post1b = float((sub_sums ** 2).sum() / max(sub_sq.sum(), 1e-12))

    # Also measure 1-Mb block DEFF using ONLY a 1-Mb GC% linear+quadratic predictor (realistic Floor 1B covariate!)
    raw_bytes_cal = np.frombuffer(seqs[cal_chrom].encode("ascii"), dtype=np.uint8)
    is_gc_cal = ((raw_bytes_cal == ord("G")) | (raw_bytes_cal == ord("C"))).astype(np.float64)
    gc_by_block = np.bincount(cal_blocks, weights=is_gc_cal[cal_idx], minlength=n_cal_blocks_total) / np.maximum(block_counts, 1)
    # Fit weighted quadratic in 1-Mb GC% on CAL
    gc_site = gc_by_block[cal_blocks]
    X_gc = np.column_stack([np.ones_like(gc_site), gc_site, gc_site ** 2])
    coef_gc, *_ = np.linalg.lstsq(X_gc, r_pre, rcond=None)
    r_post_gc1mb = r_pre - X_gc @ coef_gc
    gc_block_sums = np.bincount(cal_blocks, weights=r_post_gc1mb, minlength=n_cal_blocks_total)
    gc_block_sq = np.bincount(cal_blocks, weights=r_post_gc1mb ** 2, minlength=n_cal_blocks_total)
    deff_cal_1mb_post_gc1mb = float((gc_block_sums ** 2).sum() / max(gc_block_sq.sum(), 1e-12))

    # Pass 3: DEV-ONLY (chr22) prediction-only Fisher weight W & MDE_80% (ZERO chr22 VCF reads!)
    print("Computing DEV (chr22) prediction-only Baymer Fisher weights (ZERO chr22 VCF access)...", flush=True)
    dev_idx, dev_baymer_raw = compute_baymer_probs_for_chrom("chr22")
    dev_p_scaled = np.clip(dev_baymer_raw * scale_factor, 1e-6, 1.0 - 1e-6)
    dev_w = dev_p_scaled * (1.0 - dev_p_scaled)
    w_raw_dev = float(dev_w.sum())
    top10_w = float(np.partition(dev_w, -10)[-10:].sum())
    top10_conc = top10_w / max(w_raw_dev, 1e-12)
    w_eff_dev_pre1b = w_raw_dev / max(deff_cal_1mb_pre, 1.0)
    w_eff_dev_post_gc1mb = w_raw_dev / max(deff_cal_1mb_post_gc1mb, 1.0)
    w_eff_dev_post_block = w_raw_dev / max(deff_cal_100kb_post1b, 1.0)

    # Analytical MDE_80% (logit-scale effect beta) on DEV under BOTH pre-Floor-1B and post-Floor-1B W_eff
    mde_table = {}
    for regime, w_eff in [
        ("pre_floor1b_1mb_deff", w_eff_dev_pre1b),
        ("post_1mb_gc_deff", w_eff_dev_post_gc1mb),
        ("post_1mb_block_centered_100kb_deff", w_eff_dev_post_block),
    ]:
        mde_table[regime] = {}
        for label, M, df, p_min in [
            ("floor2_order1_L21_20flank", 20, 3, 0.25),
            ("floor3_order2_L21_190pairs", 190, 9, 0.0625),
        ]:
            alpha_eff = 1.0 - (1.0 - 0.05) ** (1.0 / M)
            crit = float(chi2.isf(alpha_eff, df))
            lam80 = solve_ncp_80(df, crit)
            mde_logit = math.sqrt(lam80 / max(w_eff * p_min, 1.0))
            mde_or = math.exp(mde_logit)
            mde_table[regime][label] = {
                "M_tests": M,
                "df": df,
                "ncp_80": round(lam80, 3),
                "mde_80_logit_beta": round(mde_logit, 4),
                "mde_80_odds_ratio": round(mde_or, 4),
            }

    result = {
        "habitat": "#2 Germline Mutation Rates (Baymer ODD.nfe_min_ac_2 Primary)",
        "dev_outcomes_inspected": False,
        "vault_outcomes_inspected": False,
        "manifests": manifest_info,
        "cal_diagnostics_chr16_only": {
            "n_accessible_bases": int(len(cal_idx)),
            "n_rare_snv_ac12_in_accessible": int(cal_y.sum()),
            "rare_snv_rate_cal": round(p_obs_cal, 6),
            "baymer_scale_factor_to_ac12": round(scale_factor, 5),
            "ll_intercept_bits": round(ll_intercept, 6),
            "ll_baymer_bits": round(ll_baymer, 6),
            "delta_ll_cal_bits_per_site": round(delta_ll_cal_bits, 6),
            "clears_cal_transfer_0_002_bits": delta_ll_cal_bits >= 0.002,
            "spatial_acf_40_to_5000bp_pre_floor1b": acf_lags,
            "spatial_acf_40_to_5000bp_post_1mb_center": acf_lags_post1b,
            "deff_1mb_block_pre_floor1b_cal": round(deff_cal_1mb_pre, 4),
            "deff_1mb_block_post_1mb_gc_cal": round(deff_cal_1mb_post_gc1mb, 4),
            "deff_100kb_subblock_post_1mb_center_cal": round(deff_cal_100kb_post1b, 4),
        },
        "dev_power_projection_chr22_pred_only": {
            "n_accessible_bases_dev": int(len(dev_idx)),
            "n_1mb_blocks_dev": manifest_info["DEV"]["n_1mb_blocks_nonempty"],
            "fisher_W_raw_pred_only": round(w_raw_dev, 1),
            "top10_conc_pred_only": round(top10_conc, 8),
            "fisher_W_eff_pre_floor1b": round(w_eff_dev_pre1b, 1),
            "fisher_W_eff_post_1mb_gc": round(w_eff_dev_post_gc1mb, 1),
            "fisher_W_eff_post_1mb_block_center": round(w_eff_dev_post_block, 1),
            "clears_W_eff_2000_post_block_center": w_eff_dev_post_block >= 2000.0,
            "clears_top10_0_15": top10_conc <= 0.15,
            "mde_80_table": mde_table,
        },
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
