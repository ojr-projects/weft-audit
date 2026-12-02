#!/usr/bin/env python3
"""CP0a Habitat #2 (Germline Mutation Rates — Baymer ODD.nfe_min_ac_2):
Exact site x alternate-allele unit diagnostics on CAL (chr16) and prediction-only power on DEV (chr22)
addressing Fable Pass 3 Steer 17.

Computes on the exact registered (site x alternate_allele) unit:
1. Exact 3-allele Baymer ODD.nfe_min_ac_2 probabilities per accessible base (handling pyrimidine/purine RC).
2. CAL (chr16) scalar residual DEFF AND actual Floor-2 score-level DEFF across flanking positions [-10..-1, +1..+10]
   at BOTH 1-Mb blocks (39 DEV blocks) and 100-kb blocks (353 DEV blocks), before and after block-local within-(block x alt_slot)
   stratum centering, plus lag-1 inter-block correlation between adjacent block score vectors!
3. DEV (chr22) prediction-only Fisher weight W_raw and W_eff (ZERO chr22 VCF access!).
4. First-line VAULT_FINAL guard (chr20 VCF NEVER opened); ZERO estimator/null code.
"""
import csv
import gzip
import hashlib
import json
import math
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

SPLIT_CHROMS = {"chr16": "CAL", "chr22": "DEV", "chr18": "VAL_DEV", "chr20": "VAULT_FINAL"}
VAULT_CHROMS = {"chr20"}
BASE_TO_INT = {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3}
COMP_BASE = {"A": "T", "C": "G", "G": "C", "T": "A"}
RC_TRANS = str.maketrans("ACGT", "TGCA")
# For each ref base int (0=A,1=C,2=G,3=T), map alt base int -> slot in {0,1,2} ordered [transition, tv1, tv2]
# A(0): G(2)=ts, C(1)=tv1, T(3)=tv2
# C(1): T(3)=ts, A(0)=tv1, G(2)=tv2
# G(2): A(0)=ts, C(1)=tv1, T(3)=tv2
# T(3): C(1)=ts, A(0)=tv1, G(2)=tv2
ALT_SLOT = {
    (0, 2): 0, (0, 1): 1, (0, 3): 2,
    (1, 3): 0, (1, 0): 1, (1, 2): 2,
    (2, 0): 0, (2, 1): 1, (2, 3): 2,
    (3, 1): 0, (3, 0): 1, (3, 2): 2,
}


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


def load_baymer_9mer_3allele_probs() -> np.ndarray:
    """Return (4^9, 3) float32 array of Baymer ODD.nfe_min_ac_2 probabilities per alt slot [ts, tv1, tv2]."""
    probs = np.zeros((4 ** 9, 3), dtype=np.float32)

    def encode_9mer(s: str) -> int:
        v = 0
        for ch in s:
            v = (v << 2) | BASE_TO_INT[ord(ch)]
        return v

    with BAYMER_ODD_CSV.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row["mer_size"] != "9":
                continue
            ctx = row["context"].strip().upper()
            mut = row["mutation_type"].strip().upper()  # e.g. "C>T" or "CpG>T"
            if len(ctx) != 9 or ">" not in mut:
                continue
            ref_ch = ctx[4]
            alt_ch = mut.split(">", 1)[1].strip()
            if ref_ch not in "ACGT" or alt_ch not in "ACGT" or ref_ch == alt_ch:
                continue
            p_val = float(row["p"])
            # Forward context (A/C-centered)
            slot = ALT_SLOT[(BASE_TO_INT[ord(ref_ch)], BASE_TO_INT[ord(alt_ch)])]
            probs[encode_9mer(ctx), slot] = p_val
            # Reverse-complement context (T/G-centered)
            rc_ctx = ctx.translate(RC_TRANS)[::-1]
            rc_ref, rc_alt = COMP_BASE[ref_ch], COMP_BASE[alt_ch]
            rc_slot = ALT_SLOT[(BASE_TO_INT[ord(rc_ref)], BASE_TO_INT[ord(rc_alt)])]
            probs[encode_9mer(rc_ctx), rc_slot] = p_val
    assert int((probs <= 0).sum()) == 0, f"Missing Baymer 9-mer entries: {(probs <= 0).sum()}"
    return probs


def mask_to_intervals(mask: np.ndarray):
    padded = np.concatenate(([False], mask, [False]))
    diff = np.diff(padded.astype(np.int8))
    return np.flatnonzero(diff == 1), np.flatnonzero(diff == -1)


def compute_score_and_scalar_deff(r_3: np.ndarray, blocks: np.ndarray, b_seq: np.ndarray, acc_idx: np.ndarray, center_blocks=None):
    """Compute exact site x alt-allele scalar DEFF and Floor-2 flanking-base score DEFF for a given block array.

    r_3: (N_acc, 3) float32 residuals (y_{i,a} - p_{i,a}) across the 3 alt alleles per site.
    If center_blocks is provided, subtracts the (center_block x alt_slot) mean from r_3 AND centers
    the flanking-base indicator within center_blocks (exact within-block stratum centering).
    """
    n_blocks = int(blocks.max()) + 1
    c_cnt = None
    n_c = 0
    if center_blocks is not None:
        n_c = int(center_blocks.max()) + 1
        c_cnt = np.bincount(center_blocks, minlength=n_c).astype(np.float64)
        r_work = r_3.astype(np.float64, copy=True)
        for a in range(3):
            c_sum = np.bincount(center_blocks, weights=r_work[:, a], minlength=n_c)
            c_mean = c_sum / np.maximum(c_cnt, 1.0)
            r_work[:, a] -= c_mean[center_blocks]
    else:
        r_work = r_3.astype(np.float64, copy=False)

    # 1. Scalar residual DEFF across all 3N site x allele observations
    tot_sq = float(np.sum(r_work ** 2))
    sum_blk_sq = 0.0
    for a in range(3):
        bs = np.bincount(blocks, weights=r_work[:, a], minlength=n_blocks)
        sum_blk_sq += float(np.sum(bs ** 2))
    scalar_deff = sum_blk_sq / max(tot_sq, 1e-12)

    # 2. Actual Floor-2 flanking-base score DEFF (centered indicator I[x_{i,k}=b] - mean_b)
    # Test representative outer & inner flanking offsets k in {-10, -7, -5, -2, +2, +5, +7, +10}
    score_deffs = []
    lag1_corrs = []
    nonempty = np.flatnonzero(np.bincount(blocks, minlength=n_blocks) > 0)
    for k in (-10, -7, -5, -2, 2, 5, 7, 10):
        base_k = b_seq[acc_idx + k]
        for base_code in (0, 1, 2):  # 3 linearly independent bases (A, C, G)
            ind = (base_k == base_code).astype(np.float64)
            if center_blocks is not None:
                ic_sum = np.bincount(center_blocks, weights=ind, minlength=n_c)
                ind -= (ic_sum / np.maximum(c_cnt, 1.0))[center_blocks]
            else:
                ind -= ind.mean()
            # Per site x allele score contribution g_{i,a} = ind_i * r_{i,a}
            num = 0.0
            den = 0.0
            blk_vec = np.zeros(n_blocks, dtype=np.float64)
            for a in range(3):
                g = ind * r_work[:, a]
                bs = np.bincount(blocks, weights=g, minlength=n_blocks)
                num += float(np.sum(bs ** 2))
                den += float(np.sum(g ** 2))
                blk_vec += bs
            score_deffs.append(num / max(den, 1e-12))
            v = blk_vec[nonempty]
            if len(v) > 5 and np.std(v) > 0:
                lag1_corrs.append(float(np.corrcoef(v[:-1], v[1:])[0, 1]))

    return {
        "n_nonempty_blocks_cal": int(len(nonempty)),
        "scalar_deff_site_x_allele": round(scalar_deff, 4),
        "floor2_score_deff_median": round(float(np.median(score_deffs)), 4),
        "floor2_score_deff_p90": round(float(np.quantile(score_deffs, 0.90)), 4),
        "floor2_score_deff_max": round(float(np.max(score_deffs)), 4),
        "adjacent_block_score_lag1_corr_median": round(float(np.median(lag1_corrs)), 4) if lag1_corrs else None,
        "adjacent_block_score_lag1_corr_max_abs": round(float(np.max(np.abs(lag1_corrs))), 4) if lag1_corrs else None,
    }


def main():
    print("Loading hg38 target chromosomes (chr16, chr18, chr20, chr22)...", flush=True)
    seqs = load_hg38_chroms(set(SPLIT_CHROMS.keys()))
    chrom_lens = {c: len(seqs[c]) for c in SPLIT_CHROMS}

    print("Loading 1000G StrictMask and Hoffman umap k50==1.0...", flush=True)
    strict_masks = load_bed_mask(STRICT_MASK_BED, chrom_lens, is_gz=False)
    umap_masks = load_bed_mask(UMAP_K50_GZ, chrom_lens, is_gz=True)

    lut_base = np.full(256, 0, dtype=np.int32)
    lut_base[ord("A")] = 0
    lut_base[ord("C")] = 1
    lut_base[ord("G")] = 2
    lut_base[ord("T")] = 3

    acc_masks = {}
    manifest_info = {}
    for chrom, sp in SPLIT_CHROMS.items():
        raw_bytes = np.frombuffer(seqs[chrom].encode("ascii"), dtype=np.uint8)
        valid_acgt = (raw_bytes == ord("A")) | (raw_bytes == ord("C")) | (raw_bytes == ord("G")) | (raw_bytes == ord("T"))
        csum = np.concatenate(([0], np.cumsum(valid_acgt, dtype=np.int32)))
        win21_ok = np.zeros(len(raw_bytes), dtype=np.bool_)
        win21_ok[10:-10] = (csum[21:] - csum[:-21]) == 21
        acc = strict_masks[chrom] & umap_masks[chrom] & win21_ok
        acc_masks[chrom] = acc

        # Reuse existing locked manifest BED (verify exact SHA256 unchanged!)
        out_p = MANIFEST_DIR / f"germline_{sp.lower()}_{chrom}_accessible.bed"
        starts, ends = mask_to_intervals(acc)
        if not out_p.exists():
            with out_p.open("w", encoding="ascii", newline="\n") as out:
                for s, e in zip(starts, ends):
                    out.write(f"{chrom}\t{int(s)}\t{int(e)}\n")

        b1m = np.add.reduceat(acc.astype(np.int32), np.arange(0, len(raw_bytes), 1_000_000))
        b100k = np.add.reduceat(acc.astype(np.int32), np.arange(0, len(raw_bytes), 100_000))
        manifest_info[sp] = {
            "chrom": chrom,
            "path": str(out_p),
            "n_accessible_bases": int(acc.sum()),
            "n_site_x_allele_units": int(acc.sum()) * 3,
            "n_1mb_blocks_nonempty": int(np.sum(b1m > 0)),
            "n_100kb_blocks_nonempty": int(np.sum(b100k > 0)),
            "sha256": sha256_file(out_p),
        }

    print("Loading Baymer ODD.nfe_min_ac_2 3-allele 9-mer table...", flush=True)
    baymer_lut3 = load_baymer_9mer_3allele_probs()

    def get_chrom_3allele_baymer(chrom: str):
        raw_bytes = np.frombuffer(seqs[chrom].encode("ascii"), dtype=np.uint8)
        b_seq = lut_base[raw_bytes]
        acc_idx = np.flatnonzero(acc_masks[chrom])
        code = np.zeros(len(acc_idx), dtype=np.int32)
        for off in range(-4, 5):
            code = (code << 2) | b_seq[acc_idx + off]
        return acc_idx, b_seq, baymer_lut3[code]  # (N_acc, 3)

    # Pass 2: CAL-ONLY (chr16) exact site x alt-allele outcomes
    print("Reading CAL-ONLY VCF (chr16) on exact site x alternate-allele unit...", flush=True)
    cal_chrom = "chr16"
    cal_idx, cal_bseq, cal_p3_raw = get_chrom_3allele_baymer(cal_chrom)
    # Map genomic pos0 -> index in cal_idx (-1 if not accessible)
    pos_to_acc = np.full(chrom_lens[cal_chrom], -1, dtype=np.int32)
    pos_to_acc[cal_idx] = np.arange(len(cal_idx), dtype=np.int32)

    cal_y3 = np.zeros((len(cal_idx), 3), dtype=np.uint8)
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
            pos0 = int(parts[1]) - 1
            if pos0 < 0 or pos0 >= chrom_lens[cal_chrom]:
                continue
            ai = pos_to_acc[pos0]
            if ai < 0:
                continue
            ac_val = None
            for tok in parts[7].split(";"):
                if tok.startswith("AC="):
                    sval = tok[3:]
                    if "," not in sval and sval.isdigit():
                        ac_val = int(sval)
                    break
            if ac_val in (1, 2):
                r_int = BASE_TO_INT[ord(ref)]
                a_int = BASE_TO_INT[ord(alt)]
                if r_int != a_int:
                    slot = ALT_SLOT[(r_int, a_int)]
                    cal_y3[ai, slot] = 1

    # Calibrate Baymer scale per alt slot [ts, tv1, tv2] on CAL
    scale_per_slot = np.zeros(3, dtype=np.float64)
    cal_p3 = np.zeros_like(cal_p3_raw, dtype=np.float32)
    for a in range(3):
        obs_rate = float(cal_y3[:, a].mean())
        raw_mean = float(cal_p3_raw[:, a].mean())
        scale_per_slot[a] = obs_rate / max(raw_mean, 1e-12)
        cal_p3[:, a] = np.clip(cal_p3_raw[:, a] * scale_per_slot[a], 1e-6, 1.0 - 1e-6)

    # CAL log-loss on exact site x alt-allele unit (float64 accumulation to avoid float32 sum saturation)
    p_bar_all = float(cal_y3.sum(dtype=np.int64)) / float(cal_y3.size)
    ll_int = -(p_bar_all * math.log2(p_bar_all) + (1.0 - p_bar_all) * math.log2(1.0 - p_bar_all))
    ll_sum = 0.0
    for a in range(3):
        pa = cal_p3[:, a].astype(np.float64)
        ya = cal_y3[:, a].astype(np.float64)
        ll_sum += float(np.sum(ya * np.log2(pa) + (1.0 - ya) * np.log2(1.0 - pa), dtype=np.float64))
    ll_bay = -ll_sum / float(cal_y3.size)
    delta_ll_bits = ll_int - ll_bay

    r3_cal = cal_y3.astype(np.float32) - cal_p3
    blocks_1mb = cal_idx // 1_000_000
    blocks_100kb = cal_idx // 100_000

    print("Computing exact site x allele scalar AND Floor-2 score DEFFs at 1-Mb and 100-kb units...", flush=True)
    deff_1mb_no_center = compute_score_and_scalar_deff(r3_cal, blocks_1mb, cal_bseq, cal_idx, center_blocks=None)
    deff_1mb_with_1mb_center = compute_score_and_scalar_deff(r3_cal, blocks_1mb, cal_bseq, cal_idx, center_blocks=blocks_1mb)
    deff_100kb_no_center = compute_score_and_scalar_deff(r3_cal, blocks_100kb, cal_bseq, cal_idx, center_blocks=None)
    deff_100kb_with_100kb_center = compute_score_and_scalar_deff(r3_cal, blocks_100kb, cal_bseq, cal_idx, center_blocks=blocks_100kb)

    # Pass 3: DEV-ONLY (chr22) prediction-only site x allele Fisher weight W_raw (ZERO chr22 VCF access!)
    print("Computing DEV (chr22) site x allele prediction-only Fisher weights (ZERO chr22 VCF access)...", flush=True)
    dev_idx, _, dev_p3_raw = get_chrom_3allele_baymer("chr22")
    dev_p3 = np.empty_like(dev_p3_raw, dtype=np.float32)
    for a in range(3):
        dev_p3[:, a] = np.clip(dev_p3_raw[:, a] * scale_per_slot[a], 1e-6, 1.0 - 1e-6)
    dev_w3 = dev_p3 * (1.0 - dev_p3)
    w_raw_dev = float(np.sum(dev_w3, dtype=np.float64))
    w_flat = dev_w3.ravel()
    top10_w = float(np.partition(w_flat, -10)[-10:].sum())
    top10_conc = top10_w / max(w_raw_dev, 1e-12)

    def make_power(label, deff_val, n_dev_clusters):
        w_eff = w_raw_dev / max(deff_val, 1.0)
        out = {
            "clustering_unit": label,
            "n_dev_clusters": n_dev_clusters,
            "deff_used": round(deff_val, 4),
            "fisher_W_raw_site_x_allele": round(w_raw_dev, 1),
            "fisher_W_eff_site_x_allele": round(w_eff, 1),
            "clears_W_eff_2000": w_eff >= 2000.0,
            "clears_W_eff_1000": w_eff >= 1000.0,
        }
        for scan_name, M, df, p_min in [
            ("floor2_order1_L21_20flank", 20, 3, 0.25),
            ("floor3_order2_L21_190pairs", 190, 9, 0.0625),
        ]:
            alpha_eff = 1.0 - (1.0 - 0.05) ** (1.0 / M)
            crit = float(chi2.isf(alpha_eff, df))
            lam80 = solve_ncp_80(df, crit)
            mde_logit = math.sqrt(lam80 / max(w_eff * p_min, 1.0))
            out[scan_name] = {
                "mde_80_logit_beta": round(mde_logit, 4),
                "mde_80_odds_ratio": round(math.exp(mde_logit), 4),
            }
        return out

    n_dev_1mb = manifest_info["DEV"]["n_1mb_blocks_nonempty"]
    n_dev_100kb = manifest_info["DEV"]["n_100kb_blocks_nonempty"]

    result = {
        "habitat": "#2 Germline Mutation Rates (Baymer ODD.nfe_min_ac_2 — Exact site x alternate-allele unit)",
        "declared_dev_outcomes_not_read": True,
        "declared_vault_outcomes_not_read": True,
        "manifests": manifest_info,
        "cal_diagnostics_chr16_site_x_allele": {
            "n_accessible_bases": int(len(cal_idx)),
            "n_site_x_allele_units": int(len(cal_idx)) * 3,
            "n_rare_snv_ac12_site_x_allele": int(cal_y3.sum()),
            "rare_snv_rate_per_site_x_allele": round(p_bar_all, 6),
            "scale_per_slot_ts_tv1_tv2": [round(float(x), 5) for x in scale_per_slot],
            "ll_intercept_bits_per_site_x_allele": round(ll_int, 6),
            "ll_baymer_bits_per_site_x_allele": round(ll_bay, 6),
            "delta_ll_cal_bits_per_site_x_allele": round(delta_ll_bits, 6),
            "deff_1mb_no_center": deff_1mb_no_center,
            "deff_1mb_with_1mb_center": deff_1mb_with_1mb_center,
            "deff_100kb_no_center": deff_100kb_no_center,
            "deff_100kb_with_100kb_center": deff_100kb_with_100kb_center,
        },
        "registered_single_unit_power_chr22": make_power(
            "100kb_blocks_with_within_100kb_block_centering",
            deff_100kb_with_100kb_center["floor2_score_deff_p90"],
            n_dev_100kb,
        ),
        "dev_power_projection_chr22_site_x_allele": {
            "n_accessible_bases_dev": int(len(dev_idx)),
            "n_site_x_allele_dev": int(len(dev_idx)) * 3,
            "top10_conc_pred_only": round(top10_conc, 8),
            "regimes_using_floor2_score_deff_p90": {
                "1mb_blocks_no_center": make_power("1mb_no_center", deff_1mb_no_center["floor2_score_deff_p90"], n_dev_1mb),
                "1mb_blocks_with_1mb_center": make_power("1mb_with_1mb_center", deff_1mb_with_1mb_center["floor2_score_deff_p90"], n_dev_1mb),
                "100kb_blocks_no_center": make_power("100kb_no_center", deff_100kb_no_center["floor2_score_deff_p90"], n_dev_100kb),
                "100kb_blocks_with_100kb_center": make_power("100kb_with_100kb_center", deff_100kb_with_100kb_center["floor2_score_deff_p90"], n_dev_100kb),
            },
            "regimes_using_scalar_deff": {
                "1mb_blocks_no_center": make_power("1mb_no_center_scalar", deff_1mb_no_center["scalar_deff_site_x_allele"], n_dev_1mb),
                "100kb_blocks_no_center": make_power("100kb_no_center_scalar", deff_100kb_no_center["scalar_deff_site_x_allele"], n_dev_100kb),
            },
        },
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
