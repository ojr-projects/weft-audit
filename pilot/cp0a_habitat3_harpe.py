#!/usr/bin/env python3
"""CP0a Habitat #3 (HARPE DPR Synthetic Core Promoters — GSE139635 cell rep1 & rep2):
Deterministic SHA256 split manifests with 100% EXACT Hamming <= 3 clustering (4-block pigeonhole
guarantee) + CAL-only outcome/SE/ICC/MDE_80% (Steer 19 & Steer 20).

Strict guards enforced:
1. First-line VAULT_FINAL / CAL-only exclusion guard placed STRICTLY ABOVE any score parsing (Steer 19).
2. Steer 15 DEV-outcome guard: DEV reads ONLY sequence counts, DNA input QC, and cluster structure -- NEVER RNA or score!
3. Exact Hamming <= 3 connected-component clustering guaranteed 100% by 4 disjoint pigeonhole blocks
   [0:5], [5:10], [10:15], [15:19] + vectorized 2-bit packed uint64 XOR comparison.
4. ZERO estimator or null-suite code; ZERO HARPE outcome-vs-model comparison (Steer 13).
"""
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2, ncx2

REP1_GZ = Path("/home/oliver/code/weft-audit/data/raw/harpe/GSM4144994_DPR_cell_rep1.txt.gz")
REP2_GZ = Path("/home/oliver/code/weft-audit/data/raw/harpe/GSM4144995_DPR_cell_rep2.txt.gz")
MANIFEST_DIR = Path("/home/oliver/code/weft-audit/splits/manifests/habitat3_harpe")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_habitat3_harpe.json")

MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

SALT = "weft-audit-cp0a-harpe-dpr-cell-v1"
MIN_DNA_COUNT = 50
SCORE_PSEUDOCOUNT = 1.0


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def assign_split(cluster_id: str) -> str:
    digest = hashlib.sha256(f"{SALT}:{cluster_id}".encode("utf-8")).digest()
    u = int.from_bytes(digest[:8], "big") / float(1 << 64)
    if u < 0.10:
        return "CAL"
    if u < 0.50:
        return "DEV"
    if u < 0.70:
        return "VAL_DEV"
    return "VAULT_FINAL"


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


def one_way_icc(groups: dict) -> float:
    vals_list = [np.asarray(v, dtype=float) for v in groups.values() if len(v) > 0]
    k = len(vals_list)
    N = sum(len(v) for v in vals_list)
    if k < 2 or N <= k:
        return 0.0
    grand_mean = sum(v.sum() for v in vals_list) / N
    ss_between = sum(len(v) * (v.mean() - grand_mean) ** 2 for v in vals_list)
    ss_within = sum(((v - v.mean()) ** 2).sum() for v in vals_list)
    ms_between = ss_between / (k - 1)
    ms_within = ss_within / (N - k)
    n0 = (N - sum(len(v) ** 2 for v in vals_list) / N) / (k - 1)
    denom = ms_between + (n0 - 1.0) * ms_within
    if denom <= 0:
        return 0.0
    return float(max(0.0, (ms_between - ms_within) / denom))


def cluster_19mers_exact_hamming_le3(seqs: list) -> list:
    """Cluster fixed-length 19-mers into connected components at EXACT Hamming distance <= 3.

    Mathematical guarantee: partitioning 19 positions into 4 disjoint blocks [0:5], [5:10],
    [10:15], [15:19] ensures by the pigeonhole principle that EVERY pair of 19-mers with
    Hamming distance <= 3 matches identically on at least one block (100% recall, zero missed
    pairs). Within each block bucket, 2-bit packed uint64 XOR + bit-parallel base-mismatch
    popcount identifies all pairs with Hamming distance <= 3.
    """
    n = len(seqs)
    if n == 0:
        return []

    # Vectorized 2-bit packing into uint64 (38 bits used for 19 bases)
    raw = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n, 19)
    lut = np.zeros(256, dtype=np.uint64)
    lut[ord("A")] = 0
    lut[ord("C")] = 1
    lut[ord("G")] = 2
    lut[ord("T")] = 3
    bits = lut[raw]
    shifts = np.arange(0, 38, 2, dtype=np.uint64)
    packed = np.bitwise_or.reduce(bits << shifts, axis=1)

    # Bitmasks for counting differing 2-bit base slots via XOR
    ODD_MASK = np.uint64(0x2AAAAAAAAA)  # odd bits of 19 base slots (bits 1,3,...,37)
    EVEN_MASK = np.uint64(0x1555555555)  # even bits of 19 base slots (bits 0,2,...,36)
    # 16-bit popcount lookup table for fast exact Hamming distance
    pop16 = np.array([bin(x).count("1") for x in range(65536)], dtype=np.uint8)

    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    # 4 disjoint pigeonhole blocks: exact 100% coverage of Hamming <= 3
    pigeonhole_blocks = [(0, 5), (5, 10), (10, 15), (15, 19)]
    for b_idx, (s0, s1) in enumerate(pigeonhole_blocks):
        buckets = defaultdict(list)
        for idx, sq in enumerate(seqs):
            buckets[sq[s0:s1]].append(idx)
        for members in buckets.values():
            m = len(members)
            if m <= 1:
                continue
            sub = packed[members]
            for i in range(m - 1):
                x = sub[i + 1:] ^ sub[i]
                # Collapse each 2-bit slot to 1 bit if either bit differs: ((x | (x >> 1)) & EVEN_MASK)
                diff_bits = (x | (x >> np.uint64(1))) & EVEN_MASK
                # Compress 38-bit sparse mask into three 16-bit chunks for exact popcount
                d = (
                    pop16[diff_bits & np.uint64(0xFFFF)]
                    + pop16[(diff_bits >> np.uint64(16)) & np.uint64(0xFFFF)]
                    + pop16[(diff_bits >> np.uint64(32)) & np.uint64(0xFFFF)]
                )
                hits = np.flatnonzero(d <= 3)
                if len(hits):
                    mi = members[i]
                    for h in hits:
                        union(mi, members[i + 1 + int(h)])
        print(f"  Completed pigeonhole block {b_idx + 1}/4 [{s0}:{s1}]", flush=True)

    comp_min = {}
    roots = [find(i) for i in range(n)]
    for i, r in enumerate(roots):
        sq = seqs[i]
        if r not in comp_min or sq < comp_min[r]:
            comp_min[r] = sq
    return [comp_min[r] for r in roots]


def read_dna_only_seqs(path: Path) -> set:
    """Read ONLY Sequence and DNA count (input representation QC) -- NEVER reads RNA or score."""
    valid = set()
    with gzip.open(path, "rt", encoding="utf-8") as f:
        next(f)
        for line in f:
            row = line.split()
            if len(row) == 7:
                seq = row[1].strip('"').upper()
                dna = int(row[2])
            elif len(row) == 6:
                seq = row[0].strip('"').upper()
                dna = int(row[1])
            else:
                continue
            if len(seq) == 19 and set(seq) <= {"A", "C", "G", "T"} and dna >= MIN_DNA_COUNT:
                valid.add(seq)
    return valid


def read_cal_scores_only(path: Path, cal_seqs: set) -> dict:
    """Read score strictly for CAL sequences ONLY (CAL-only guard precedes ANY score parsing!)."""
    scores = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        next(f)
        for line in f:
            row = line.split()
            if len(row) == 7:
                seq = row[1].strip('"').upper()
                # FIRST GUARD STATEMENT: exclude VAULT_FINAL, VAL_DEV, DEV BEFORE parsing score!
                if seq not in cal_seqs:
                    continue
                scores[seq] = float(row[6])
            elif len(row) == 6:
                seq = row[0].strip('"').upper()
                # FIRST GUARD STATEMENT: exclude VAULT_FINAL, VAL_DEV, DEV BEFORE parsing score!
                if seq not in cal_seqs:
                    continue
                scores[seq] = float(row[5])
    return scores


def main():
    print("Pass 1: Reading input-DNA QC sequences ONLY from rep1 & rep2 (ZERO RNA/score reads)...", flush=True)
    s1 = read_dna_only_seqs(REP1_GZ)
    s2 = read_dna_only_seqs(REP2_GZ)
    common = sorted(s1 & s2)
    print(f"  rep1 (DNA>={MIN_DNA_COUNT}): {len(s1):,}; rep2: {len(s2):,}; intersection: {len(common):,}", flush=True)

    print("Clustering 19-mers with 100% EXACT Hamming <= 3 (4-block pigeonhole)...", flush=True)
    cluster_ids = cluster_19mers_exact_hamming_le3(common)

    split_rows = {s: [] for s in ("CAL", "DEV", "VAL_DEV", "VAULT_FINAL")}
    for sq, cid in zip(common, cluster_ids):
        sp = assign_split(cid)
        if sp == "VAULT_FINAL":
            split_rows["VAULT_FINAL"].append((sq, cid))
            continue
        split_rows[sp].append((sq, cid))

    manifest_info = {}
    cal_seqs = set()
    cal_cluster_map = {}
    for sp, rows in split_rows.items():
        rows.sort(key=lambda r: r[0])
        out_p = MANIFEST_DIR / f"harpe_dpr_cell_{sp.lower()}.tsv"
        with out_p.open("w", encoding="ascii", newline="\n") as out:
            out.write("seq19\tcluster_id\n")
            for sq, cid in rows:
                out.write(f"{sq}\t{cid}\n")
        c_counts = Counter(cid for _, cid in rows)
        sizes = np.array(list(c_counts.values()), dtype=float)
        m_eff = float((sizes ** 2).sum() / sizes.sum()) if len(sizes) else 0.0
        if sp == "CAL":
            cal_seqs = {sq for sq, _ in rows}
            cal_cluster_map = {sq: cid for sq, cid in rows}
        manifest_info[sp] = {
            "path": str(out_p),
            "n_sequences": len(rows),
            "n_clusters": len(c_counts),
            "m_eff_cluster_size": round(m_eff, 3),
            "max_cluster_size": int(sizes.max()) if len(sizes) else 0,
            "sha256": sha256_file(out_p),
        }
        print(f"  {sp}: {len(rows):,} seqs in {len(c_counts):,} clusters (m_eff={m_eff:.3f})", flush=True)

    print("Pass 2: Reading CAL-ONLY outcomes (guard precedes score parsing)...", flush=True)
    sc1 = read_cal_scores_only(REP1_GZ, cal_seqs)
    sc2 = read_cal_scores_only(REP2_GZ, cal_seqs)
    cal_list = sorted(cal_seqs)
    y1 = np.array([math.log2(sc1[sq] + SCORE_PSEUDOCOUNT) for sq in cal_list], dtype=float)
    y2 = np.array([math.log2(sc2[sq] + SCORE_PSEUDOCOUNT) for sq in cal_list], dtype=float)
    y_mean = 0.5 * (y1 + y2)
    rep_se = np.abs(y1 - y2) / math.sqrt(2.0)
    rep_r = float(np.corrcoef(y1, y2)[0, 1])
    sb_ceiling = (2.0 * rep_r) / (1.0 + rep_r) if rep_r > -1.0 else 0.0

    cal_by_cluster = defaultdict(list)
    for sq, val in zip(cal_list, y_mean):
        cal_by_cluster[cal_cluster_map[sq]].append(val)
    icc_cal = one_way_icc(cal_by_cluster)

    sigma_cal = float(np.std(y_mean, ddof=1))
    n_dev = manifest_info["DEV"]["n_sequences"]
    m_eff_dev = manifest_info["DEV"]["m_eff_cluster_size"]
    deff_dev = 1.0 + max(0.0, m_eff_dev - 1.0) * icc_cal
    n_eff_dev = n_dev / deff_dev

    mde_table = {}
    for label, M, df, p_min in [
        ("floor2_order1_L19", 19, 3, 0.25),
        ("floor3_order2_L19_171pairs", 19 * 18 // 2, 9, 0.0625),
    ]:
        alpha_eff = 1.0 - (1.0 - 0.05) ** (1.0 / M)
        crit = float(chi2.isf(alpha_eff, df))
        lam80 = solve_ncp_80(df, crit)
        mde_std = math.sqrt(lam80 / max(n_eff_dev * p_min, 1.0))
        mde_table[label] = {
            "M_tests": M,
            "df": df,
            "sidak_crit_chi2": round(crit, 3),
            "ncp_80": round(lam80, 3),
            "mde_80_std_units": round(mde_std, 4),
            "mde_80_log2_units": round(sigma_cal * mde_std, 4),
            "mde_80_cell_delta_r2": round(lam80 / max(n_eff_dev, 1.0), 6),
        }

    result = {
        "habitat": "#3 Core Promoters (HARPE DPR Cell Primary — GSE139635, Exact Hamming <= 3)",
        "clustering_rule": "exact_hamming_le3_4block_pigeonhole_100pct_recall",
        "min_dna_count_qc": MIN_DNA_COUNT,
        "declared_dev_outcomes_not_read": True,
        "declared_vault_outcomes_not_read": True,
        "declared_model_predictions_not_compared": True,
        "rep1_passing_dna_qc": len(s1),
        "rep2_passing_dna_qc": len(s2),
        "intersection_total": len(common),
        "manifests": manifest_info,
        "cal_outcome_diagnostics_only": {
            "n_cal": len(y_mean),
            "transform": f"log2(score + {SCORE_PSEUDOCOUNT})",
            "rep1_vs_rep2_pearson_r_log2": round(rep_r, 5),
            "spearman_brown_noise_ceiling_r2": round(sb_ceiling, 5),
            "mean_log2_score": round(float(y_mean.mean()), 5),
            "std_log2_score": round(sigma_cal, 5),
            "median_replicate_se_log2": round(float(np.median(rep_se)), 5),
            "quantiles_log2": {
                q: round(float(np.quantile(y_mean, float(q))), 5)
                for q in ("0.01", "0.05", "0.25", "0.50", "0.75", "0.95", "0.99")
            },
            "cluster_icc_cal": round(icc_cal, 5),
        },
        "dev_power_projection": {
            "n_dev_raw": n_dev,
            "n_clusters_dev": manifest_info["DEV"]["n_clusters"],
            "m_eff_dev": m_eff_dev,
            "deff_from_cal_icc": round(deff_dev, 4),
            "n_eff_dev": round(n_eff_dev, 1),
            "clears_n_eff_2000": n_eff_dev >= 2000.0,
            "mde_80_table": mde_table,
        },
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
