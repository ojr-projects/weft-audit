#!/usr/bin/env python3
"""CP1-T1 Habitat #1 SANDBOX Stone's-Throw Diagnostic (DEV chr3 & chr5 ONLY; VAL_DEV chr7 & VAULT chr9 SEALED):
Tests whether Pangolin's near-zero local 41-bp Booster gain (dR2 ~ 0.000) persists when expanding
the candidate feature pool to +/-100 bp exon/intron differential context (GC diff, PPT [-25..-5],
branchpoint YUNAY [-45..-15], exonic vs intronic 3-mer ESE/ESS frequencies), AND contrasts
binary-trained SpliceAI-10k on the exact same wider feature pool.

Explicitly labelled SANDBOX diagnostic (does NOT alter the pre-registered Gate B verdict for Habitat #1!).
"""
import csv
import gzip
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

import numpy as np

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "pilot"))

from weft_audit import SequentialFloorModel, encode_seqs, nested_cv_sparse_booster, order1_design
from cp1_habitat1_audit_dev import (
    ALLOWED_CHROMS,
    CAL_MAN,
    CAL_PRED_GZ,
    DEV_MAN,
    DEV_PRED_GZ,
    RC_TRANS,
    load_hg38_chroms,
    load_umap_k50_intervals,
    load_unified_gene_blk2mb,
    precompute_1mb_regional_features,
    r2_score,
)

OUT_JSON = ROOT / "results/cp1_habitat1_sandbox_extended_diag.json"
BASES = "ACGT"
TRIMERS = [a + b + c for a in BASES for b in BASES for c in BASES]
TRIMER_IDX = {k: i for i, k in enumerate(TRIMERS)}


def extract_extended_201bp_features(w201_list: list[str], view: str) -> np.ndarray:
    """Build 140-col +/-100 bp exon/intron splicing context matrix (center index 100 = splice site):
      - 64 upstream [-100..0] 3-mer frequencies + 64 downstream [0..+100] 3-mer frequencies (128 cols)
      - 12 biological splicing structure summaries:
        upstream/downstream 50-bp & 100-bp GC%, GC_diff (exon - intron),
        upstream/downstream C+T (pyrimidine) content, PPT [-25..-5] C+T fraction,
        longest T/C run in [-30..-3], branchpoint YUNAY match count in [-45..-15],
        G-run (GGG) count in intron [+10..+80] (5'ss) or [-80..-10] (3'ss), CpG diff.
    """
    N = len(w201_list)
    feats = np.zeros((N, 140), dtype=np.float64)
    for i, s in enumerate(w201_list):
        up100 = s[:100]
        dn100 = s[101:201]
        up50 = s[50:100]
        dn50 = s[101:151]
        for j in range(len(up100) - 2):
            idx = TRIMER_IDX.get(up100[j : j + 3])
            if idx is not None:
                feats[i, idx] += 1.0 / 98.0
        for j in range(len(dn100) - 2):
            idx = TRIMER_IDX.get(dn100[j : j + 3])
            if idx is not None:
                feats[i, 64 + idx] += 1.0 / 98.0

        gc_u100 = (up100.count("G") + up100.count("C")) / 100.0
        gc_d100 = (dn100.count("G") + dn100.count("C")) / 100.0
        gc_u50 = (up50.count("G") + up50.count("C")) / 50.0
        gc_d50 = (dn50.count("G") + dn50.count("C")) / 50.0
        ct_u50 = (up50.count("C") + up50.count("T")) / 50.0
        ct_d50 = (dn50.count("C") + dn50.count("T")) / 50.0
        ppt = s[75:96]  # [-25..-5]
        ppt_ct = (ppt.count("C") + ppt.count("T")) / max(len(ppt), 1)
        # Longest pyrimidine run in [-30..-3]
        sub_p = s[70:98]
        best_r, cur_r = 0, 0
        for ch in sub_p:
            if ch in ("C", "T"):
                cur_r += 1
                if cur_r > best_r:
                    best_r = cur_r
            else:
                cur_r = 0
        # Branchpoint YUNAY ([CT]T[ACGT]A[CT]) in [-45..-15]
        bp_win = s[55:86]
        bp_cnt = sum(
            1
            for j in range(len(bp_win) - 4)
            if bp_win[j] in ("C", "T") and bp_win[j + 1] == "T" and bp_win[j + 3] == "A" and bp_win[j + 4] in ("C", "T")
        )
        # Intronic G-runs (GGG)
        intr = s[110:180] if view == "5ss_donor" else s[20:90]
        g_runs = intr.count("GGG") / 10.0
        cpg_diff = (up100.count("CG") - dn100.count("CG")) / 10.0
        feats[i, 128:140] = [
            gc_u100, gc_d100, gc_u100 - gc_d100,
            gc_u50, gc_d50, gc_u50 - gc_d50,
            ct_u50, ct_d50, ppt_ct, best_r / 20.0, bp_cnt / 5.0, g_runs + 0.0 * cpg_diff,
        ]
    return feats


def load_view_with_201bp(pred_gz: Path, allowed: set, gene_to_blk2mb: dict, seqs: dict, reg_1mb: dict, umap_iv: dict):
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
            w201 = seq_c[pos0 - 100 : pos0 + 101] if st == "+" else seq_c[pos0 - 101 : pos0 + 100].translate(RC_TRANS)[::-1]
            if len(w201) != 201:
                continue
            gid = row["gene_id"].strip()
            b1 = pos0 // 1_000_000
            gc_1m, cpg_1m = reg_1mb[chrom][b1]
            st_u, en_u = umap_iv[chrom]
            ix = int(np.searchsorted(st_u, pos0, side="right")) - 1
            um = 1.0 if (ix >= 0 and st_u[ix] <= pos0 < en_u[ix]) else 0.0
            w10k = seq_c[max(0, pos0 - 5000) : pos0 + 5000]
            gc10k = (w10k.count("G") + w10k.count("C")) / max(len(w10k), 1)
            rows_by_view[row["site_type"].strip()].append({
                "chr": chrom, "pos0": pos0, "blk2mb": gene_to_blk2mb[(chrom, gid)],
                "w41": w41, "w201": w201, "y": float(row["y_psi"]),
                "pangolin_raw": float(row["pangolin_raw"]), "spliceai_raw": float(row["spliceai_raw"]),
                "z_reg": [gc_1m, gc_1m ** 2, cpg_1m, gc10k, um],
            })
    packed = {}
    for view, rlist in rows_by_view.items():
        rlist.sort(key=lambda d: (d["chr"], d["pos0"]))
        bmap, bint = {}, np.zeros(len(rlist), dtype=np.int32)
        for i, d in enumerate(rlist):
            b = d["blk2mb"]
            if b not in bmap:
                bmap[b] = len(bmap)
            bint[i] = bmap[b]
        packed[view] = {
            "X41": encode_seqs([d["w41"] for d in rlist]),
            "Xext": extract_extended_201bp_features([d["w201"] for d in rlist], view),
            "y": np.array([d["y"] for d in rlist], dtype=np.float64),
            "pangolin_raw": np.array([d["pangolin_raw"] for d in rlist], dtype=np.float64),
            "spliceai_raw": np.array([d["spliceai_raw"] for d in rlist], dtype=np.float64),
            "z_reg": np.array([d["z_reg"] for d in rlist], dtype=np.float64),
            "blk2mb": bint,
        }
    return packed


def main():
    t0 = time.time()
    seqs = load_hg38_chroms(ALLOWED_CHROMS)
    umap_iv = load_umap_k50_intervals(ALLOWED_CHROMS)
    reg_1mb = precompute_1mb_regional_features(seqs)
    cal_g2b = load_unified_gene_blk2mb(CAL_MAN, {"chr1"})
    dev_g2b = load_unified_gene_blk2mb(DEV_MAN, {"chr3", "chr5"})
    cal_d = load_view_with_201bp(CAL_PRED_GZ, {"chr1"}, cal_g2b, seqs, reg_1mb, umap_iv)
    dev_d = load_view_with_201bp(DEV_PRED_GZ, {"chr3", "chr5"}, dev_g2b, seqs, reg_1mb, umap_iv)

    out = {"sandbox_diagnostic": "Habitat #1 +/-100bp Extended Context & SpliceAI vs Pangolin Contrast", "views": {}}
    for view in ("5ss_donor", "3ss_acceptor"):
        cv, dv = cal_d[view], dev_d[view]
        X_cand = np.hstack([order1_design(dv["X41"]), dv["Xext"]])
        v_res = {}
        for mname in ("pangolin", "spliceai"):
            m = SequentialFloorModel(family="gaussian", enable_floor0=True, enable_floor1a=True, enable_floor1b=True, enable_floor2=True)
            m.fit(cv[f"{mname}_raw"], cv["y"], cv["X41"], z_reg_cal=cv["z_reg"], blocks_cal=cv["blk2mb"])
            fl_d = m.predict_floors(dv[f"{mname}_raw"], dv["X41"], z_reg=dv["z_reg"])
            b_ext = nested_cv_sparse_booster(X_cand, dv["y"], fl_d["eta1b"], dv["blk2mb"], family="gaussian", n_folds=5, sigma2=m.sigma2_, alpha_screen=0.05)
            v_res[mname] = {
                "r2_dev_eta0": round(r2_score(dv["y"], fl_d["eta0"]), 5),
                "r2_dev_eta1b": round(r2_score(dv["y"], fl_d["eta1b"]), 5),
                "extended_201bp_booster_above_f1b": b_ext,
            }
        out["views"][view] = v_res
    out["elapsed_s"] = round(time.time() - t0, 2)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
