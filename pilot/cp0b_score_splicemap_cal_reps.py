#!/usr/bin/env python3
"""CP0b Suite 7a Prep (STRICTLY CAL chr1 ONLY):
Score two exchangeable real deep-learning models (SpliceAI-10k replicate 1 vs replicate 2:
spliceai1.h5 vs spliceai2.h5) on GTEx v8 SpliceMap CAL (chr1) 5'ss_donor sites so Suite 7a
tests coarse 10-Mb super-block model swaps without manufacturing artificial mu^2 correlation
from comparing an unequal stronger vs weaker model pair.
"""
import csv
import gzip
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "pilot"))
from cp0b_score_splicemap_cal import (
    CAL_MANIFEST,
    ONEHOT_LUT,
    RC_TRANS,
    SPLICEAI_DIR,
    KerasSpliceAITorch,
    load_chr1_seq,
    pava_iso_fit_predict,
)

OUT_GZ = ROOT / "data/raw/splicemap/cal_chr1_spliceai_rep1_vs_rep2.tsv.gz"
SPLICEMAP_DIR = ROOT / "data/raw/splicemap"


def main():
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    chr1_seq = load_chr1_seq()
    chr1_len = len(chr1_seq)

    sites = []
    junc_to_idx = {}
    with CAL_MANIFEST.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strictly CAL chr1 ONLY
            if chrom != "chr1":
                continue
            if row["site_type"].strip() != "5ss_donor":
                continue
            idx = len(sites)
            junc_to_idx[row["junction_id"].strip()] = idx
            sites.append((row["site_id"], chrom, int(row["site_pos0"]), row["strand"].strip(), row["gene_id"].strip()))

    psi_lists = [[] for _ in range(len(sites))]
    for tissue in ("Brain_Cortex", "Heart_Left_Ventricle", "Liver", "Testis"):
        with gzip.open(SPLICEMAP_DIR / f"{tissue}_splicemap_psi3.csv.gz", "rt", encoding="utf-8") as f:
            reader = csv.DictReader(l for l in f if not l.startswith("#"))
            for row in reader:
                if row["Chromosome"].strip() != "chr1":
                    continue
                idx = junc_to_idx.get(row["junctions"].strip())
                if idx is None or float(row["median_n"]) < 10.0:
                    continue
                psi_lists[idx].append(float(row["ref_psi"]))
    y_cal = np.array([float(np.mean(pl)) for pl in psi_lists], dtype=np.float64)

    chunk_sites = defaultdict(list)
    for idx, (_, _, p0, st, _) in enumerate(sites):
        exon_p0 = (p0 - 1) if st == "+" else p0
        chunk_sites[(st, exon_p0 // 5000)].append((idx, exon_p0))
    chunks = sorted(chunk_sites.keys())

    m1 = KerasSpliceAITorch(SPLICEAI_DIR / "spliceai1.h5").to(device).eval()
    m2 = KerasSpliceAITorch(SPLICEAI_DIR / "spliceai2.h5").to(device).eval()
    p1 = np.zeros(len(sites), dtype=np.float64)
    p2 = np.zeros(len(sites), dtype=np.float64)

    bs = 16
    with torch.no_grad():
        for b0 in range(0, len(chunks), bs):
            bkeys = chunks[b0 : b0 + bs]
            arr = np.zeros((len(bkeys), 4, 15000), dtype=np.float32)
            for bi, (st, cid) in enumerate(bkeys):
                lo, hi = cid * 5000 - 5000, cid * 5000 + 10000
                sub = ("N" * max(0, -lo)) + chr1_seq[max(0, lo) : min(chr1_len, hi)] + ("N" * max(0, hi - chr1_len))
                if st == "-":
                    sub = sub.translate(RC_TRANS)[::-1]
                arr[bi] = ONEHOT_LUT[np.frombuffer(sub.encode("ascii"), dtype=np.uint8)].T
            x = torch.from_numpy(arr).to(device)
            o1 = m1(x)[:, 2, :].cpu().numpy()  # donor channel = 2
            o2 = m2(x)[:, 2, :].cpu().numpy()
            for bi, (st, cid) in enumerate(bkeys):
                c_start = cid * 5000
                a1 = o1[bi][::-1] if st == "-" else o1[bi]
                a2 = o2[bi][::-1] if st == "-" else o2[bi]
                for idx, exon_p0 in chunk_sites[(st, cid)]:
                    p1[idx] = float(a1[exon_p0 - c_start])
                    p2[idx] = float(a2[exon_p0 - c_start])

    p1_c0 = pava_iso_fit_predict(p1, y_cal)
    p2_c0 = pava_iso_fit_predict(p2, y_cal)
    rho = float(np.corrcoef(p1_c0, p2_c0)[0, 1])
    mse1 = float(np.mean((y_cal - p1_c0) ** 2))
    mse2 = float(np.mean((y_cal - p2_c0) ** 2))
    with gzip.open(OUT_GZ, "wt", encoding="ascii", newline="\n") as out:
        out.write("site_id\tchr\tsite_pos0\tstrand\tgene_id\ty_psi\trep1_cal0\trep2_cal0\n")
        for i, (sid, ch, p0, st, gid) in enumerate(sites):
            out.write(f"{sid}\t{ch}\t{p0}\t{st}\t{gid}\t{y_cal[i]:.6f}\t{p1_c0[i]:.6f}\t{p2_c0[i]:.6f}\n")
    print(f"Scored {len(sites):,} CAL 5'ss sites (spliceai1 vs spliceai2) in {time.time()-t0:.1f}s: rho={rho:.4f}, mse1={mse1:.5f}, mse2={mse2:.5f}", flush=True)


if __name__ == "__main__":
    main()
