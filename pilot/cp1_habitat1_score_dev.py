#!/usr/bin/env python3
"""CP1-T1 Habitat #1 (GTEx v8 4-Tissue SpliceMap) — DEV (chr3, chr5) GPU Model Scoring.

Scores Pangolin (4 matching tissue usage heads: brain, heart, liver, testis; 12 models)
and SpliceAI-10k (5 models) on all 17,103 strictly paralog-free DEV (chr3, chr5) sites
using local RTX 4070 GPU.

Strict split guards:
  - First-line parser guard excludes VAL_DEV (chr7) and VAULT_FINAL (chr9) in EVERY loop.
  - Reads ONLY splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_dev.tsv.
  - Writes data/raw/splicemap/dev_chr3_chr5_predictions.tsv.gz + results/cp1_habitat1_dev_scoring_meta.json.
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
sys.path.insert(0, str(ROOT / "data/raw/models/pangolin"))

from cp0b_score_splicemap_cal import (
    HG38_FA_GZ,
    ONEHOT_LUT,
    PANGOLIN_MODELS_DIR,
    RC_TRANS,
    SPLICEAI_DIR,
    KerasSpliceAITorch,
)
from pangolin.model import AR as PG_AR
from pangolin.model import L as PG_L
from pangolin.model import W as PG_W
from pangolin.model import Pangolin

DEV_MANIFEST = ROOT / "splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_dev.tsv"
SPLICEMAP_DIR = ROOT / "data/raw/splicemap"
OUT_PRED_GZ = SPLICEMAP_DIR / "dev_chr3_chr5_predictions.tsv.gz"
OUT_META = ROOT / "results/cp1_habitat1_dev_scoring_meta.json"
DEV_CHROMS = {"chr3", "chr5"}


def load_hg38_dev_chroms() -> dict:
    seqs = {}
    cur = None
    buf = []
    with gzip.open(HG38_FA_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                    if len(seqs) == len(DEV_CHROMS):
                        break
                name = line[1:].split()[0]
                cur = name if name in DEV_CHROMS else None
                buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
        if cur is not None and cur not in seqs:
            seqs[cur] = "".join(buf)
    return seqs


def main():
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Scoring Habitat #1 DEV (chr3, chr5) ONLY on {device}...", flush=True)

    # 1. Load DEV (chr3, chr5) manifest strictly excluding VAL_DEV (chr7) and VAULT_FINAL (chr9)
    sites = []
    junc_to_idx = {}
    with DEV_MANIFEST.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strict VAULT_FINAL (chr9) & VAL_DEV (chr7) exclusion guard
            if chrom in ("chr7", "chr9") or chrom not in DEV_CHROMS:
                continue
            idx = len(sites)
            junc_to_idx[row["junction_id"].strip()] = idx
            sites.append({
                "site_id": row["site_id"].strip(),
                "site_type": row["site_type"].strip(),
                "chr": chrom,
                "site_pos0": int(row["site_pos0"]),
                "strand": row["strand"].strip(),
                "gene_id": row["gene_id"].strip(),
                "junction_id": row["junction_id"].strip(),
            })
    print(f"Loaded {len(sites):,} DEV sites across {len({s['gene_id'] for s in sites})} genes.", flush=True)

    # 2. Load 4-tissue mean ref_psi & cross-tissue SD strictly for DEV (chr3, chr5)
    psi_lists = [[] for _ in range(len(sites))]
    for tissue in ("Brain_Cortex", "Heart_Left_Ventricle", "Liver", "Testis"):
        for mode in ("psi3", "psi5"):
            fp = SPLICEMAP_DIR / f"{tissue}_splicemap_{mode}.csv.gz"
            with gzip.open(fp, "rt", encoding="utf-8") as f:
                reader = csv.DictReader(l for l in f if not l.startswith("#"))
                for row in reader:
                    chrom = row["Chromosome"].strip()
                    # FIRST STATEMENT: strict VAULT_FINAL & VAL_DEV exclusion guard
                    if chrom in ("chr7", "chr9") or chrom not in DEV_CHROMS:
                        continue
                    idx = junc_to_idx.get(row["junctions"].strip())
                    if idx is None or float(row["median_n"]) < 10.0:
                        continue
                    expected_mode = "psi3" if sites[idx]["site_type"] == "5ss_donor" else "psi5"
                    if mode != expected_mode:
                        continue
                    psi_lists[idx].append(float(row["ref_psi"]))

    y_dev = np.array([float(np.mean(pl)) for pl in psi_lists], dtype=np.float64)
    sd_dev = np.array([float(np.std(pl, ddof=1)) if len(pl) > 1 else 0.0 for pl in psi_lists], dtype=np.float64)
    ntis_dev = np.array([len(pl) for pl in psi_lists], dtype=np.int32)
    assert all(len(pl) > 0 for pl in psi_lists), "Missing DEV ref_psi values!"

    # 3. Group DEV sites into contiguous 5-kb chunks per (chrom, strand)
    by_cs = defaultdict(list)
    for i, s in enumerate(sites):
        by_cs[(s["chr"], s["strand"])].append((s["site_pos0"], i))
    chunks = []
    for (chrom, st), lst in sorted(by_cs.items()):
        lst.sort()
        i = 0
        while i < len(lst):
            c_start = max(5000, lst[i][0] - 50)
            c_end = c_start + 5000
            members = []
            while i < len(lst) and lst[i][0] < c_end - 50:
                members.append(lst[i][1])
                i += 1
            chunks.append((chrom, st, c_start, members))
    print(f"Grouped {len(sites):,} DEV sites into {len(chunks):,} contiguous 5-kb GPU chunks.", flush=True)

    # 4. Load hg38 chr3 & chr5 and GPU models
    seqs_dev = load_hg38_dev_chroms()
    print("Loading Pangolin (12 models: 4 tissues x 3 reps) + SpliceAI-10k (5 models) on GPU...", flush=True)
    pg_models = []
    for t_idx in (0, 2, 4, 6):  # heart, liver, brain, testis usage heads
        for rep in (1, 2, 3):
            m = Pangolin(PG_L, PG_W, PG_AR).to(device).eval()
            state = torch.load(PANGOLIN_MODELS_DIR / f"final.{t_idx}.{rep}.3", map_location=device)
            m.load_state_dict(state)
            pg_models.append((t_idx, m))
    sa_models = [KerasSpliceAITorch(SPLICEAI_DIR / f"spliceai{i}.h5").to(device).eval() for i in range(1, 6)]

    # 5. Score all DEV chunks with (-1, 0, +1) boundary verification
    pg_nbhd = np.zeros((len(sites), 3), dtype=np.float32)
    sa_acc_nbhd = np.zeros((len(sites), 3), dtype=np.float32)
    sa_don_nbhd = np.zeros((len(sites), 3), dtype=np.float32)

    bs = 8
    t_inf = time.time()
    with torch.no_grad():
        for b0 in range(0, len(chunks), bs):
            batch = chunks[b0 : b0 + bs]
            X_np = np.zeros((len(batch), 4, 15000), dtype=np.float32)
            for bi, (chrom, st, c_start, _) in enumerate(batch):
                seq_c = seqs_dev[chrom]
                raw = seq_c[c_start - 5000 : c_start + 10000]
                if len(raw) < 15000:
                    raw = raw + "N" * (15000 - len(raw))
                if st == "-":
                    raw = raw.translate(RC_TRANS)[::-1]
                arr = ONEHOT_LUT[np.frombuffer(raw.encode("ascii"), dtype=np.uint8)]
                X_np[bi] = arr.T
            X_t = torch.from_numpy(X_np).to(device)

            pg_sum = torch.zeros((len(batch), 5000), device=device)
            for t_idx, m in pg_models:
                out = m(X_t)
                pg_sum += out[:, t_idx + 1, :]
            pg_mean = (pg_sum / len(pg_models)).cpu().numpy()

            sa_acc_sum = torch.zeros((len(batch), 5000), device=device)
            sa_don_sum = torch.zeros((len(batch), 5000), device=device)
            for m in sa_models:
                out = m(X_t)
                sa_acc_sum += out[:, 1, :]
                sa_don_sum += out[:, 2, :]
            sa_acc = (sa_acc_sum / len(sa_models)).cpu().numpy()
            sa_don = (sa_don_sum / len(sa_models)).cpu().numpy()

            for bi, (chrom, st, c_start, members) in enumerate(batch):
                p_arr = pg_mean[bi][::-1] if st == "-" else pg_mean[bi]
                a_arr = sa_acc[bi][::-1] if st == "-" else sa_acc[bi]
                d_arr = sa_don[bi][::-1] if st == "-" else sa_don[bi]
                for s_idx in members:
                    stype = sites[s_idx]["site_type"]
                    p0 = sites[s_idx]["site_pos0"]
                    exon_pos0 = ((p0 - 1) if st == "+" else p0) if stype == "5ss_donor" else (p0 if st == "+" else (p0 - 1))
                    rel = exon_pos0 - c_start
                    for oi, off in enumerate((-1, 0, 1)):
                        g_rel = rel + (off if st == "+" else -off)
                        if 0 <= g_rel < 5000:
                            pg_nbhd[s_idx, oi] = p_arr[g_rel]
                            sa_acc_nbhd[s_idx, oi] = a_arr[g_rel]
                            sa_don_nbhd[s_idx, oi] = d_arr[g_rel]
            if (b0 // bs) % 40 == 0:
                print(f"  Scored {min(b0 + bs, len(chunks))}/{len(chunks)} chunks ({time.time() - t_inf:.1f}s)...", flush=True)

    print(f"DEV GPU inference complete in {time.time() - t_inf:.1f}s!", flush=True)

    is_5ss = np.array([s["site_type"] == "5ss_donor" for s in sites])
    is_3ss = ~is_5ss
    is_plus = np.array([s["strand"] == "+" for s in sites])
    verify = {}
    for lbl, msk, sa_arr in [
        ("5ss_plus", is_5ss & is_plus, sa_don_nbhd),
        ("5ss_minus", is_5ss & (~is_plus), sa_don_nbhd),
        ("3ss_plus", is_3ss & is_plus, sa_acc_nbhd),
        ("3ss_minus", is_3ss & (~is_plus), sa_acc_nbhd),
    ]:
        pg_v = [round(float(pg_nbhd[msk, i].mean()), 4) for i in range(3)]
        sa_v = [round(float(sa_arr[msk, i].mean()), 4) for i in range(3)]
        verify[lbl] = {"pangolin_m1_0_p1": pg_v, "spliceai_m1_0_p1": sa_v}
        print(f"  Verify {lbl:9s}: Pangolin={pg_v} SpliceAI={sa_v}", flush=True)

    assert int(np.argmax([sa_don_nbhd[is_5ss, i].mean() for i in range(3)])) == 1
    assert int(np.argmax([sa_acc_nbhd[is_3ss, i].mean() for i in range(3)])) == 1
    pg_raw = np.where(is_5ss, pg_nbhd[:, 1], pg_nbhd[:, 1]).astype(np.float64)
    sa_raw = np.where(is_5ss, sa_don_nbhd[:, 1], sa_acc_nbhd[:, 1]).astype(np.float64)

    with gzip.open(OUT_PRED_GZ, "wt", encoding="ascii", newline="\n") as out:
        out.write("site_id\tsite_type\tchr\tsite_pos0\tstrand\tgene_id\ty_psi\tcross_tissue_sd\tn_tissues\tpangolin_raw\tspliceai_raw\n")
        for i, s in enumerate(sites):
            out.write(
                f"{s['site_id']}\t{s['site_type']}\t{s['chr']}\t{s['site_pos0']}\t{s['strand']}\t{s['gene_id']}\t"
                f"{y_dev[i]:.6f}\t{sd_dev[i]:.6f}\t{ntis_dev[i]}\t{pg_raw[i]:.6f}\t{sa_raw[i]:.6f}\n"
            )

    meta = {
        "purpose": "CP1-T1 Habitat #1 GTEx v8 SpliceMap DEV (chr3, chr5) GPU model scoring",
        "declared_dev_chr3_chr5_only": True,
        "declared_val_dev_and_vault_untouched": True,
        "n_dev_sites": len(sites),
        "n_5ss": int(is_5ss.sum()),
        "n_3ss": int(is_3ss.sum()),
        "boundary_verification": verify,
        "out_pred_gz": str(OUT_PRED_GZ),
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_META.write_text(json.dumps(meta, indent=2) + "\n")
    print(f"Wrote {OUT_PRED_GZ} & {OUT_META}", flush=True)


if __name__ == "__main__":
    main()
