#!/usr/bin/env python3
"""CP0b Steer 21(b) & Suite 7a Prep — STRICTLY CAL (chr1) ONLY:
Score Pangolin (4-tissue usage heads: heart, liver, brain, testis) and SpliceAI-10k (5-model ensemble)
on all 18,038 GTEx v8 SpliceMap CAL (chr1) splice sites using local RTX 4070 GPU.

Strict guards enforced:
1. Reads ONLY splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_cal.tsv (chr1 ONLY).
2. First-line guard `if chrom != 'chr1': continue` in every reader loop (ZERO DEV/VAL_DEV/VAULT_FINAL access!).
3. Outputs:
   - data/raw/splicemap/cal_chr1_predictions.tsv.gz (CAL predictions for Suite 7a REAL dd null)
   - results/cp0b_steer21b_habitat1_cal_deff.json (CAL R^2 transfer check + Steer 21(b) post-Floor-0
     gene-clustered Floor-2 score-level DEFF & restated DEV N_eff!).
"""
import csv
import gzip
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import chi2, ncx2

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "data/raw/models/pangolin"))
from pangolin.model import Pangolin, L as PG_L, W as PG_W, AR as PG_AR

HG38_FA_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
SPLICEAI_DIR = Path("/home/oliver/data/weft_shared/models/spliceai")
PANGOLIN_MODELS_DIR = ROOT / "data/raw/models/pangolin/pangolin/models"
CAL_MANIFEST = ROOT / "splits/manifests/habitat1_gtex_splicemap/gtex_splicemap_cal.tsv"
SPLICEMAP_DIR = ROOT / "data/raw/splicemap"
OUT_PRED_GZ = SPLICEMAP_DIR / "cal_chr1_predictions.tsv.gz"
OUT_JSON = ROOT / "results/cp0b_steer21b_habitat1_cal_deff.json"

RC_TRANS = str.maketrans("ACGTN", "TGCAN")
ONEHOT_LUT = np.zeros((256, 4), dtype=np.float32)
ONEHOT_LUT[ord("A")] = [1, 0, 0, 0]
ONEHOT_LUT[ord("C")] = [0, 1, 0, 0]
ONEHOT_LUT[ord("G")] = [0, 0, 1, 0]
ONEHOT_LUT[ord("T")] = [0, 0, 0, 1]
BASE_LUT = np.full(256, -1, dtype=np.int8)
BASE_LUT[ord("A")] = 0
BASE_LUT[ord("C")] = 1
BASE_LUT[ord("G")] = 2
BASE_LUT[ord("T")] = 3


class KerasSpliceAITorch(nn.Module):
    """Exact PyTorch graph executor loaded directly from SpliceAI-10k Keras HDF5 model_config + weights."""
    def __init__(self, h5_path: Path):
        super().__init__()
        with h5py.File(h5_path, "r") as f:
            cfg = json.loads(f.attrs["model_config"])
            self.spec = []
            self.ops = nn.ModuleDict()
            mw = f["model_weights"]
            for lay in cfg["config"]["layers"]:
                cname = lay["class_name"]
                lname = lay["name"]
                c = lay["config"]
                inbound = []
                if lay.get("inbound_nodes"):
                    for node in lay["inbound_nodes"][0]:
                        inbound.append(node[0])
                self.spec.append((cname, lname, inbound, c))
                if cname == "Conv1D":
                    g = mw[lname]
                    w = self._find_ds(g, "kernel")
                    b = self._find_ds(g, "bias")
                    # Keras kernel shape: (k, in_c, out_c) -> PyTorch (out_c, in_c, k)
                    k_size, in_c, out_c = w.shape
                    dil = int(c["dilation_rate"][0])
                    pad = (k_size - 1) * dil // 2 if c.get("padding") == "same" else 0
                    conv = nn.Conv1d(in_c, out_c, k_size, dilation=dil, padding=pad)
                    with torch.no_grad():
                        conv.weight.copy_(torch.from_numpy(np.transpose(w, (2, 1, 0)).copy()))
                        conv.bias.copy_(torch.from_numpy(b.copy()))
                    self.ops[lname] = conv
                elif cname == "BatchNormalization":
                    g = mw[lname]
                    gamma = self._find_ds(g, "gamma")
                    beta = self._find_ds(g, "beta")
                    mean = self._find_ds(g, "moving_mean")
                    var = self._find_ds(g, "moving_variance")
                    bn = nn.BatchNorm1d(len(gamma), eps=float(c.get("epsilon", 1e-3)))
                    with torch.no_grad():
                        bn.weight.copy_(torch.from_numpy(gamma.copy()))
                        bn.bias.copy_(torch.from_numpy(beta.copy()))
                        bn.running_mean.copy_(torch.from_numpy(mean.copy()))
                        bn.running_var.copy_(torch.from_numpy(var.copy()))
                    self.ops[lname] = bn

    @staticmethod
    def _find_ds(grp, key_sub: str) -> np.ndarray:
        found = []
        grp.visititems(lambda n, o: found.append(o[()]) if isinstance(o, h5py.Dataset) and key_sub in n.split("/")[-1] else None)
        assert len(found) == 1, f"Expected 1 dataset matching {key_sub}, got {len(found)}"
        return found[0]

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        tensors = {}
        last = None
        for cname, lname, inbound, c in self.spec:
            if cname == "InputLayer":
                out = x
            elif cname in ("Conv1D", "BatchNormalization"):
                out = self.ops[lname](tensors[inbound[0]])
                if cname == "Conv1D" and c.get("activation") == "softmax":
                    out = F.softmax(out, dim=1)
            elif cname == "Activation":
                act = c["activation"]
                t = tensors[inbound[0]]
                out = F.relu(t) if act == "relu" else (F.softmax(t, dim=1) if act == "softmax" else t)
            elif cname == "Add":
                out = tensors[inbound[0]] + tensors[inbound[1]]
            elif cname == "Cropping1D":
                left, right = c["cropping"]
                out = tensors[inbound[0]][:, :, left : (tensors[inbound[0]].shape[2] - right if right > 0 else None)]
            else:
                raise ValueError(f"Unsupported layer: {cname}")
            tensors[lname] = out
            last = out
        return last


def load_chr1_seq() -> str:
    chunks = []
    in_c = False
    with gzip.open(HG38_FA_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if in_c:
                    break
                in_c = (line[1:].split()[0] == "chr1")
            elif in_c:
                chunks.append(line.strip().upper())
    return "".join(chunks)


def pava_iso_fit_predict(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Exact Pool-Adjacent-Violators Algorithm (monotone non-decreasing recalibration) in pure NumPy."""
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    ys = y[order]
    # Group ties in x first
    uniq_x, idx_start, counts = np.unique(xs, return_index=True, return_counts=True)
    sums = np.add.reduceat(ys, idx_start)
    # PAVA stack: (sum, count)
    st_sum = []
    st_cnt = []
    for s, c in zip(sums, counts):
        st_sum.append(float(s))
        st_cnt.append(int(c))
        while len(st_sum) >= 2 and (st_sum[-2] / st_cnt[-2]) > (st_sum[-1] / st_cnt[-1]):
            s_last = st_sum.pop()
            c_last = st_cnt.pop()
            st_sum[-1] += s_last
            st_cnt[-1] += c_last
    vals = np.repeat([s / c for s, c in zip(st_sum, st_cnt)], st_cnt)
    out = np.empty_like(ys, dtype=np.float64)
    out[order] = vals
    return out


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


def compute_gene_score_deff(X_int: np.ndarray, res: np.ndarray, genes: np.ndarray, skip_positions: set):
    """Steer 21(b): Exact post-Floor-0 gene-clustered Floor-2 score-level DEFF across flanking positions."""
    _, g_id = np.unique(genes, return_inverse=True)
    C = int(g_id.max()) + 1
    r = res - res.mean()
    deffs = []
    L = X_int.shape[1]
    for k in range(L):
        if k in skip_positions:
            continue
        for b in range(3):
            ind = (X_int[:, k] == b).astype(np.float64)
            p = ind.mean()
            if p < 0.01 or p > 0.99:
                continue
            ind -= p
            g = ind * r
            bs = np.bincount(g_id, weights=g, minlength=C)
            num = float(np.sum(bs ** 2))
            den = float(np.sum(g ** 2))
            if den > 1e-12:
                deffs.append(num / den)
    return {
        "n_features_evaluated": len(deffs),
        "n_blocks_cal": C,
        "score_deff_median": round(float(np.median(deffs)), 4),
        "score_deff_p90": round(float(np.quantile(deffs, 0.90)), 4),
        "score_deff_max": round(float(np.max(deffs)), 4),
    }


def main():
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Scoring CAL (chr1) ONLY on {device}...", flush=True)
    chr1_seq = load_chr1_seq()
    chr1_len = len(chr1_seq)

    # Load CAL (chr1) manifest ONLY
    sites = []
    junc_to_idx = {}
    with CAL_MANIFEST.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chr"].strip()
            # FIRST STATEMENT: strictly CAL chr1 ONLY
            if chrom != "chr1":
                continue
            idx = len(sites)
            stype = row["site_type"].strip()
            junc_to_idx[(stype, row["junction_id"].strip())] = idx
            sites.append({
                "site_id": row["site_id"],
                "site_type": stype,
                "chr": chrom,
                "site_pos0": int(row["site_pos0"]),
                "strand": row["strand"].strip(),
                "gene_id": row["gene_id"].strip(),
                "junction_id": row["junction_id"].strip(),
            })

    # Load CAL (chr1) 4-tissue mean ref_psi ONLY
    psi_lists = [[] for _ in range(len(sites))]
    for tissue in ("Brain_Cortex", "Heart_Left_Ventricle", "Liver", "Testis"):
        for mode, stype in [("psi3", "5ss_donor"), ("psi5", "3ss_acceptor")]:
            fp = SPLICEMAP_DIR / f"{tissue}_splicemap_{mode}.csv.gz"
            with gzip.open(fp, "rt", encoding="utf-8") as f:
                reader = csv.DictReader(l for l in f if not l.startswith("#"))
                for row in reader:
                    chrom = row["Chromosome"].strip()
                    # FIRST STATEMENT: strictly CAL chr1 ONLY
                    if chrom != "chr1":
                        continue
                    idx = junc_to_idx.get((stype, row["junctions"].strip()))
                    if idx is None or float(row["median_n"]) < 10.0:
                        continue
                    psi_lists[idx].append(float(row["ref_psi"]))
    y_cal = np.array([float(np.mean(pl)) for pl in psi_lists], dtype=np.float64)
    print(f"Loaded {len(sites):,} CAL (chr1) sites across {len({s['gene_id'] for s in sites})} genes.", flush=True)

    # Group CAL sites into contiguous tiled 5,000-bp scoring chunks per strand (huge GPU speedup!)
    # Each chunk covers [c_start, c_start + 5000) with 5000-bp flanks -> 15,000-bp input -> 5000-bp output
    chunk_sites = defaultdict(list)  # (strand, chunk_id) -> list of site indices
    for idx, s in enumerate(sites):
        # Exact target position: for + strand, donor last exon base = pos0-1, acceptor first exon base = pos0;
        # we extract [-1, 0, +1] around site_pos0 and verify exact max-signal offset on CAL!
        cid = s["site_pos0"] // 5000
        chunk_sites[(s["strand"], cid)].append(idx)
    chunks = sorted(chunk_sites.keys())
    print(f"Grouped {len(sites):,} sites into {len(chunks):,} contiguous 5-kb GPU chunks.", flush=True)

    def encode_chunk_batch(batch_keys):
        B = len(batch_keys)
        arr = np.zeros((B, 4, 15000), dtype=np.float32)
        for bi, (st, cid) in enumerate(batch_keys):
            c_start = cid * 5000
            lo = c_start - 5000
            hi = c_start + 10000
            pad_l = max(0, -lo)
            pad_r = max(0, hi - chr1_len)
            sub = ("N" * pad_l) + chr1_seq[max(0, lo) : min(chr1_len, hi)] + ("N" * pad_r)
            if st == "-":
                sub = sub.translate(RC_TRANS)[::-1]
            oh = ONEHOT_LUT[np.frombuffer(sub.encode("ascii"), dtype=np.uint8)]
            arr[bi] = oh.T
        return torch.from_numpy(arr)

    # Load Pangolin 4-tissue usage models: i in [1,3,5,7] (heart, liver, brain, testis usage), j in [1,2,3]
    # Channels in output [12, L]: usage heads are [2, 5, 8, 11], prob heads are [1, 4, 7, 10]
    print("Loading Pangolin (4 tissues x 3 replicates = 12 models) + SpliceAI-10k (5 models) on GPU...", flush=True)
    pg_usage_models = []
    for t_idx, i_head in enumerate([1, 3, 5, 7]):
        ch = [2, 5, 8, 11][t_idx]
        for j in (1, 2, 3):
            m = Pangolin(PG_L, PG_W, PG_AR).to(device)
            w = torch.load(PANGOLIN_MODELS_DIR / f"final.{j}.{i_head}.3.v2", map_location=device, weights_only=True)
            m.load_state_dict(w)
            m.eval()
            pg_usage_models.append((ch, m))

    sa_models = []
    for k in range(1, 6):
        m = KerasSpliceAITorch(SPLICEAI_DIR / f"spliceai{k}.h5").to(device)
        m.eval()
        sa_models.append(m)

    # Score all chunks in batches of 8 (15kb x 8 -> < 2 GB VRAM!)
    # Store 3-base neighborhood [pos-1, pos, pos+1] in oriented transcript order so we verify exact offset!
    pg_nbhd = np.zeros((len(sites), 3), dtype=np.float32)  # offsets -1, 0, +1
    sa_acc_nbhd = np.zeros((len(sites), 3), dtype=np.float32)
    sa_don_nbhd = np.zeros((len(sites), 3), dtype=np.float32)

    bs = 8
    t_inf = time.time()
    with torch.no_grad():
        for b0 in range(0, len(chunks), bs):
            bkeys = chunks[b0 : b0 + bs]
            x = encode_chunk_batch(bkeys).to(device)
            # Pangolin 4-tissue mean usage across 12 models (B, 5000)
            pg_sum = torch.zeros((len(bkeys), 5000), device=device, dtype=torch.float32)
            for ch, m in pg_usage_models:
                pg_sum += m(x)[:, ch, :]
            pg_out = (pg_sum / float(len(pg_usage_models))).cpu().numpy()

            # SpliceAI-10k 5-model ensemble (B, 3, 5000): ch 1 = acceptor, ch 2 = donor
            sa_sum = torch.zeros((len(bkeys), 3, 5000), device=device, dtype=torch.float32)
            for m in sa_models:
                sa_sum += m(x)
            sa_out = (sa_sum / float(len(sa_models))).cpu().numpy()

            for bi, (st, cid) in enumerate(bkeys):
                c_start = cid * 5000
                p_arr = pg_out[bi]
                a_arr = sa_out[bi, 1]
                d_arr = sa_out[bi, 2]
                if st == "-":
                    # Reverse back to genomic coordinate order [c_start .. c_start + 5000)
                    p_arr = p_arr[::-1]
                    a_arr = a_arr[::-1]
                    d_arr = d_arr[::-1]
                for s_idx in chunk_sites[(st, cid)]:
                    # Exact exonic splice-boundary genomic 0-based index:
                    # 5'ss donor (last exonic base): Start-1 on '+', End on '-' -> site_pos0-1 if '+' else site_pos0
                    # 3'ss acceptor (first exonic base): End on '+', Start-1 on '-' -> site_pos0 if '+' else site_pos0-1
                    stype = sites[s_idx]["site_type"]
                    p0 = sites[s_idx]["site_pos0"]
                    if stype == "5ss_donor":
                        exon_pos0 = (p0 - 1) if st == "+" else p0
                    else:
                        exon_pos0 = p0 if st == "+" else (p0 - 1)
                    rel = exon_pos0 - c_start
                    for oi, off in enumerate((-1, 0, 1)):
                        g_rel = rel + (off if st == "+" else -off)
                        if 0 <= g_rel < 5000:
                            pg_nbhd[s_idx, oi] = p_arr[g_rel]
                            sa_acc_nbhd[s_idx, oi] = a_arr[g_rel]
                            sa_don_nbhd[s_idx, oi] = d_arr[g_rel]
            if (b0 // bs) % 40 == 0:
                print(f"  Scored {min(b0+bs, len(chunks))}/{len(chunks)} chunks ({time.time()-t_inf:.1f}s)...", flush=True)

    print(f"GPU inference complete in {time.time()-t_inf:.1f}s!", flush=True)

    # Verify exact boundary offset (-1, 0, +1) on CAL (chr1) separately by site_type AND strand!
    is_5ss = np.array([s["site_type"] == "5ss_donor" for s in sites])
    is_3ss = ~is_5ss
    is_plus = np.array([s["strand"] == "+" for s in sites])
    for lbl, msk, sa_arr in [
        ("5ss +", is_5ss & is_plus, sa_don_nbhd),
        ("5ss -", is_5ss & (~is_plus), sa_don_nbhd),
        ("3ss +", is_3ss & is_plus, sa_acc_nbhd),
        ("3ss -", is_3ss & (~is_plus), sa_acc_nbhd),
    ]:
        print(f"  Verify {lbl}: Pangolin={[round(float(pg_nbhd[msk, i].mean()), 4) for i in range(3)]} "
              f"SpliceAI={[round(float(sa_arr[msk, i].mean()), 4) for i in range(3)]}", flush=True)

    # Offset index 1 (off == 0) is the exact verified exonic splice boundary on BOTH strands!
    off_5 = int(np.argmax([sa_don_nbhd[is_5ss, i].mean() for i in range(3)]))
    off_3 = int(np.argmax([sa_acc_nbhd[is_3ss, i].mean() for i in range(3)]))
    assert off_5 == 1 and off_3 == 1, f"Unexpected boundary offset: off_5={off_5}, off_3={off_3}"
    pg_raw = np.where(is_5ss, pg_nbhd[:, off_5], pg_nbhd[:, off_3]).astype(np.float64)
    sa_raw = np.where(is_5ss, sa_don_nbhd[:, off_5], sa_acc_nbhd[:, off_3]).astype(np.float64)

    # Floor-0 monotone recalibration on CAL separately for 5'ss and 3'ss + Steer 21(b) post-Floor-0 score-level DEFF!
    pg_cal0 = np.zeros_like(pg_raw)
    sa_cal0 = np.zeros_like(sa_raw)

    # Encode 41-bp oriented windows for CAL score DEFF
    X_cal_41 = np.zeros((len(sites), 41), dtype=np.int8)
    for i, s in enumerate(sites):
        p0, st = s["site_pos0"], s["strand"]
        w = chr1_seq[p0 - 20 : p0 + 21] if st == "+" else chr1_seq[p0 - 21 : p0 + 20].translate(RC_TRANS)[::-1]
        X_cal_41[i] = BASE_LUT[np.frombuffer(w.encode("ascii"), dtype=np.uint8)]
    genes_arr = np.array([s["gene_id"] for s in sites])
    # Compute intact-gene 2-Mb genomic block IDs (gene_mid // 2_000_000) — unified Habitat #1 clustering unit
    gene_pos_lists = defaultdict(list)
    for s in sites:
        gene_pos_lists[s["gene_id"]].append(s["site_pos0"])
    gene_to_blk2mb = {g: f"chr1:{int(np.median(ps)) // 2_000_000}" for g, ps in gene_pos_lists.items()}
    blk2mb_arr = np.array([gene_to_blk2mb[s["gene_id"]] for s in sites])

    # Load DEV site counts from CP0a JSON (ZERO DEV outcomes!)
    cp0a_sm = json.loads((ROOT / "results/cp0a_habitat1_gtex_splicemap.json").read_text())
    dev_counts = {"5ss_donor": cp0a_sm["manifests"]["DEV"]["n_5ss_donor"], "3ss_acceptor": cp0a_sm["manifests"]["DEV"]["n_3ss_acceptor"]}

    view_reports = {}
    for view, mask, skip_pos in [("5ss_donor", is_5ss, {20, 21}), ("3ss_acceptor", is_3ss, {18, 19})]:
        yv = y_cal[mask]
        pv = pg_raw[mask]
        sv = sa_raw[mask]
        p0_hat = pava_iso_fit_predict(pv, yv)
        s0_hat = pava_iso_fit_predict(sv, yv)
        pg_cal0[mask] = p0_hat
        sa_cal0[mask] = s0_hat

        ss_tot = float(np.sum((yv - yv.mean()) ** 2))
        r2_pg = 1.0 - float(np.sum((yv - p0_hat) ** 2)) / ss_tot
        r2_sa = 1.0 - float(np.sum((yv - s0_hat) ** 2)) / ss_tot
        rho_models = float(np.corrcoef(p0_hat, s0_hat)[0, 1])

        res_pg = yv - p0_hat
        res_sa = yv - s0_hat
        deff_pg = compute_gene_score_deff(X_cal_41[mask], res_pg, genes_arr[mask], skip_pos)
        deff_sa = compute_gene_score_deff(X_cal_41[mask], res_sa, genes_arr[mask], skip_pos)
        deff_pg_2mb = compute_gene_score_deff(X_cal_41[mask], res_pg, blk2mb_arr[mask], skip_pos)
        deff_sa_2mb = compute_gene_score_deff(X_cal_41[mask], res_sa, blk2mb_arr[mask], skip_pos)

        n_dev = dev_counts[view]
        n_eff_pg_p90 = n_dev / max(deff_pg["score_deff_p90"], 1.0)
        n_eff_pg_med = n_dev / max(deff_pg["score_deff_median"], 1.0)
        n_eff_sa_p90 = n_dev / max(deff_sa["score_deff_p90"], 1.0)
        n_eff_pg_2mb_p90 = n_dev / max(deff_pg_2mb["score_deff_p90"], 1.0)
        n_eff_pg_2mb_med = n_dev / max(deff_pg_2mb["score_deff_median"], 1.0)
        n_eff_sa_2mb_p90 = n_dev / max(deff_sa_2mb["score_deff_p90"], 1.0)

        # Restated analytical MDE_80% using primary 2-Mb block post-Floor-0 score-level DEFF p90
        mde_out = {}
        for lbl, M_t, df_t, pmin in [("floor2_order1_L41", 41, 3, 0.25), ("floor3_order2_L41_820pairs", 820, 9, 0.0625)]:
            aeff = 1.0 - (1.0 - 0.05) ** (1.0 / M_t)
            crit = float(chi2.isf(aeff, df_t))
            lam80 = solve_ncp_80(df_t, crit)
            mde_std = math.sqrt(lam80 / max(n_eff_pg_2mb_p90 * pmin, 1.0))
            mde_out[lbl] = {"mde_80_std": round(mde_std, 4), "mde_80_cell_delta_r2": round(lam80 / max(n_eff_pg_2mb_p90, 1.0), 5)}

        view_reports[view] = {
            "n_cal_sites": int(mask.sum()),
            "pangolin_r2_cal_floor0": round(r2_pg, 5),
            "spliceai_r2_cal_floor0": round(r2_sa, 5),
            "clears_r2_cal_0_15": bool(max(r2_pg, r2_sa) >= 0.15),
            "rho_obs_pangolin_vs_spliceai_cal": round(rho_models, 4),
            "post_floor0_2mb_score_deff_pangolin": deff_pg_2mb,
            "post_floor0_2mb_score_deff_spliceai": deff_sa_2mb,
            "post_floor0_gene_score_deff_pangolin": deff_pg,
            "post_floor0_gene_score_deff_spliceai": deff_sa,
            "restated_dev_power_steer21b_blk2mb": {
                "n_dev_sites": n_dev,
                "n_eff_dev_pangolin_p90": round(n_eff_pg_2mb_p90, 1),
                "n_eff_dev_pangolin_median": round(n_eff_pg_2mb_med, 1),
                "n_eff_dev_spliceai_p90": round(n_eff_sa_2mb_p90, 1),
                "clears_n_eff_2000_p90": bool(n_eff_pg_2mb_p90 >= 2000.0 and n_eff_sa_2mb_p90 >= 2000.0),
                "mde_80_restated_pangolin_p90": mde_out,
            },
            "restated_dev_power_steer21b_gene_ref": {
                "n_dev_sites": n_dev,
                "n_eff_dev_pangolin_p90": round(n_eff_pg_p90, 1),
                "n_eff_dev_pangolin_median": round(n_eff_pg_med, 1),
                "n_eff_dev_spliceai_p90": round(n_eff_sa_p90, 1),
                "clears_n_eff_2000_p90": bool(n_eff_pg_p90 >= 2000.0 and n_eff_sa_p90 >= 2000.0),
            },
        }

    # Save CAL-ONLY predictions for Suite 7a REAL dd null
    with gzip.open(OUT_PRED_GZ, "wt", encoding="ascii", newline="\n") as out:
        out.write("site_id\tsite_type\tchr\tsite_pos0\tstrand\tgene_id\ty_psi\tpangolin_raw\tspliceai_raw\tpangolin_cal0\tspliceai_cal0\n")
        for i, s in enumerate(sites):
            out.write(
                f"{s['site_id']}\t{s['site_type']}\t{s['chr']}\t{s['site_pos0']}\t{s['strand']}\t{s['gene_id']}\t"
                f"{y_cal[i]:.6f}\t{pg_raw[i]:.6f}\t{sa_raw[i]:.6f}\t{pg_cal0[i]:.6f}\t{sa_cal0[i]:.6f}\n"
            )

    summary = {
        "purpose": "CP0b Steer 21(b) Habitat #1 CAL-only post-Floor-0 gene-clustered score DEFF & restated N_eff + Suite 7a CAL predictions",
        "declared_cal_chr1_only": True,
        "declared_dev_outcomes_not_read": True,
        "declared_vault_outcomes_not_read": True,
        "verified_boundary_offset_idx": {"5ss_donor": off_5 - 1, "3ss_acceptor": off_3 - 1},
        "elapsed_s": round(time.time() - t0, 2),
        "views": view_reports,
        "cal_predictions_gz": str(OUT_PRED_GZ),
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
