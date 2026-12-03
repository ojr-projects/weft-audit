#!/usr/bin/env python3
"""CP1-T1 Habitat #3 GPU Scorer (CAL + DEV ONLY; VAL_DEV & VAULT_FINAL PHYSICALLY SEALED):
  1. Primary: HARPE DPR (Vo Ngoc et al. 2020) — CAL (30,250) + DEV (121,930)
     Models: Puffin (jzhoulab/puffin) & ProCapNet fold_3 (ENCODE ENCFF976FHE)
  2. Secondary: Endogenous ENCODE K562 PRO-cap — CAL (chr10) + DEV (chr8)
     Models: Puffin & ProCapNet fold_3 (chr8 strictly held out in fold_3!)

STRICT TWO-VAULT GUARD:
  - Opens ONLY *_cal.tsv and *_dev.tsv manifests.
  - First statement in every raw parser loop skips any sequence/chrom outside (CAL U DEV).
  - Never opens VAL_DEV or VAULT_FINAL (chr9 / harpe val/vault).
"""
import csv
import gzip
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import torch

ROOT = Path("/home/oliver/code/weft-audit")
sys.path.insert(0, str(ROOT / "pilot"))
from cp1_habitat3_models import PuffinModel, ProCapNetModel, build_harpe_constructs, one_hot_batch_acgt

HG38_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
HARPE_MAN_DIR = ROOT / "splits/manifests/habitat3_harpe"
PROCAP_MAN_DIR = ROOT / "splits/manifests/habitat3_procap_secondary"
PROCAPNET_EXT = ROOT / "data/raw/models/procapnet_weights/extracted"
OUT_HARPE_NPZ = ROOT / "data/raw/harpe/cp1_harpe_cal_dev_preds.npz"
OUT_PROCAP_NPZ = ROOT / "data/raw/procap/cp1_procap_cal_dev_preds.npz"
OUT_META = ROOT / "results/cp1_habitat3_scoring_meta.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def find_procapnet_fold3() -> Path:
    cands = sorted(PROCAPNET_EXT.rglob("*fold_3*"))
    model_files = [p for p in cands if p.is_file() and (p.suffix in (".model", ".pt", ".pth") or "model" in p.name)]
    if not model_files:
        # Fallback: look inside any fold_3 directory
        for d in sorted(PROCAPNET_EXT.rglob("*")):
            if d.is_dir() and ("fold_3" in d.name.lower() or "fold3" in d.name.lower()):
                model_files.extend([p for p in sorted(d.rglob("*")) if p.is_file() and p.stat().st_size > 1_000_000])
    if not model_files:
        raise FileNotFoundError(f"Could not find ProCapNet fold_3 weights under {PROCAPNET_EXT}")
    return model_files[0]


def load_procapnet_fold3(device: torch.device) -> tuple[ProCapNetModel, Path]:
    ckpt_path = find_procapnet_fold3()
    # Add ProCapNet src/2_train_models so pickled Model class resolves cleanly
    pcn_src = ROOT / "data/raw/models/procapnet/src/2_train_models"
    pcn_utils = ROOT / "data/raw/models/procapnet/src/utils"
    if str(pcn_src) not in sys.path:
        sys.path.insert(0, str(pcn_src))
    if str(pcn_utils) not in sys.path:
        sys.path.insert(0, str(pcn_utils))
    obj = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    sd = obj.state_dict() if hasattr(obj, "state_dict") else obj
    model = ProCapNetModel(n_filters=512, n_layers=8, n_outputs=2, trimming=(2114 - 1000) // 2)
    model.load_state_dict(sd, strict=True)
    model.eval().to(device)
    return model, ckpt_path


def load_chroms(wanted: set[str]) -> dict[str, str]:
    out = {}
    cur = None
    buf = []
    with gzip.open(HG38_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf)
                    if len(out) == len(wanted):
                        break
                name = line[1:].split()[0]
                # FIRST STATEMENT: strict CAL/DEV chrom guard (never loads chr9 VAULT!)
                if name not in wanted:
                    cur = None
                    buf = []
                else:
                    cur = name
                    buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
    if cur is not None and cur not in out:
        out[cur] = "".join(buf)
    return out


def load_harpe_cal_dev():
    def read_man(fname):
        seqs, cls = [], []
        with (HARPE_MAN_DIR / fname).open("r", encoding="ascii") as f:
            next(f)
            for line in f:
                sq, cid = line.strip().split("\t")
                seqs.append(sq.upper())
                cls.append(cid)
        return seqs, cls

    cal_seqs, cal_cls = read_man("harpe_dpr_cell_cal.tsv")
    dev_seqs, dev_cls = read_man("harpe_dpr_cell_dev.tsv")
    allowed = set(cal_seqs) | set(dev_seqs)

    def read_scores(gz_path):
        d = {}
        with gzip.open(gz_path, "rt", encoding="utf-8") as f:
            next(f)
            for line in f:
                row = line.split()
                sq = (row[1] if len(row) == 7 else row[0]).strip('"').upper()
                # FIRST STATEMENT: strict CAL U DEV guard (excludes VAL_DEV & VAULT_FINAL)
                if sq not in allowed:
                    continue
                d[sq] = float(row[6] if len(row) == 7 else row[5])
        return d

    s1 = read_scores(ROOT / "data/raw/harpe/GSM4144994_DPR_cell_rep1.txt.gz")
    s2 = read_scores(ROOT / "data/raw/harpe/GSM4144995_DPR_cell_rep2.txt.gz")
    y_cal = np.array([0.5 * (math.log2(s1[s] + 1.0) + math.log2(s2[s] + 1.0)) for s in cal_seqs], dtype=np.float64)
    y_dev = np.array([0.5 * (math.log2(s1[s] + 1.0) + math.log2(s2[s] + 1.0)) for s in dev_seqs], dtype=np.float64)
    y_dev_r1 = np.array([math.log2(s1[s] + 1.0) for s in dev_seqs], dtype=np.float64)
    y_dev_r2 = np.array([math.log2(s2[s] + 1.0) for s in dev_seqs], dtype=np.float64)
    return (cal_seqs, cal_cls, y_cal), (dev_seqs, dev_cls, y_dev, y_dev_r1, y_dev_r2)


def score_puffin_harpe(model: PuffinModel, seqs: list[str], device: torch.device, bs: int = 512) -> dict[str, np.ndarray]:
    fl, fr, tss = build_harpe_constructs(seqs[:1], total_len=701)
    n = len(seqs)
    p_tss = np.empty(n, dtype=np.float32)
    p_w11 = np.empty(n, dtype=np.float32)
    p_m5 = np.empty(n, dtype=np.float32)
    with torch.no_grad():
        for i in range(0, n, bs):
            j = min(i + bs, n)
            batch = [fl + s + fr for s in seqs[i:j]]
            x = torch.from_numpy(one_hot_batch_acgt(batch)).to(device, non_blocking=True)
            out = model(x)  # (B, 10, 701)
            p_tss[i:j] = out[:, 4, tss].cpu().numpy()
            p_w11[i:j] = out[:, 4, tss - 5 : tss + 6].sum(dim=1).cpu().numpy()
            p_m5[i:j] = out[:, :5, tss].mean(dim=1).cpu().numpy()
    return {"procap_tss": p_tss, "procap_w11": p_w11, "mean5_tss": p_m5}


def score_procapnet_harpe(model: ProCapNetModel, seqs: list[str], device: torch.device, bs: int = 128) -> dict[str, np.ndarray]:
    fl, fr, _ = build_harpe_constructs(seqs[:1], total_len=2114)
    n = len(seqs)
    tss_log = np.empty(n, dtype=np.float32)
    w11_log = np.empty(n, dtype=np.float32)
    logcnt = np.empty(n, dtype=np.float32)
    t0 = time.time()
    with torch.no_grad():
        for i in range(0, n, bs):
            j = min(i + bs, n)
            batch = [fl + s + fr for s in seqs[i:j]]
            x = torch.from_numpy(one_hot_batch_acgt(batch)).to(device, non_blocking=True)
            pf_f, lc_f = model(x)
            pf_f = model.log_softmax(pf_f)  # (B, 2, 1000)
            pf_r, lc_r = model(torch.flip(x, [-1, -2]))
            pf_r = model.log_softmax(pf_r)
            pf_r = torch.flip(pf_r, [1, 2])
            # Exact eval_utils.py fwd+RC averaging
            prof = torch.log(0.5 * (torch.exp(pf_f) + torch.exp(pf_r)) + 1e-30)
            lc = 0.5 * (lc_f[:, 0] + lc_r[:, 0])
            # A+1 TSS is index 500 in the 1000-bp output window, strand 0 = '+'
            tss_log[i:j] = (prof[:, 0, 500] + lc).cpu().numpy()
            w11_log[i:j] = (torch.logsumexp(prof[:, 0, 495:506], dim=1) + lc).cpu().numpy()
            logcnt[i:j] = lc.cpu().numpy()
            if (i // bs) % 200 == 0 and i > 0:
                print(f"    ProCapNet HARPE {j:,}/{n:,} ({time.time()-t0:.1f}s)", flush=True)
    return {"tss_log": tss_log, "w11_log": w11_log, "logcounts": logcnt}


def score_procap_secondary(puffin: PuffinModel, pcn: ProCapNetModel, device: torch.device):
    chroms = load_chroms({"chr10", "chr8"})

    def read_peaks(fname, allowed_chr):
        rows = []
        with (PROCAP_MAN_DIR / fname).open("r", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                c = r["chr"].strip()
                # FIRST STATEMENT: strict chrom guard (excludes chr9 VAL_DEV/VAULT_FINAL!)
                if c != allowed_chr:
                    continue
                s, e = int(r["start"]), int(r["end"])
                mid = (s + e) // 2
                seq2114 = chroms[c][mid - 1057 : mid + 1057]
                seq1650 = chroms[c][mid - 825 : mid + 825]
                if len(seq2114) != 2114 or len(seq1650) != 1650:
                    continue
                rows.append((r["peak_id"], c, s, e, mid, r["peak_type"], r["mb_block"], seq1650, seq2114))
        return rows

    cal_rows = read_peaks("procap_k562_cal.tsv", "chr10")
    dev_rows = read_peaks("procap_k562_dev.tsv", "chr8")

    def run_models(rows):
        n = len(rows)
        pf_pred = np.empty(n, dtype=np.float32)
        pcn_pred = np.empty(n, dtype=np.float32)
        with torch.no_grad():
            for i in range(0, n, 64):
                j = min(i + 64, n)
                x16 = torch.from_numpy(one_hot_batch_acgt([r[7] for r in rows[i:j]])).to(device)
                out_p = puffin(x16)
                c_hat = (torch.expm1(out_p[:, 4, 325:1325]) + torch.expm1(out_p[:, 5, 325:1325])).sum(dim=1)
                pf_pred[i:j] = torch.log1p(c_hat.clamp(min=0)).cpu().numpy()

                x21 = torch.from_numpy(one_hot_batch_acgt([r[8] for r in rows[i:j]])).to(device)
                _, lc_f = pcn(x21)
                _, lc_r = pcn(torch.flip(x21, [-1, -2]))
                pcn_pred[i:j] = (0.5 * (lc_f[:, 0] + lc_r[:, 0])).cpu().numpy()
        return pf_pred, pcn_pred

    cal_pf, cal_pcn = run_models(cal_rows)
    dev_pf, dev_pcn = run_models(dev_rows)
    np.savez_compressed(
        OUT_PROCAP_NPZ,
        cal_peak_id=np.array([r[0] for r in cal_rows]),
        cal_chr=np.array([r[1] for r in cal_rows]),
        cal_start=np.array([r[2] for r in cal_rows], dtype=np.int32),
        cal_end=np.array([r[3] for r in cal_rows], dtype=np.int32),
        cal_mid=np.array([r[4] for r in cal_rows], dtype=np.int32),
        cal_mb=np.array([r[6] for r in cal_rows]),
        cal_puffin=cal_pf,
        cal_procapnet=cal_pcn,
        dev_peak_id=np.array([r[0] for r in dev_rows]),
        dev_chr=np.array([r[1] for r in dev_rows]),
        dev_start=np.array([r[2] for r in dev_rows], dtype=np.int32),
        dev_end=np.array([r[3] for r in dev_rows], dtype=np.int32),
        dev_mid=np.array([r[4] for r in dev_rows], dtype=np.int32),
        dev_mb=np.array([r[6] for r in dev_rows]),
        dev_puffin=dev_pf,
        dev_procapnet=dev_pcn,
    )
    return {"cal_n": len(cal_rows), "dev_n": len(dev_rows)}


def main():
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Habitat #3 Scorer on device={device} (CAL + DEV ONLY; VAL_DEV & VAULT_FINAL sealed)...", flush=True)

    puffin = PuffinModel().to(device)
    pcn, ckpt_path = load_procapnet_fold3(device)
    print(f"  Loaded Puffin & ProCapNet fold_3 ({ckpt_path.relative_to(ROOT)})", flush=True)

    (cal_seqs, cal_cls, y_cal), (dev_seqs, dev_cls, y_dev, y_dev_r1, y_dev_r2) = load_harpe_cal_dev()
    print(f"  HARPE loaded: CAL={len(cal_seqs):,}, DEV={len(dev_seqs):,}", flush=True)

    t1 = time.time()
    pf_cal = score_puffin_harpe(puffin, cal_seqs, device)
    pf_dev = score_puffin_harpe(puffin, dev_seqs, device)
    print(f"  Puffin HARPE scored in {time.time()-t1:.1f}s", flush=True)

    t2 = time.time()
    pcn_cal = score_procapnet_harpe(pcn, cal_seqs, device)
    pcn_dev = score_procapnet_harpe(pcn, dev_seqs, device)
    print(f"  ProCapNet fold_3 HARPE scored in {time.time()-t2:.1f}s", flush=True)

    np.savez_compressed(
        OUT_HARPE_NPZ,
        cal_seqs=np.array(cal_seqs),
        cal_cls=np.array(cal_cls),
        y_cal=y_cal,
        dev_seqs=np.array(dev_seqs),
        dev_cls=np.array(dev_cls),
        y_dev=y_dev,
        y_dev_r1=y_dev_r1,
        y_dev_r2=y_dev_r2,
        cal_puffin_tss=pf_cal["procap_tss"],
        cal_puffin_w11=pf_cal["procap_w11"],
        cal_puffin_m5=pf_cal["mean5_tss"],
        dev_puffin_tss=pf_dev["procap_tss"],
        dev_puffin_w11=pf_dev["procap_w11"],
        dev_puffin_m5=pf_dev["mean5_tss"],
        cal_pcn_tss=pcn_cal["tss_log"],
        cal_pcn_w11=pcn_cal["w11_log"],
        cal_pcn_logcnt=pcn_cal["logcounts"],
        dev_pcn_tss=pcn_dev["tss_log"],
        dev_pcn_w11=pcn_dev["w11_log"],
        dev_pcn_logcnt=pcn_dev["logcounts"],
    )

    t3 = time.time()
    pc_sec = score_procap_secondary(puffin, pcn, device)
    print(f"  Secondary ENCODE K562 PRO-cap scored in {time.time()-t3:.1f}s ({pc_sec})", flush=True)

    meta = {
        "device": str(device),
        "declared_cal_dev_only": True,
        "declared_val_dev_and_vault_final_untouched": True,
        "puffin_weights_sha256": sha256_file(ROOT / "data/raw/models/puffin/resources/puffin.pth"),
        "procapnet_fold3_file": str(ckpt_path.relative_to(ROOT)),
        "procapnet_fold3_sha256": sha256_file(ckpt_path),
        "harpe_counts": {"cal": len(cal_seqs), "dev": len(dev_seqs)},
        "harpe_cal_raw_r2": {
            "puffin_tss": round(float(np.corrcoef(pf_cal["procap_tss"], y_cal)[0, 1] ** 2), 5),
            "puffin_w11": round(float(np.corrcoef(pf_cal["procap_w11"], y_cal)[0, 1] ** 2), 5),
            "puffin_m5": round(float(np.corrcoef(pf_cal["mean5_tss"], y_cal)[0, 1] ** 2), 5),
            "pcn_tss": round(float(np.corrcoef(pcn_cal["tss_log"], y_cal)[0, 1] ** 2), 5),
            "pcn_w11": round(float(np.corrcoef(pcn_cal["w11_log"], y_cal)[0, 1] ** 2), 5),
            "pcn_logcnt": round(float(np.corrcoef(pcn_cal["logcounts"], y_cal)[0, 1] ** 2), 5),
        },
        "procap_secondary_counts": pc_sec,
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_META.write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
