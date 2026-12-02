#!/usr/bin/env python3
"""CP0a Habitat #1 Secondary (GENCODE Hard Decoys) + Habitat #3 Secondary (ENCODE K562 PRO-cap peaks).

Strict guards:
1. First-line VAULT_FINAL exclusion guard inside every parser loop (chr9 for H1; chr9q for H3).
2. Steer 15 DEV-outcome guard: zero inspection of DEV outcomes; CAL-only variance/W/outcome checks.
3. ZERO estimator or null code.
"""
import csv
import gzip
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import chi2, ncx2

RAW_BIDIR = Path("/home/oliver/code/weft-audit/data/raw/procap/ENCFF819CPA.bed.gz")
RAW_UNIDIR = Path("/home/oliver/code/weft-audit/data/raw/procap/ENCFF636REV.bed.gz")
HARD_5SS = Path("/home/oliver/code/WEFT/data/spliceai_bench/hard5chrom_5ss_scored.tsv.gz")
HARD_3SS = Path("/home/oliver/code/WEFT/data/spliceai_bench/hard5chrom_3ss_scored.tsv.gz")

MAN_PROCAP = Path("/home/oliver/code/weft-audit/splits/manifests/habitat3_procap_secondary")
MAN_PROCAP.mkdir(parents=True, exist_ok=True)
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_secondary_procap_and_decoys.json")

# GRCh38 chr9 centromere midpoint (~43.3 Mb; p-arm < 43,000,000, q-arm >= 45,000,000, 2-Mb centromere buffer)
CHR9_P_MAX = 43_000_000
CHR9_Q_MIN = 45_000_000


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def process_procap_peaks():
    splits = {s: [] for s in ("CAL", "DEV", "VAL_DEV", "VAULT_FINAL")}
    excluded_insample = 0
    excluded_centromere = 0

    for kind, path in [("bidir", RAW_BIDIR), ("unidir", RAW_UNIDIR)]:
        with gzip.open(path, "rt", encoding="utf-8") as f:
            for idx, line in enumerate(f):
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                chrom = parts[0]
                start = int(parts[1])
                end = int(parts[2])
                mid = (start + end) // 2
                # FIRST STATEMENT IN PARSER LOOP: VAULT_FINAL guard (chr9q)
                if chrom == "chr9" and mid >= CHR9_Q_MIN:
                    splits["VAULT_FINAL"].append((f"{kind}_{idx}", chrom, str(start), str(end), kind, f"chr9_{mid // 1_000_000}"))
                    continue

                if chrom == "chr10":
                    sp = "CAL"
                elif chrom == "chr8":
                    sp = "DEV"
                elif chrom == "chr9" and mid < CHR9_P_MAX:
                    sp = "VAL_DEV"
                elif chrom == "chr9":
                    excluded_centromere += 1
                    continue
                else:
                    excluded_insample += 1
                    continue

                splits[sp].append((f"{kind}_{idx}", chrom, str(start), str(end), kind, f"{chrom}_{mid // 1_000_000}"))

    info = {}
    for sp, rows in splits.items():
        rows.sort(key=lambda r: (r[1], int(r[2]), int(r[3]), r[0]))
        out_p = MAN_PROCAP / f"procap_k562_{sp.lower()}.tsv"
        with out_p.open("w", encoding="utf-8", newline="\n") as out:
            out.write("peak_id\tchr\tstart\tend\tpeak_type\tmb_block\n")
            for r in rows:
                out.write("\t".join(r) + "\n")
        blocks = Counter(r[5] for r in rows)
        sizes = np.array(list(blocks.values()), dtype=float)
        info[sp] = {
            "path": str(out_p),
            "n_peaks": len(rows),
            "n_bidir": sum(1 for r in rows if r[4] == "bidir"),
            "n_unidir": sum(1 for r in rows if r[4] == "unidir"),
            "n_1mb_blocks": len(blocks),
            "m_eff_block_size": round(float((sizes ** 2).sum() / sizes.sum()), 2) if len(sizes) else 0.0,
            "sha256": sha256_file(out_p),
        }
    return {
        "excluded_insample_chroms": excluded_insample,
        "excluded_chr9_centromere_buffer": excluded_centromere,
        "manifests": info,
        "dev_clears_2000_raw": info["DEV"]["n_peaks"] >= 2000,
    }


def process_hard_decoys():
    out = {}
    for name, path in [("5ss", HARD_5SS), ("3ss", HARD_3SS)]:
        counts = Counter()
        genes = {s: set() for s in ("CAL", "DEV", "VAL_DEV", "VAULT_FINAL")}
        cal_w = 0.0
        dev_w_pred_only = 0.0
        dev_p_list = []
        with gzip.open(path, "rt", encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                chrom = row["chrom"].strip()
                # FIRST STATEMENT IN PARSER LOOP: VAULT_FINAL guard (chr9)
                if chrom == "chr9":
                    counts["VAULT_FINAL"] += 1
                    genes["VAULT_FINAL"].add(row["gene"].strip())
                    continue
                if chrom == "chr1":
                    sp = "CAL"
                elif chrom in ("chr3", "chr5"):
                    sp = "DEV"
                elif chrom == "chr7":
                    sp = "VAL_DEV"
                else:
                    continue
                counts[sp] += 1
                genes[sp].add(row["gene"].strip())
                # Prediction-only Fisher weight p*(1-p) (NEVER reads y on DEV!)
                p = min(max(float(row["spliceai_p"]), 1e-6), 1.0 - 1e-6)
                w = p * (1.0 - p)
                if sp == "CAL":
                    cal_w += w
                elif sp == "DEV":
                    dev_w_pred_only += w
                    dev_p_list.append(w)
        w_arr = np.sort(np.asarray(dev_p_list, dtype=float))[::-1]
        top10 = float(w_arr[:10].sum() / max(w_arr.sum(), 1e-9)) if len(w_arr) else 0.0
        out[name] = {
            "counts": dict(counts),
            "n_genes": {k: len(v) for k, v in genes.items()},
            "cal_spliceai_fisher_W": round(cal_w, 2),
            "dev_spliceai_fisher_W_pred_only": round(dev_w_pred_only, 2),
            "dev_top10_conc": round(top10, 4),
            "declared_dev_outcomes_not_read": True,
        }
    return out


def main():
    res = {
        "procap_k562_secondary": process_procap_peaks(),
        "gencode_hard_decoys_secondary": process_hard_decoys(),
    }
    OUT_JSON.write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
