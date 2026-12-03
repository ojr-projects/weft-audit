#!/usr/bin/env python3
"""CP0a Habitat #1 Primary (GTEx v8 4-Tissue SpliceMap — Wagner et al. Nat. Genet. 2023,
Zenodo DOI 10.5281/zenodo.6408906): Deterministic SHA256 split manifests on strictly
Ensembl BioMart paralog-free chr1,3,5,7,9 protein-coding genes + CAL-only ICC & MDE_80%.

Strict guards enforced:
1. First-line VAULT_FINAL exclusion guard inside every parser loop (chr9 sealed; manifests hold
   coordinates, structural IDs, and coverage QC only -- NEVER ref_psi or k).
2. DEV-outcome guard (Steer 15): Pass 1 filters ONLY on Ensembl paralog-free gene_id, structural
   competition (';' in events), input read-depth QC (median_n >= 10), and valid 41-bp hg38 ACGT
   window -- NEVER reads ref_psi or k on DEV, VAL_DEV, or VAULT_FINAL!
3. Pass 2 reads ref_psi strictly for CAL (chr1) sites only (if chrom != 'chr1': continue precedes
   any float parse of ref_psi).
4. Exact 0-based half-open intron [Start, End) coordinates verified against hg38.fa.gz:
   - 5'ss donor (from psi3): offset 0 = Start (+ strand) or End (- strand, RC), intron begins at [0,+1] ('GT'/'GC')
   - 3'ss acceptor (from psi5): offset 0 = End (+ strand) or Start (- strand, RC), intron ends at [-2,-1] ('AG')
5. ZERO estimator or null-suite code.
"""
import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2, ncx2

SPLICEMAP_DIR = Path("/home/oliver/code/weft-audit/data/raw/splicemap")
PARALOG_TSV = SPLICEMAP_DIR / "ensembl_chr13579_protein_coding_paralogs.tsv"
HG38_FA_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
MANIFEST_DIR = Path("/home/oliver/code/weft-audit/splits/manifests/habitat1_gtex_splicemap")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_habitat1_gtex_splicemap.json")

MANIFEST_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

TISSUES = ["Brain_Cortex", "Heart_Left_Ventricle", "Liver", "Testis"]
SPLIT_MAP = {
    "chr1": "CAL",
    "chr3": "DEV",
    "chr5": "DEV",
    "chr7": "VAL_DEV",
    "chr9": "VAULT_FINAL",
}
VAULT_CHROMS = {"chr9"}
MIN_MEDIAN_N = 10.0
RC_TRANS = str.maketrans("ACGTN", "TGCAN")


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


def load_hg38_target_chroms(targets: set) -> dict:
    seqs = {}
    cur = None
    chunks = []
    with gzip.open(HG38_FA_GZ, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if cur in targets:
                    seqs[cur] = "".join(chunks).upper()
                cur = line[1:].split()[0]
                chunks = []
            elif cur in targets:
                chunks.append(line.strip())
    if cur in targets:
        seqs[cur] = "".join(chunks).upper()
    return seqs


def extract_oriented_win41(chrom_seq: str, site_pos0: int, strand: str) -> str:
    """Return 41-bp oriented 5'->3' window [-20, +20] around exact splice junction boundary site_pos0.
    For 5'ss (+: site_pos0=Start, -: site_pos0=End): window[20:22] is intronic 5'ss dinucleotide ('GT'/'GC').
    For 3'ss (+: site_pos0=End, -: site_pos0=Start): window[18:20] is intronic 3'ss dinucleotide ('AG').
    """
    n = len(chrom_seq)
    if strand == "+":
        lo, hi = site_pos0 - 20, site_pos0 + 21
        if lo < 0 or hi > n:
            return ""
        w = chrom_seq[lo:hi]
    else:
        # On - strand, genomic [site_pos0-21, site_pos0+20) reversed+complemented maps
        # transcript offset 0 to genomic site_pos0-1 (first base in 5'->3' downstream direction)
        lo, hi = site_pos0 - 21, site_pos0 + 20
        if lo < 0 or hi > n:
            return ""
        w = chrom_seq[lo:hi].translate(RC_TRANS)[::-1]
    if len(w) != 41 or not (set(w) <= {"A", "C", "G", "T"}):
        return ""
    return w


def load_paralog_free_genes() -> set:
    pf = set()
    with PARALOG_TSV.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["has_any_train_paralog"].strip() == "0":
                pf.add(row["ensembl_gene_id"].strip())
    return pf


def main():
    print("Loading strict Ensembl BioMart paralog-free genes (chr1,3,5,7,9)...", flush=True)
    pf_genes = load_paralog_free_genes()
    print(f"  Strict paralog-free protein-coding genes: {len(pf_genes):,}", flush=True)

    print("Loading hg38 target chromosomes (chr1, chr3, chr5, chr7, chr9) for 41-bp window QC...", flush=True)
    seqs = load_hg38_target_chroms(set(SPLIT_MAP.keys()))

    # Pass 1: Structure & coverage QC ONLY across all 4 tissues (ZERO ref_psi or k reads!)
    # Accumulate per (site_type, junction_id): sum_median_n, n_tissues, chr, site_pos0, strand, gene_id
    junc_cov = {}  # (site_type, junction_id) -> [sum_med_n, n_tissues, chr, site_pos0, strand, gene_id]
    excluded_insample = 0
    excluded_paralog_or_biotype = 0

    for tissue in TISSUES:
        for mode, site_type in [("psi3", "5ss_donor"), ("psi5", "3ss_acceptor")]:
            fp = SPLICEMAP_DIR / f"{tissue}_splicemap_{mode}.csv.gz"
            assert fp.exists(), f"Missing {fp}"
            with gzip.open(fp, "rt", encoding="utf-8") as f:
                reader = csv.DictReader(l for l in f if not l.startswith("#"))
                for row in reader:
                    chrom = row["Chromosome"].strip()
                    # FIRST STATEMENT IN PARSER LOOP: VAULT_FINAL guard (never parses outcome ref_psi/k!)
                    if chrom in VAULT_CHROMS:
                        gid = row["gene_id"].strip().split(".")[0]
                        if gid not in pf_genes or ";" not in row["events"]:
                            continue
                        mn = float(row["median_n"])
                        if mn < MIN_MEDIAN_N:
                            continue
                        st = row["Strand"].strip()
                        s0, e0 = int(row["Start"]), int(row["End"])
                        site_pos0 = (s0 if st == "+" else e0) if site_type == "5ss_donor" else (e0 if st == "+" else s0)
                        if not extract_oriented_win41(seqs[chrom], site_pos0, st):
                            continue
                        key = (site_type, row["junctions"].strip())
                        rec = junc_cov.get(key)
                        if rec is None:
                            junc_cov[key] = [mn, 1, chrom, site_pos0, st, gid]
                        else:
                            rec[0] += mn
                            rec[1] += 1
                        continue

                    if chrom not in SPLIT_MAP:
                        excluded_insample += 1
                        continue
                    gid = row["gene_id"].strip().split(".")[0]
                    if gid not in pf_genes:
                        excluded_paralog_or_biotype += 1
                        continue
                    if ";" not in row["events"]:
                        continue
                    mn = float(row["median_n"])
                    if mn < MIN_MEDIAN_N:
                        continue
                    st = row["Strand"].strip()
                    s0, e0 = int(row["Start"]), int(row["End"])
                    site_pos0 = (s0 if st == "+" else e0) if site_type == "5ss_donor" else (e0 if st == "+" else s0)
                    if not extract_oriented_win41(seqs[chrom], site_pos0, st):
                        continue
                    key = (site_type, row["junctions"].strip())
                    rec = junc_cov.get(key)
                    if rec is None:
                        junc_cov[key] = [mn, 1, chrom, site_pos0, st, gid]
                    else:
                        rec[0] += mn
                        rec[1] += 1

    # Deduplicate to unique anchored splice site (site_type, chr, site_pos0, strand)
    # selecting deterministically the single junction with highest sum_median_n (tie-break by junction_id).
    best_site = {}  # (site_type, chr, site_pos0, strand) -> (sum_mn, n_tis, jid, gid)
    for (site_type, jid), (sum_mn, n_tis, chrom, site_pos0, st, gid) in junc_cov.items():
        skey = (site_type, chrom, site_pos0, st)
        prev = best_site.get(skey)
        if prev is None or (sum_mn, jid) > (prev[0], prev[2]):
            best_site[skey] = (sum_mn, n_tis, jid, gid)

    split_rows = {s: [] for s in ("CAL", "DEV", "VAL_DEV", "VAULT_FINAL")}
    for (site_type, chrom, site_pos0, st), (sum_mn, n_tis, jid, gid) in best_site.items():
        sp = SPLIT_MAP[chrom]
        site_id = f"{site_type}:{chrom}:{site_pos0}:{st}"
        split_rows[sp].append((
            site_id, site_type, chrom, str(site_pos0), st, jid, gid, str(n_tis), f"{sum_mn:.1f}"
        ))

    manifest_info = {}
    cal_junc_map = {}  # (site_type, jid) -> (site_id, site_type, gid, chrom, site_pos0, st)
    for sp, rows in split_rows.items():
        rows.sort(key=lambda r: (r[2], int(r[3]), r[1], r[4]))
        out_p = MANIFEST_DIR / f"gtex_splicemap_{sp.lower()}.tsv"
        with out_p.open("w", encoding="ascii", newline="\n") as out:
            out.write("site_id\tsite_type\tchr\tsite_pos0\tstrand\tjunction_id\tgene_id\tn_tissues_ge10\tsum_median_n\n")
            for r in rows:
                out.write("\t".join(r) + "\n")
        by_type = Counter(r[1] for r in rows)
        genes_all = Counter(r[6] for r in rows)
        genes_5 = Counter(r[6] for r in rows if r[1] == "5ss_donor")
        genes_3 = Counter(r[6] for r in rows if r[1] == "3ss_acceptor")

        def meff(c):
            sz = np.array(list(c.values()), dtype=float)
            return round(float((sz ** 2).sum() / sz.sum()), 2) if len(sz) else 0.0

        superblocks_10mb = len({(r[2], int(r[3]) // 10_000_000) for r in rows})
        manifest_info[sp] = {
            "path": str(out_p),
            "n_sites_total": len(rows),
            "n_5ss_donor": by_type["5ss_donor"],
            "n_3ss_acceptor": by_type["3ss_acceptor"],
            "n_genes_total": len(genes_all),
            "n_genes_5ss": len(genes_5),
            "n_genes_3ss": len(genes_3),
            "m_eff_gene_total": meff(genes_all),
            "m_eff_gene_5ss": meff(genes_5),
            "m_eff_gene_3ss": meff(genes_3),
            "n_10mb_superblocks": superblocks_10mb,
            "sha256": sha256_file(out_p),
        }
        if sp == "CAL":
            for r in rows:
                cal_junc_map[(r[1], r[5])] = (r[0], r[1], r[6], r[2], int(r[3]), r[4])

    # Pass 2: CAL-ONLY outcome distribution & gene-level ICC (strictly chr1!)
    print("Pass 2: Computing CAL-ONLY (chr1) ref_psi distribution, dinuc verification, and gene ICC...", flush=True)
    cal_psi_lists = defaultdict(list)  # site_id -> [psi per tissue]
    for tissue in TISSUES:
        for mode, site_type in [("psi3", "5ss_donor"), ("psi5", "3ss_acceptor")]:
            fp = SPLICEMAP_DIR / f"{tissue}_splicemap_{mode}.csv.gz"
            with gzip.open(fp, "rt", encoding="utf-8") as f:
                reader = csv.DictReader(l for l in f if not l.startswith("#"))
                for row in reader:
                    chrom = row["Chromosome"].strip()
                    # FIRST GUARD STATEMENT: strictly CAL (chr1) ONLY before parsing ref_psi!
                    if chrom != "chr1":
                        continue
                    key = (site_type, row["junctions"].strip())
                    meta = cal_junc_map.get(key)
                    if meta is None:
                        continue
                    if float(row["median_n"]) < MIN_MEDIAN_N:
                        continue
                    cal_psi_lists[meta[0]].append(float(row["ref_psi"]))

    cal_vals = {"all": [], "5ss_donor": [], "3ss_acceptor": []}
    cal_by_gene = {"all": defaultdict(list), "5ss_donor": defaultdict(list), "3ss_acceptor": defaultdict(list)}
    cal_tissue_sd = []
    dinuc_5_cal = Counter()
    dinuc_3_cal = Counter()

    for (_, _), (sid, stype, gid, chrom, pos0, st) in cal_junc_map.items():
        plist = cal_psi_lists[sid]
        if not plist:
            continue
        mean_psi = float(np.mean(plist))
        cal_vals["all"].append(mean_psi)
        cal_vals[stype].append(mean_psi)
        cal_by_gene["all"][gid].append(mean_psi)
        cal_by_gene[stype][gid].append(mean_psi)
        if len(plist) >= 2:
            cal_tissue_sd.append(float(np.std(plist, ddof=1)))
        w = extract_oriented_win41(seqs[chrom], pos0, st)
        if stype == "5ss_donor":
            dinuc_5_cal[w[20:22]] += 1
        else:
            dinuc_3_cal[w[18:20]] += 1

    cal_diag = {}
    for view in ("all", "5ss_donor", "3ss_acceptor"):
        arr = np.asarray(cal_vals[view], dtype=float)
        icc = one_way_icc(cal_by_gene[view])
        cal_diag[view] = {
            "n_cal": int(len(arr)),
            "n_genes_cal": int(len(cal_by_gene[view])),
            "mean_psi": round(float(arr.mean()), 5),
            "std_psi": round(float(arr.std(ddof=1)), 5),
            "frac_0_05_to_0_95": round(float(np.mean((arr >= 0.05) & (arr <= 0.95))), 4),
            "quantiles": {q: round(float(np.quantile(arr, float(q))), 4) for q in ("0.05", "0.25", "0.50", "0.75", "0.95")},
            "gene_icc_cal": round(icc, 5),
        }

    # Project DEV power for 5'ss, 3'ss, and combined under observed CAL ICC AND conservative ICC=0.05/0.10 sensitivity
    def project_view(n_dev, n_genes_dev, m_eff_dev, icc_val, sigma_val):
        deff = 1.0 + max(0.0, m_eff_dev - 1.0) * icc_val
        n_eff = n_dev / deff
        out = {
            "n_dev_sites": int(n_dev),
            "n_genes_dev": int(n_genes_dev),
            "m_eff_gene_dev": m_eff_dev,
            "icc_used": round(icc_val, 5),
            "deff": round(deff, 4),
            "n_eff_dev": round(n_eff, 1),
            "clears_n_eff_2000": n_eff >= 2000.0,
        }
        for label, M, df, p_min in [
            ("floor2_order1_L41", 41, 3, 0.25),
            ("floor3_order2_L41_820pairs", 41 * 40 // 2, 9, 0.0625),
        ]:
            alpha_eff = 1.0 - (1.0 - 0.05) ** (1.0 / M)
            crit = float(chi2.isf(alpha_eff, df))
            lam80 = solve_ncp_80(df, crit)
            mde_std = math.sqrt(lam80 / max(n_eff * p_min, 1.0))
            out[label] = {
                "mde_80_std_units": round(mde_std, 4),
                "mde_80_psi_units": round(sigma_val * mde_std, 4),
                "mde_80_cell_delta_r2": round(lam80 / max(n_eff, 1.0), 5),
            }
        return out

    dev_m = manifest_info["DEV"]
    dev_power = {}
    for view, n_key, g_key, m_key in [
        ("5ss_donor", "n_5ss_donor", "n_genes_5ss", "m_eff_gene_5ss"),
        ("3ss_acceptor", "n_3ss_acceptor", "n_genes_3ss", "m_eff_gene_3ss"),
        ("combined_all", "n_sites_total", "n_genes_total", "m_eff_gene_total"),
    ]:
        ck = "all" if view == "combined_all" else view
        icc_obs = cal_diag[ck]["gene_icc_cal"]
        sig_obs = cal_diag[ck]["std_psi"]
        dev_power[view] = {
            "observed_cal_icc": project_view(dev_m[n_key], dev_m[g_key], dev_m[m_key], icc_obs, sig_obs),
            "conservative_sensitivity_icc_0_05": project_view(dev_m[n_key], dev_m[g_key], dev_m[m_key], 0.05, sig_obs),
            "conservative_sensitivity_icc_0_10": project_view(dev_m[n_key], dev_m[g_key], dev_m[m_key], 0.10, sig_obs),
        }

    result = {
        "habitat": "#1 RNA Splicing Primary (GTEx v8 4-Tissue SpliceMap — Strict Ensembl Paralog-Free chr1,3,5,7,9)",
        "source_doi": "10.5281/zenodo.6408906 (Wagner et al., Nat. Genet. 2023)",
        "tissues_matched_to_pangolin": TISSUES,
        "min_median_n_qc": MIN_MEDIAN_N,
        "declared_dev_outcomes_not_read": True,
        "declared_vault_outcomes_not_read": True,
        "filter_counts": {
            "strict_paralog_free_genes_chr13579": len(pf_genes),
            "excluded_insample_chrom_rows": excluded_insample,
            "excluded_paralog_or_non_pc_rows": excluded_paralog_or_biotype,
        },
        "manifests": manifest_info,
        "cal_diagnostics_chr1_only": {
            "views": cal_diag,
            "median_cross_tissue_sd_cal": round(float(np.median(cal_tissue_sd)), 5) if cal_tissue_sd else None,
            "cal_5ss_dinuc_top5": dinuc_5_cal.most_common(5),
            "cal_3ss_dinuc_top5": dinuc_3_cal.most_common(5),
        },
        "dev_power_projection_chr3_chr5": dev_power,
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
