#!/usr/bin/env python3
"""CP0a Step 1: Probe live download URLs, sizes, and metadata for Tier-1 datasets.

ZERO estimator code, ZERO VAULT_FINAL data reads, ZERO GSE296340 access (Steer 3).
"""
import json
import os
import re
import time
import urllib.request
from pathlib import Path

OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_live_access_probe.json")
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)


def fetch_json(url: str, timeout: int = 20):
    req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp0a/1.0"})
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode("utf-8"))
        return {"status": resp.status, "elapsed_s": round(time.time() - t0, 2), "data": data}


def fetch_text(url: str, timeout: int = 20):
    req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp0a/1.0"})
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        txt = resp.read().decode("utf-8", errors="replace")
        return {"status": resp.status, "elapsed_s": round(time.time() - t0, 2), "text": txt}


def head_url(url: str, timeout: int = 20):
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "weft-audit-cp0a/1.0"})
    t0 = time.time()
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return {
                "ok": True,
                "status": resp.status,
                "url": resp.geturl(),
                "content_length_bytes": int(cl) if cl and cl.isdigit() else None,
                "elapsed_s": round(time.time() - t0, 2),
            }
    except Exception as e:
        return {"ok": False, "url": url, "error": str(e)}


def main():
    report = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "steer3_gse296340_touched": False,
        "probes": {},
    }

    # 1. Habitat #1: MFASS (KosuriLab/MFASS)
    try:
        r = fetch_json("https://api.github.com/repos/KosuriLab/MFASS/contents/processed_data/snv")
        files = [
            {"name": x["name"], "size": x["size"], "download_url": x["download_url"]}
            for x in r["data"]
            if isinstance(x, dict)
        ]
        report["probes"]["mfass_github_snv"] = {"ok": True, "elapsed_s": r["elapsed_s"], "files": files}
    except Exception as e:
        report["probes"]["mfass_github_snv"] = {"ok": False, "error": str(e)}

    # 2. Habitat #2: 1000G 30x chr16 CAL + strict mask + umap k50
    urls_h2 = {
        "1000g_chr16_nygc_annotated": (
            "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
            "1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
            "1kGP_high_coverage_Illumina.chr16.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
        ),
        "1000g_chr16_nygc_2020_annotated": (
            "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
            "1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/"
            "20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.recalibrated_variants.annotated.vcf.gz"
        ),
        "1000g_hg38_strict_mask": (
            "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
            "1000_genomes_project/working/20160622_genome_mask_GRCh38/"
            "StrictMask/20160622.allChr.mask.bed"
        ),
        "umap_k50_hg38": "https://bismap.hoffmanlab.org/raw/hg38/k50.umap.bed.gz",
        "umap_k50_hg38_bw": "https://hgdownload.soe.ucsc.edu/gbdb/hg38/hoffmanMappability/k50.Umap.MultiTrackMappability.bw",
    }
    report["probes"]["habitat2_urls"] = {k: head_url(v) for k, v in urls_h2.items()}

    # 3. Habitat #3: HARPE DPR (GEO GSE139635) + ENCODE K562 PRO-cap (ENCSR261KBX) + ProCapNet (ENCSR740IPL)
    try:
        r = fetch_text("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE139nnn/GSE139635/suppl/")
        hrefs = re.findall(r'href="([^"]+)"', r["text"])
        files = [h for h in hrefs if not h.startswith("/") and not h.startswith("?") and h != "../"]
        report["probes"]["harpe_gse139635_suppl"] = {"ok": True, "elapsed_s": r["elapsed_s"], "files": files}
    except Exception as e:
        report["probes"]["harpe_gse139635_suppl"] = {"ok": False, "error": str(e)}

    try:
        r = fetch_json("https://www.encodeproject.org/experiments/ENCSR261KBX/?format=json")
        d = r["data"]
        files = []
        for f in d.get("files", []):
            if f.get("assembly") == "GRCh38" and f.get("status") == "released" and f.get("file_format") in ("bigWig", "bed", "tsv"):
                files.append({
                    "accession": f.get("accession"),
                    "format": f.get("file_format"),
                    "output_type": f.get("output_type"),
                    "reps": f.get("biological_replicates"),
                    "size_bytes": f.get("file_size"),
                    "href": "https://www.encodeproject.org" + f.get("href", ""),
                })
        report["probes"]["encode_encsr261kbx_procap"] = {"ok": True, "elapsed_s": r["elapsed_s"], "files": files}
    except Exception as e:
        report["probes"]["encode_encsr261kbx_procap"] = {"ok": False, "error": str(e)}

    try:
        r = fetch_json("https://www.encodeproject.org/annotations/ENCSR740IPL/?format=json")
        d = r["data"]
        files = [
            {
                "accession": f.get("accession"),
                "format": f.get("file_format"),
                "output_type": f.get("output_type"),
                "size_bytes": f.get("file_size"),
                "href": "https://www.encodeproject.org" + f.get("href", ""),
            }
            for f in d.get("files", [])
            if f.get("status") == "released"
        ]
        report["probes"]["encode_encsr740ipl_procapnet"] = {"ok": True, "elapsed_s": r["elapsed_s"], "files": files[:15]}
    except Exception as e:
        report["probes"]["encode_encsr740ipl_procapnet"] = {"ok": False, "error": str(e)}

    # 4. Habitat #5B: Basu 2021 Loop-seq Random Library (via jipingw/DNAcycP or Nature supp)
    for repo_path in [
        "jipingw/DNAcycP/contents",
        "jipingw/DNAcycP2-Python/contents",
        "jipingw/DNAcycP2/contents",
    ]:
        try:
            r = fetch_json(f"https://api.github.com/repos/{repo_path}")
            items = [
                {"name": x["name"], "type": x["type"], "size": x.get("size")}
                for x in r["data"]
                if isinstance(x, dict)
            ]
            report["probes"][repo_path] = {"ok": True, "items": items}
        except Exception as e:
            report["probes"][repo_path] = {"ok": False, "error": str(e)}

    # 5. Local shared cache inventory (sizes only, zero data reading)
    local_files = [
        "/home/oliver/data/weft_shared/hg38.fa.gz",
        "/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz",
        "/home/oliver/code/WEFT/data/germline/1000g_30x_chr18.annotated.vcf.gz",
        "/home/oliver/code/WEFT/data/germline/1000g_30x_chr20.annotated.vcf.gz",
        "/home/oliver/code/WEFT/data/germline/1000g_30x_chr22.annotated.vcf.gz",
        "/home/oliver/code/WEFT/data/germline/AdamsEA_Bayer_model_data/NFE_min_ac_2/ODD.nfe_min_ac_2.nc_accessibility_mask.summary_json_converted.csv",
        "/home/oliver/code/WEFT/data/germline/roulette_chr22.tsv.gz",
        "/home/oliver/code/WEFT/data/spliceai_bench/hard5chrom_5ss_scored.tsv.gz",
        "/home/oliver/code/WEFT/data/spliceai_bench/hard5chrom_3ss_scored.tsv.gz",
        "/home/oliver/code/WEFT/data/wong2018_loci/psi_9nt.txt",
    ]
    report["local_cache"] = {
        p: {"exists": os.path.exists(p), "size_bytes": os.path.getsize(p) if os.path.exists(p) else None}
        for p in local_files
    }

    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2)[:4000])
    print(f"\nSaved full probe to {OUT_JSON}")


if __name__ == "__main__":
    main()
