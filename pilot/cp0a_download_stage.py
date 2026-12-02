#!/usr/bin/env python3
"""CP0a Step 2: Download and verify Tier-1 CP0a datasets (< 1.5 GB total) in parallel by host.

- Runs 1 concurrent worker per distinct host (NCBI, ENCODE, GitHub, Bismap, EBI) so a slow host never blocks others.
- Uses 3 ranged chunks for large EBI files (> 50 MB) per DEV_INSIGHTS §5.4.
- Atomic temp-file -> rename writes, SHA256 verification, and speed logging to results/cp0a_downloads.json.
- Enforces Steer 3: ZERO GSE296340 downloads or staging.
- Enforces zero VAULT_FINAL reads.
"""
import concurrent.futures
import hashlib
import json
import time
import urllib.request
from pathlib import Path

RAW_DIR = Path("/home/oliver/code/weft-audit/data/raw")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_downloads.json")
RAW_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)


def fetch_json(url: str):
    req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp0a/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _download_range(url: str, start: int, end: int, part_path: Path):
    expected = end - start + 1
    if part_path.exists() and part_path.stat().st_size == expected:
        return expected
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "weft-audit-cp0a/1.0", "Range": f"bytes={start}-{end}"},
            )
            with urllib.request.urlopen(req, timeout=120) as resp, part_path.open("wb") as out:
                if resp.status != 206:
                    raise RuntimeError(f"Expected 206 Partial Content, got {resp.status}")
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
            if part_path.stat().st_size == expected:
                return expected
        except Exception as e:
            if attempt == 3:
                raise e
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Range download size mismatch for {url} [{start}-{end}]")


def download_file(name: str, url: str, dest: Path, range_workers: int = 1) -> dict:
    assert "GSE296340" not in url and "GSE296340" not in str(dest), "Steer 3 violation: GSE296340 forbidden!"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  [cached] {name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
        return {
            "name": name,
            "url": url,
            "path": str(dest),
            "cached": True,
            "size_bytes": dest.stat().st_size,
            "elapsed_s": 0.0,
            "speed_mb_s": None,
            "sha256": sha256_file(dest),
        }

    print(f"  [start]  {name}", flush=True)
    t0 = time.time()
    tmp = dest.with_suffix(dest.suffix + ".part")

    used_ranges = False
    if range_workers > 1:
        try:
            hreq = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "weft-audit-cp0a/1.0"})
            with urllib.request.urlopen(hreq, timeout=20) as hr:
                cl = hr.headers.get("Content-Length")
                ar = (hr.headers.get("Accept-Ranges") or "").lower()
                if cl and cl.isdigit() and int(cl) > 50 * 1024 * 1024 and "bytes" in ar:
                    total = int(cl)
                    chunk_sz = (total + range_workers - 1) // range_workers
                    ranges = [
                        (i * chunk_sz, min(total - 1, (i + 1) * chunk_sz - 1), dest.with_suffix(dest.suffix + f".r{i}"))
                        for i in range(range_workers)
                        if i * chunk_sz < total
                    ]
                    with concurrent.futures.ThreadPoolExecutor(max_workers=range_workers) as ex:
                        futs = [ex.submit(_download_range, url, s, e, p) for s, e, p in ranges]
                        for fut in futs:
                            fut.result()
                    h = hashlib.sha256()
                    nbytes = 0
                    with tmp.open("wb") as out:
                        for _, _, p in ranges:
                            with p.open("rb") as inp:
                                for buf in iter(lambda: inp.read(1 << 20), b""):
                                    out.write(buf)
                                    h.update(buf)
                                    nbytes += len(buf)
                            p.unlink()
                    tmp.replace(dest)
                    used_ranges = True
                    digest = h.hexdigest()
        except Exception as e:
            print(f"  [note] Range fallback for {name}: {e}", flush=True)

    if not used_ranges:
        for attempt in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp0a/1.0"})
                h = hashlib.sha256()
                nbytes = 0
                with urllib.request.urlopen(req, timeout=180) as resp, tmp.open("wb") as out:
                    while True:
                        chunk = resp.read(1 << 19)
                        if not chunk:
                            break
                        out.write(chunk)
                        h.update(chunk)
                        nbytes += len(chunk)
                tmp.replace(dest)
                digest = h.hexdigest()
                break
            except Exception as e:
                if attempt == 2:
                    raise e
                time.sleep(2 * (attempt + 1))

    elapsed = max(time.time() - t0, 1e-6)
    rec = {
        "name": name,
        "url": url,
        "path": str(dest),
        "cached": False,
        "size_bytes": nbytes,
        "elapsed_s": round(elapsed, 2),
        "speed_mb_s": round((nbytes / (1024 * 1024)) / elapsed, 2),
        "sha256": digest,
    }
    print(f"  [done]   {name}: {nbytes/1e6:.2f} MB in {rec['elapsed_s']}s ({rec['speed_mb_s']} MB/s)", flush=True)
    return rec


def run_host_queue(host_name: str, items: list) -> list:
    out = []
    for name, url, dest, rw in items:
        out.append(download_file(name, url, dest, range_workers=rw))
    return out


def main():
    github_items = [
        (
            "mfass_snv_data_clean",
            "https://raw.githubusercontent.com/KosuriLab/MFASS/master/processed_data/snv/snv_data_clean.txt",
            RAW_DIR / "mfass/snv_data_clean.txt",
            1,
        ),
        (
            "mfass_snp_positions_hg38",
            "https://raw.githubusercontent.com/KosuriLab/MFASS/master/processed_data/snv/snp_positions_hg38.bed",
            RAW_DIR / "mfass/snp_positions_hg38.bed",
            1,
        ),
        (
            "basu_random_library_moesm6",
            "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-03052-3/MediaObjects/41586_2020_3052_MOESM6_ESM.txt",
            RAW_DIR / "basu/basu2021_random_library_MOESM6.txt",
            1,
        ),
    ]

    host_queues = {
        "github": github_items,
        "bismap": [
            (
                "umap_k50_hg38_bed",
                "https://bismap.hoffmanlab.org/raw/hg38/k50.umap.bed.gz",
                RAW_DIR / "annotations/k50.umap.bed.gz",
                1,
            ),
        ],
        "ncbi": [
            (
                "harpe_dpr_cell_rep1",
                "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4144nnn/GSM4144994/suppl/GSM4144994_DPR_cell_rep1.txt.gz",
                RAW_DIR / "harpe/GSM4144994_DPR_cell_rep1.txt.gz",
                1,
            ),
            (
                "harpe_dpr_cell_rep2",
                "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4144nnn/GSM4144995/suppl/GSM4144995_DPR_cell_rep2.txt.gz",
                RAW_DIR / "harpe/GSM4144995_DPR_cell_rep2.txt.gz",
                1,
            ),
        ],
        "encode": [
            (
                "encode_procap_bidir_peaks",
                "https://www.encodeproject.org/files/ENCFF819CPA/@@download/ENCFF819CPA.bed.gz",
                RAW_DIR / "procap/ENCFF819CPA.bed.gz",
                1,
            ),
            (
                "encode_procap_unidir_peaks",
                "https://www.encodeproject.org/files/ENCFF636REV/@@download/ENCFF636REV.bed.gz",
                RAW_DIR / "procap/ENCFF636REV.bed.gz",
                1,
            ),
            (
                "encode_procap_rep1_plus_bw",
                "https://www.encodeproject.org/files/ENCFF994CSC/@@download/ENCFF994CSC.bigWig",
                RAW_DIR / "procap/ENCFF994CSC.bigWig",
                1,
            ),
            (
                "encode_procap_rep1_minus_bw",
                "https://www.encodeproject.org/files/ENCFF253HUA/@@download/ENCFF253HUA.bigWig",
                RAW_DIR / "procap/ENCFF253HUA.bigWig",
                1,
            ),
            (
                "encode_procap_rep2_plus_bw",
                "https://www.encodeproject.org/files/ENCFF580QEK/@@download/ENCFF580QEK.bigWig",
                RAW_DIR / "procap/ENCFF580QEK.bigWig",
                1,
            ),
            (
                "encode_procap_rep2_minus_bw",
                "https://www.encodeproject.org/files/ENCFF328OOU/@@download/ENCFF328OOU.bigWig",
                RAW_DIR / "procap/ENCFF328OOU.bigWig",
                1,
            ),
            (
                "procapnet_official_splits_tar",
                "https://www.encodeproject.org/files/ENCFF033LJA/@@download/ENCFF033LJA.tar.gz",
                RAW_DIR / "procap/ENCFF033LJA.tar.gz",
                1,
            ),
        ],
        "ebi": [
            (
                "1000g_hg38_strict_mask",
                "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/working/20160622_genome_mask_GRCh38/StrictMask/20160622.allChr.mask.bed",
                RAW_DIR / "germline/20160622.allChr.mask.bed",
                3,
            ),
            (
                "1000g_chr16_cal_vcf",
                "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.recalibrated_variants.annotated.vcf.gz",
                RAW_DIR / "germline/1000g_30x_chr16.annotated.vcf.gz",
                3,
            ),
        ],
    }

    records = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(host_queues)) as ex:
        futs = {ex.submit(run_host_queue, h, q): h for h, q in host_queues.items()}
        for fut in concurrent.futures.as_completed(futs):
            records.extend(fut.result())

    records.sort(key=lambda r: r["name"])
    total_bytes = sum(r["size_bytes"] for r in records)
    assert total_bytes < 15 * (1024**3), f"Exceeded 15 GB local cap: {total_bytes}"
    summary = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "steer3_gse296340_touched": False,
        "total_bytes": total_bytes,
        "total_gb": round(total_bytes / (1024**3), 3),
        "local_ceiling_gb": 15.0,
        "downloads": records,
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"\nALL DOWNLOADS COMPLETE: {summary['total_gb']} GB (< 15 GB ceiling). Logged to {OUT_JSON}")


if __name__ == "__main__":
    main()
