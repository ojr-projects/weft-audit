#!/usr/bin/env python3
"""CP0a Habitat #1 (GTEx v8 SpliceMap, Zenodo DOI 10.5281/zenodo.6408906):
Download the 4 Pangolin-matched human tissue SpliceMaps (Brain_Cortex, Heart_Left_Ventricle,
Liver, Testis; both psi5 and psi3, hg38; ~112 MiB total) in parallel with SHA256 & speed logging.
"""
import gzip
import hashlib
import json
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

OUT_DIR = Path("/home/oliver/code/weft-audit/data/raw/splicemap")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_splicemap_downloads.json")
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

FILES = [
    ("Brain_Cortex_splicemap_psi5.csv.gz", "https://zenodo.org/api/records/6408906/files/Brain_Cortex_splicemap_psi5_method=kn_event_filter=median_cutoff.csv.gz/content"),
    ("Brain_Cortex_splicemap_psi3.csv.gz", "https://zenodo.org/api/records/6408906/files/Brain_Cortex_splicemap_psi3_method=kn_event_filter=median_cutoff.csv.gz/content"),
    ("Heart_Left_Ventricle_splicemap_psi5.csv.gz", "https://zenodo.org/api/records/6408906/files/Heart_Left_Ventricle_splicemap_psi5_method=kn_event_filter=median_cutoff.csv.gz/content"),
    ("Heart_Left_Ventricle_splicemap_psi3.csv.gz", "https://zenodo.org/api/records/6408906/files/Heart_Left_Ventricle_splicemap_psi3_method=kn_event_filter=median_cutoff.csv.gz/content"),
    ("Liver_splicemap_psi5.csv.gz", "https://zenodo.org/api/records/6408906/files/Liver_splicemap_psi5_method=kn_event_filter=median_cutoff.csv.gz/content"),
    ("Liver_splicemap_psi3.csv.gz", "https://zenodo.org/api/records/6408906/files/Liver_splicemap_psi3_method=kn_event_filter=median_cutoff.csv.gz/content"),
    ("Testis_splicemap_psi5.csv.gz", "https://zenodo.org/api/records/6408906/files/Testis_splicemap_psi5_method=kn_event_filter=median_cutoff.csv.gz/content"),
    ("Testis_splicemap_psi3.csv.gz", "https://zenodo.org/api/records/6408906/files/Testis_splicemap_psi3_method=kn_event_filter=median_cutoff.csv.gz/content"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_valid_gzip(path: Path) -> bool:
    if not path.exists() or path.stat().st_size < 1_000_000:
        return False
    try:
        with gzip.open(path, "rb") as f:
            while f.read(1 << 20):
                pass
        return True
    except Exception:
        return False


def fetch_one(item):
    name, url = item
    dest = OUT_DIR / name
    if is_valid_gzip(dest):
        sz = dest.stat().st_size
        return {
            "file": name,
            "url": url,
            "status": "cached",
            "size_bytes": sz,
            "size_mib": round(sz / (1024 * 1024), 3),
            "sha256": sha256_file(dest),
        }
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(3):
        t0 = time.time()
        req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp0a"})
        with urllib.request.urlopen(req, timeout=600) as resp, tmp.open("wb") as out:
            expected = resp.headers.get("Content-Length")
            while True:
                chunk = resp.read(1 << 20)
                if not chunk:
                    break
                out.write(chunk)
        sz = tmp.stat().st_size
        if expected and sz != int(expected):
            print(f"  Retry {attempt+1} for {name}: got {sz} != expected {expected}", flush=True)
            continue
        if not is_valid_gzip(tmp):
            print(f"  Retry {attempt+1} for {name}: gzip integrity check failed", flush=True)
            continue
        tmp.replace(dest)
        dt = time.time() - t0
        mbps = (sz / (1024 * 1024)) / max(dt, 1e-6)
        print(f"  Downloaded {name}: {sz/(1024*1024):.2f} MiB in {dt:.1f}s ({mbps:.2f} MiB/s)", flush=True)
        return {
            "file": name,
            "url": url,
            "status": "downloaded",
            "size_bytes": sz,
            "size_mib": round(sz / (1024 * 1024), 3),
            "elapsed_s": round(dt, 2),
            "speed_mib_s": round(mbps, 3),
            "sha256": sha256_file(dest),
        }
    raise RuntimeError(f"Failed to download valid gzip for {name} after 3 attempts")


def main():
    print("Downloading 4 Pangolin-matched GTEx v8 SpliceMap tissues (psi5 + psi3) in parallel...", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=4) as ex:
        rows = list(ex.map(fetch_one, FILES))
    tot = sum(r["size_bytes"] for r in rows)
    out = {
        "source": "Zenodo DOI 10.5281/zenodo.6408906 (Wagner et al., Nat. Genet. 2023, GTEx v8 SpliceMap hg38)",
        "n_files": len(rows),
        "total_bytes": tot,
        "total_mib": round(tot / (1024 * 1024), 2),
        "wall_seconds": round(time.time() - t0, 2),
        "files": rows,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"DONE: {len(rows)} files, {out['total_mib']} MiB in {out['wall_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
