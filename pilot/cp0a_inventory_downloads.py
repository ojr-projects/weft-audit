#!/usr/bin/env python3
"""CP0a Steer 20: Programmatically inventory all staged files in data/raw/ and write results/cp0a_downloads.json.

Derives total disk bytes and GSE296340 file count directly from the filesystem (zero hard-coded flags).
"""
import hashlib
import json
import time
from pathlib import Path

ROOT = Path("/home/oliver/code/weft-audit")
RAW_DIR = ROOT / "data/raw"
OUT_JSON = ROOT / "results/cp0a_downloads.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    files = sorted(p for p in RAW_DIR.rglob("*") if p.is_file())
    records = []
    total_bytes = 0
    gse296340_hits = []
    for p in files:
        rel = p.relative_to(ROOT).as_posix()
        sz = p.stat().st_size
        total_bytes += sz
        if "296340" in rel.lower():
            gse296340_hits.append(rel)
        records.append({
            "path": rel,
            "size_bytes": sz,
            "size_mb": round(sz / (1024 * 1024), 3),
            "sha256": sha256_file(p),
        })

    summary = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "n_files_on_disk": len(records),
        "total_bytes": total_bytes,
        "total_mib": round(total_bytes / (1024 * 1024), 2),
        "total_gb": round(total_bytes / (1024 ** 3), 3),
        "local_ceiling_gb": 15.0,
        "gse296340_files_on_disk_count": len(gse296340_hits),
        "deferred_to_cp0b_start": [
            "ENCFF580QEK.bigWig (17.0 MB, ENCODE K562 PRO-cap Rep 2 plus, 200 OK in cp0a_live_access_probe.json)",
            "ENCFF328OOU.bigWig (16.8 MB, ENCODE K562 PRO-cap Rep 2 minus, 200 OK in cp0a_live_access_probe.json)",
        ],
        "files": records,
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Inventoried {len(records)} files ({summary['total_mib']} MiB / {summary['total_gb']} GB); GSE296340 count = {len(gse296340_hits)}")


if __name__ == "__main__":
    main()
