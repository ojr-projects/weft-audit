#!/usr/bin/env python3
"""CP0b Asset Stager: Fetch ENCODE K562 PRO-cap Rep 2 bigWigs (for Suite 2 REAL NB null)
and Pangolin v1.0.1 weights (for Steer 21(b) CAL-only score DEFF & Suite 7a REAL model-swap).
Strictly zero DEV/VAULT_FINAL access; zero GSE296340 files.
"""
import hashlib
import json
import subprocess
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path("/home/oliver/code/weft-audit")
PROCAP_DIR = ROOT / "data/raw/procap"
PANGOLIN_DIR = ROOT / "data/raw/models/pangolin"
OUT_JSON = ROOT / "results/cp0b_staged_assets.json"
PROCAP_DIR.mkdir(parents=True, exist_ok=True)
PANGOLIN_DIR.parent.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

ENCODE_FILES = [
    ("ENCFF580QEK.bigWig", "https://www.encodeproject.org/files/ENCFF580QEK/@@download/ENCFF580QEK.bigWig"),
    ("ENCFF328OOU.bigWig", "https://www.encodeproject.org/files/ENCFF328OOU/@@download/ENCFF328OOU.bigWig"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_bigwig(item):
    name, url = item
    dest = PROCAP_DIR / name
    if dest.exists() and dest.stat().st_size > 10_000_000:
        return {"file": str(dest.relative_to(ROOT)), "status": "cached", "size_bytes": dest.stat().st_size, "sha256": sha256_file(dest)}
    tmp = dest.with_suffix(".bigWig.part")
    t0 = time.time()
    req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp0b"})
    with urllib.request.urlopen(req, timeout=600) as resp, tmp.open("wb") as out:
        expected = resp.headers.get("Content-Length")
        while True:
            chunk = resp.read(1 << 18)
            if not chunk:
                break
            out.write(chunk)
    sz = tmp.stat().st_size
    if expected and sz != int(expected):
        raise RuntimeError(f"Truncated {name}: {sz} != {expected}")
    tmp.replace(dest)
    dt = time.time() - t0
    print(f"  Downloaded {name}: {sz/1e6:.2f} MB in {dt:.1f}s ({sz/1e6/max(dt,1e-6):.2f} MB/s)", flush=True)
    return {"file": str(dest.relative_to(ROOT)), "status": "downloaded", "size_bytes": sz, "elapsed_s": round(dt, 2), "sha256": sha256_file(dest)}


def stage_pangolin():
    if (PANGOLIN_DIR / "pangolin/models").exists() and any((PANGOLIN_DIR / "pangolin/models").glob("final.*")):
        models = sorted((PANGOLIN_DIR / "pangolin/models").glob("final.*"))
        return {"status": "cached", "n_weights": len(models), "total_bytes": sum(p.stat().st_size for p in models)}
    t0 = time.time()
    if PANGOLIN_DIR.exists():
        subprocess.run(["rm", "-rf", str(PANGOLIN_DIR)], check=True)
    # Try fast GitHub clone first
    subprocess.run(
        ["git", "clone", "--depth", "1", "https://github.com/tkzeng/Pangolin.git", str(PANGOLIN_DIR)],
        check=True,
    )
    models = sorted((PANGOLIN_DIR / "pangolin/models").glob("final.*"))
    tot = sum(p.stat().st_size for p in models)
    print(f"  Cloned Pangolin: {len(models)} weight files ({tot/1e6:.2f} MB) in {time.time()-t0:.1f}s", flush=True)
    return {"status": "cloned", "n_weights": len(models), "total_bytes": tot, "elapsed_s": round(time.time() - t0, 2)}


def main():
    print("Staging CP0b assets (ENCODE Rep 2 bigWigs + Pangolin weights)...", flush=True)
    with ThreadPoolExecutor(max_workers=3) as ex:
        f_bw = [ex.submit(download_bigwig, item) for item in ENCODE_FILES]
        f_pg = ex.submit(stage_pangolin)
        bw_res = [f.result() for f in f_bw]
        pg_res = f_pg.result()
    out = {"encode_procap_rep2": bw_res, "pangolin": pg_res}
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
