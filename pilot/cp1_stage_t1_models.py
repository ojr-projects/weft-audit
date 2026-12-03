#!/usr/bin/env python3
"""CP1-T1 Model Stager: Download & record commit hashes / SHA256s for Tier-1 local models:
  - Habitat #3: ProCapNet (ENCODE ENCFF976FHE models tarball + kundajelab/ProCapNet) & Puffin (jzhoulab/puffin)
  - Control #5B: DNAcycP (jipingw/DNAcycP) & DNAcycP2 (jipingw/DNAcycP2-Python)
Strictly model code/weights ONLY; zero held-out dataset access.
"""
import hashlib
import json
import subprocess
import tarfile
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path("/home/oliver/code/weft-audit")
MOD_DIR = ROOT / "data/raw/models"
OUT_JSON = ROOT / "results/cp1_staged_t1_models.json"
MOD_DIR.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_clone(name: str, url: str) -> dict:
    dest = MOD_DIR / name
    if (dest / ".git").exists():
        commit = subprocess.check_output(["git", "-C", str(dest), "rev-parse", "HEAD"], text=True).strip()
        return {"name": name, "status": "cached", "git_commit": commit}
    t0 = time.time()
    if dest.exists():
        subprocess.run(["rm", "-rf", str(dest)], check=True)
    subprocess.run(["git", "clone", "--depth", "1", url, str(dest)], check=True)
    commit = subprocess.check_output(["git", "-C", str(dest), "rev-parse", "HEAD"], text=True).strip()
    dt = round(time.time() - t0, 2)
    print(f"  Cloned {name} ({commit[:8]}) in {dt}s", flush=True)
    return {"name": name, "status": "cloned", "git_commit": commit, "elapsed_s": dt}


def _resolve_redirect_and_size(url: str) -> tuple[str, int]:
    req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp1", "Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        final_url = resp.geturl()
        cr = resp.headers.get("Content-Range", "")
        if "/" in cr:
            total = int(cr.split("/")[-1])
        else:
            total = int(resp.headers.get("Content-Length", "0"))
    return final_url, total


def _download_range(url: str, start: int, end: int, retries: int = 5) -> bytes:
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "weft-audit-cp1", "Range": f"bytes={start}-{end}"},
            )
            with urllib.request.urlopen(req, timeout=180) as resp:
                data = resp.read()
                if len(data) == (end - start + 1):
                    return data
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.0 + attempt)
    raise RuntimeError(f"Failed range {start}-{end}")


def fetch_procapnet_weights() -> dict:
    dest = MOD_DIR / "procapnet_weights/ENCFF976FHE.tar.gz"
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = "https://www.encodeproject.org/files/ENCFF976FHE/@@download/ENCFF976FHE.tar.gz"
    if dest.exists() and dest.stat().st_size > 150_000_000:
        status = "cached"
        dt = 0.0
    else:
        t0 = time.time()
        final_url, total_size = _resolve_redirect_and_size(url)
        print(f"  Resolved ENCFF976FHE.tar.gz: {total_size / 1e6:.2f} MB; launching 16 parallel 1-MB Range workers...", flush=True)
        chunk_sz = 1 * 1024 * 1024  # 1 MB chunks
        ranges = [(s, min(s + chunk_sz - 1, total_size - 1)) for s in range(0, total_size, chunk_sz)]
        tmp = dest.with_suffix(".part")
        done_bytes = 0
        done_cnt = 0
        with tmp.open("wb") as out:
            out.truncate(total_size)
            with ThreadPoolExecutor(max_workers=16) as ex:
                fut_map = {ex.submit(_download_range, final_url, s, e): (s, e) for s, e in ranges}
                for fut in as_completed(fut_map):
                    s, e = fut_map[fut]
                    buf = fut.result()
                    out.seek(s)
                    out.write(buf)
                    done_bytes += len(buf)
                    done_cnt += 1
                    if done_cnt in (1, 5, 10) or done_cnt % 20 == 0 or done_cnt == len(ranges):
                        rate = done_bytes / max(time.time() - t0, 1e-3) / 1e6
                        print(f"    {done_cnt}/{len(ranges)} chunks ({done_bytes/1e6:.1f}/{total_size/1e6:.1f} MB, {rate:.2f} MB/s)", flush=True)
        tmp.replace(dest)
        status = "downloaded"
        dt = round(time.time() - t0, 2)
        print(f"  Downloaded ENCFF976FHE.tar.gz ({dest.stat().st_size/1e6:.1f} MB) in {dt}s", flush=True)
    # Extract fold_3 weights if not already extracted
    ext_dir = dest.parent / "extracted"
    if not ext_dir.exists():
        ext_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(dest, "r:gz") as tf:
            tf.extractall(ext_dir)
    files = sorted(str(p.relative_to(ext_dir)) for p in ext_dir.rglob("*") if p.is_file())
    return {
        "file": str(dest.relative_to(ROOT)),
        "status": status,
        "size_bytes": dest.stat().st_size,
        "sha256": sha256_file(dest),
        "elapsed_s": dt,
        "n_extracted_files": len(files),
        "sample_files": files[:15],
    }


def main():
    print("Staging CP1-T1 local models (ProCapNet, Puffin, DNAcycP, DNAcycP2)...", flush=True)
    repos = [
        ("procapnet", "https://github.com/kundajelab/ProCapNet.git"),
        ("puffin", "https://github.com/jzhoulab/puffin.git"),
        ("dnacycp", "https://github.com/jipingw/DNAcycP.git"),
        ("dnacycp2", "https://github.com/jipingw/DNAcycP2-Python.git"),
    ]
    with ThreadPoolExecutor(max_workers=5) as ex:
        f_repos = [ex.submit(git_clone, n, u) for n, u in repos]
        f_pcn = ex.submit(fetch_procapnet_weights)
        res_repos = [f.result() for f in f_repos]
        res_pcn = f_pcn.result()
    out = {"repos": res_repos, "procapnet_weights": res_pcn}
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
