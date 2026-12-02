#!/usr/bin/env python3
"""CP0a Steer 14 Verification: Parse official ENCODE ProCapNet (ENCSR740IPL / ENCFF033LJA.tar.gz)
7-fold chromosome train/val/test partitions directly from the archive and commit to results/cp0a_procapnet_folds.json.
"""
import hashlib
import json
import tarfile
from collections import defaultdict
from pathlib import Path

TAR_PATH = Path("/home/oliver/code/weft-audit/data/raw/procap/ENCFF033LJA.tar.gz")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_procapnet_folds.json")
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    members_info = []
    fold_chroms = defaultdict(dict)
    with tarfile.open(TAR_PATH, "r:gz") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            members_info.append({"name": m.name, "size": m.size})
            # Extract chromosome sets from any bed/tsv/json/txt files inside
            if m.name.endswith((".bed", ".tsv", ".txt", ".json", ".narrowPeak")) and m.size < 20_000_000:
                f = tf.extractfile(m)
                if f is None:
                    continue
                if m.name.endswith(".json"):
                    try:
                        fold_chroms[m.name] = json.loads(f.read().decode("utf-8"))
                    except Exception:
                        pass
                else:
                    chroms = set()
                    n_lines = 0
                    for raw in f:
                        line = raw.decode("utf-8", errors="ignore").strip()
                        if not line or line.startswith("#"):
                            continue
                        n_lines += 1
                        c = line.split("\t")[0]
                        if c.startswith("chr"):
                            chroms.add(c)
                    fold_chroms[m.name] = {
                        "n_lines": n_lines,
                        "chroms": sorted(chroms),
                    }

    res = {
        "source": "ENCODE ENCSR740IPL / ENCFF033LJA.tar.gz",
        "sha256": sha256_file(TAR_PATH),
        "n_members": len(members_info),
        "members": members_info[:40],
        "parsed_splits": dict(fold_chroms),
    }
    OUT_JSON.write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2)[:4000])


if __name__ == "__main__":
    main()
