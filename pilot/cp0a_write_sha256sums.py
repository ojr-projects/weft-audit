#!/usr/bin/env python3
"""CP0a Master Aggregator: Generate splits/SHA256SUMS.txt and results/cp0a_summary.json
from all committed CP0a per-habitat scripts. ZERO ad-hoc numbers!
"""
import hashlib
import json
from pathlib import Path

ROOT = Path("/home/oliver/code/weft-audit")
MAN_ROOT = ROOT / "splits/manifests"
SHA_OUT = ROOT / "splits/SHA256SUMS.txt"
SUM_OUT = ROOT / "results/cp0a_summary.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    files = sorted(p for p in MAN_ROOT.rglob("*") if p.is_file())
    lines = []
    manifest_records = []
    for p in files:
        rel = p.relative_to(ROOT).as_posix()
        assert "GSE296340" not in rel and "gse296340" not in rel, f"Steer 3 violation: {rel}"
        digest = sha256_file(p)
        lines.append(f"{digest}  {rel}\n")
        manifest_records.append({
            "path": rel,
            "size_bytes": p.stat().st_size,
            "sha256": digest,
        })
    SHA_OUT.write_text("".join(lines), encoding="ascii")

    # Load per-habitat JSON outputs
    part_files = [
        "results/cp0a_habitat1_mfass.json",
        "results/cp0a_habitat2_germline.json",
        "results/cp0a_habitat3_harpe.json",
        "results/cp0a_habitat5b_basu.json",
        "results/cp0a_secondary_procap_and_decoys.json",
        "results/cp0a_procapnet_folds.json",
    ]
    loaded = {}
    for pf in part_files:
        fp = ROOT / pf
        if fp.exists():
            loaded[pf] = json.loads(fp.read_text(encoding="utf-8"))

    summary = {
        "steer3_gse296340_touched": False,
        "dev_outcomes_inspected": False,
        "vault_outcomes_inspected": False,
        "n_manifests_locked": len(manifest_records),
        "manifests": manifest_records,
        "results_present": sorted(loaded.keys()),
    }
    SUM_OUT.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(lines)} manifest checksums to {SHA_OUT}")
    for l in lines:
        print(" ", l.strip())


if __name__ == "__main__":
    main()
