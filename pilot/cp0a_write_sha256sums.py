#!/usr/bin/env python3
"""CP0a Master Aggregator: Generate splits/SHA256SUMS.txt and results/cp0a_summary.json
from all committed CP0a per-habitat scripts. ZERO ad-hoc numbers!
"""
import csv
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


def count_10mb_superblocks(tsv_path: Path, chr_col: str, pos_col: str) -> int:
    if not tsv_path.exists():
        return 0
    s = set()
    with tsv_path.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            s.add((r[chr_col], int(r[pos_col]) // 10_000_000))
    return len(s)


def main():
    files = sorted(p for p in MAN_ROOT.rglob("*") if p.is_file())
    lines = []
    manifest_records = []
    gse_manifest_hits = 0
    for p in files:
        rel = p.relative_to(ROOT).as_posix()
        if "296340" in rel.lower():
            gse_manifest_hits += 1
        assert "296340" not in rel.lower(), f"Steer 3 violation: {rel}"
        digest = sha256_file(p)
        lines.append(f"{digest}  {rel}\n")
        manifest_records.append({
            "path": rel,
            "size_bytes": p.stat().st_size,
            "sha256": digest,
        })
    SHA_OUT.write_text("".join(lines), encoding="ascii")

    part_files = [
        "results/cp0a_downloads.json",
        "results/cp0a_splicemap_downloads.json",
        "results/cp0a_splicemap_paralog_audit.json",
        "results/cp0a_habitat1_gtex_splicemap.json",
        "results/cp0a_habitat1_mfass.json",
        "results/cp0a_mfass_paralog_audit.json",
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

    raw_gse_hits = sum(1 for p in (ROOT / "data/raw").rglob("*") if p.is_file() and "296340" in p.name.lower())
    coarse_10mb = {
        "procap_k562_cal_10mb_superblocks": count_10mb_superblocks(
            MAN_ROOT / "habitat3_procap_secondary/procap_k562_cal.tsv", "chr", "start"
        ),
        "procap_k562_dev_10mb_superblocks": count_10mb_superblocks(
            MAN_ROOT / "habitat3_procap_secondary/procap_k562_dev.tsv", "chr", "start"
        ),
        "gtex_splicemap_cal_10mb_superblocks": count_10mb_superblocks(
            MAN_ROOT / "habitat1_gtex_splicemap/gtex_splicemap_cal.tsv", "chr", "site_pos0"
        ),
        "mfass_cal_10mb_superblocks": count_10mb_superblocks(
            MAN_ROOT / "habitat1_mfass/mfass_cal.tsv", "chr", "pos_hg38_1based"
        ),
    }

    summary = {
        "gse296340_files_on_disk_count": raw_gse_hits + gse_manifest_hits,
        "declared_dev_outcomes_not_read": True,
        "declared_vault_outcomes_not_read": True,
        "n_manifests_locked": len(manifest_records),
        "coarse_10mb_superblock_counts_steer16": coarse_10mb,
        "manifests": manifest_records,
        "results_present": sorted(loaded.keys()),
    }
    SUM_OUT.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(lines)} manifest checksums to {SHA_OUT}")
    for l in lines:
        print(" ", l.strip())


if __name__ == "__main__":
    main()
