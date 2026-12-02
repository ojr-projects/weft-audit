#!/usr/bin/env python3
"""CP0a Steer 19: Map ALL 705 MFASS exons on chr1,3,5,7,9 via GRCh38 coordinates to Ensembl genes
and retrieve exact Ensembl human paralog % identity (evaluating SpliceAI's >=80% paralog threshold,
>=50%, and any Ensembl paralog). Saves deterministic lookup table to data/raw/mfass/ensembl_paralogs_chr13579.tsv.
"""
import csv
import json
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

RAW_MFASS = Path("/home/oliver/code/weft-audit/data/raw/mfass/snv_data_clean.txt")
OUT_TSV = Path("/home/oliver/code/weft-audit/data/raw/mfass/ensembl_paralogs_chr13579.tsv")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_mfass_paralog_audit.json")

TARGET_CHROMS = {"chr1", "chr3", "chr5", "chr7", "chr9"}
BIOMART_URL = "https://www.ensembl.org/biomart/martservice"


def biomart_query(xml: str) -> str:
    url = BIOMART_URL + "?" + urllib.parse.urlencode({"query": xml})
    req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp0a/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp:
        return resp.read().decode("utf-8")


def main():
    # Collect unique MFASS exons + GRCh38 coordinates (ZERO outcome columns read!)
    exons = {}
    with RAW_MFASS.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            chrom = row["chr"].strip()
            if chrom not in TARGET_CHROMS:
                continue
            eid = row["ensembl_id"].strip()
            if eid not in exons and row["start_hg38_0based"].strip() not in ("", "NA"):
                exons[eid] = (chrom, int(row["start_hg38_0based"]), int(row["end_hg38_0based"]))

    print(f"Unique MFASS exons with GRCh38 coords on chr1,3,5,7,9: {len(exons)}", flush=True)

    # Query 1: Fetch ALL Ensembl GRCh38 genes on chromosomes 1,3,5,7,9 (5 fast queries)
    genes_by_chr = defaultdict(list)
    gene_name = {}
    for cnum in ("1", "3", "5", "7", "9"):
        xml = (
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<!DOCTYPE Query>'
            '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" count="" datasetConfigVersion="0.6">'
            '<Dataset name="hsapiens_gene_ensembl" interface="default">'
            f'<Filter name="chromosome_name" value="{cnum}"/>'
            '<Attribute name="ensembl_gene_id"/>'
            '<Attribute name="external_gene_name"/>'
            '<Attribute name="start_position"/>'
            '<Attribute name="end_position"/>'
            '</Dataset></Query>'
        )
        txt = biomart_query(xml)
        for line in txt.splitlines():
            p = line.split("\t")
            if len(p) >= 4 and p[0].startswith("ENSG"):
                gid, gname, s, e = p[0], p[1], int(p[2]), int(p[3])
                genes_by_chr[f"chr{cnum}"].append((s, e, gid))
                gene_name[gid] = gname

    # Map each MFASS exon to overlapping ENSG genes by GRCh38 coordinate
    exon_to_genes = defaultdict(set)
    for eid, (chrom, s, e) in exons.items():
        for gs, ge, gid in genes_by_chr[chrom]:
            if gs <= e and ge >= s:
                exon_to_genes[eid].add(gid)

    mapped_genes = sorted({g for gs in exon_to_genes.values() for g in gs})
    print(f"Mapped {len(exon_to_genes)}/{len(exons)} exons by GRCh38 coords to {len(mapped_genes)} ENSG genes.", flush=True)

    # Query 2: Fetch human paralogs + perc_id for all overlapping ENSG genes
    test_chrom_nums = {"1", "3", "5", "7", "9"}
    train_chrom_nums = {str(c) for c in range(1, 23) if str(c) not in test_chrom_nums} | {"X", "Y"}
    gene_max_train_pid = defaultdict(float)
    gene_has_any_train_paralog = defaultdict(bool)
    gene_train_pchroms = defaultdict(set)

    for i in range(0, len(mapped_genes), 80):
        chunk = ",".join(mapped_genes[i : i + 80])
        xml = (
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<!DOCTYPE Query>'
            '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" count="" datasetConfigVersion="0.6">'
            '<Dataset name="hsapiens_gene_ensembl" interface="default">'
            f'<Filter name="ensembl_gene_id" value="{chunk}"/>'
            '<Attribute name="ensembl_gene_id"/>'
            '<Attribute name="hsapiens_paralog_ensembl_gene"/>'
            '<Attribute name="hsapiens_paralog_chromosome"/>'
            '<Attribute name="hsapiens_paralog_perc_id"/>'
            '<Attribute name="hsapiens_paralog_perc_id_r1"/>'
            '</Dataset></Query>'
        )
        txt = biomart_query(xml)
        for line in txt.splitlines():
            p = line.split("\t")
            if len(p) >= 5 and p[0].startswith("ENSG") and p[1].startswith("ENSG"):
                gid, pid_gene, pchr = p[0], p[1], p[2]
                if pchr in train_chrom_nums:
                    gene_has_any_train_paralog[gid] = True
                    gene_train_pchroms[gid].add(pchr)
                    vals = [float(x) for x in (p[3], p[4]) if x.strip() != ""]
                    if vals:
                        mx = max(vals)
                        if mx > gene_max_train_pid[gid]:
                            gene_max_train_pid[gid] = mx

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    counts = {
        "total_exons": len(exons),
        "mapped_exons": len(exon_to_genes),
        "unmapped_exons": len(exons) - len(exon_to_genes),
        "any_train_paralog": 0,
        "train_paralog_ge_50pct": 0,
        "train_paralog_ge_80pct": 0,
        "free_of_ge_80pct": 0,
        "free_of_ge_50pct": 0,
        "free_of_any_train_paralog": 0,
    }
    with OUT_TSV.open("w", encoding="utf-8", newline="\n") as out:
        out.write("exon_id\tchr\tgene_ids\tgene_names\thas_any_train_paralog\tmax_train_paralog_perc_id\tparalog_train_chroms\n")
        for eid in sorted(exons.keys()):
            chrom = exons[eid][0]
            gids = sorted(exon_to_genes.get(eid, set()))
            gnames = [gene_name.get(g, "") for g in gids if gene_name.get(g, "")]
            has_any = any(gene_has_any_train_paralog[g] for g in gids)
            max_pid = max((gene_max_train_pid[g] for g in gids), default=0.0)
            pchroms = sorted({c for g in gids for c in gene_train_pchroms[g]})
            if has_any:
                counts["any_train_paralog"] += 1
            else:
                if gids:
                    counts["free_of_any_train_paralog"] += 1
            if max_pid >= 50.0:
                counts["train_paralog_ge_50pct"] += 1
            elif gids:
                counts["free_of_ge_50pct"] += 1
            if max_pid >= 80.0:
                counts["train_paralog_ge_80pct"] += 1
            elif gids:
                counts["free_of_ge_80pct"] += 1
            out.write(
                f"{eid}\t{chrom}\t{','.join(gids)}\t{','.join(gnames)}\t"
                f"{int(has_any)}\t{max_pid:.2f}\t{','.join(pchroms)}\n"
            )

    summary = {
        "source": "Ensembl BioMart hsapiens_gene_ensembl (GRCh38 coordinate overlap)",
        "counts": counts,
        "output_tsv": str(OUT_TSV),
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
