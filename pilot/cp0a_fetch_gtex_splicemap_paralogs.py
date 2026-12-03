#!/usr/bin/env python3
"""CP0a Habitat #1 (GTEx v8 SpliceMap): Fetch Ensembl release 116 BioMart GRCh38 paralog table for ALL
protein-coding genes on SpliceAI/Pangolin held-out chromosomes (chr1, chr3, chr5, chr7, chr9).

Strict paralog-exclusion rule matching Jaganathan et al. (2019) & Zeng & Li (2022):
any gene on chr1,3,5,7,9 having ANY Ensembl human paralog on a training chromosome
(chr2,4,6,8,10-22,X,Y) is flagged has_any_train_paralog = 1 and excluded from all splits.
"""
import json
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

OUT_TSV = Path("/home/oliver/code/weft-audit/data/raw/splicemap/ensembl_chr13579_protein_coding_paralogs.tsv")
OUT_JSON = Path("/home/oliver/code/weft-audit/results/cp0a_splicemap_paralog_audit.json")
OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

TEST_CHROMS = {"1", "3", "5", "7", "9"}
TRAIN_CHROMS = {str(c) for c in range(2, 23, 2)} | {"11", "13", "15", "17", "19", "21", "X", "Y"}
BIOMART_URL = "https://www.ensembl.org/biomart/martservice"


def query_biomart(xml_query: str) -> list:
    url = f"{BIOMART_URL}?query={urllib.parse.quote(xml_query)}"
    req = urllib.request.Request(url, headers={"User-Agent": "weft-audit-cp0a"})
    with urllib.request.urlopen(req, timeout=180) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    assert not text.lstrip().startswith("Query ERROR"), f"BioMart error: {text[:300]}"
    return [line.split("\t") for line in text.splitlines() if line.strip()]


def main():
    print("Query 1/2: Fetching all GRCh38 protein-coding genes on chr1,3,5,7,9 from Ensembl BioMart...", flush=True)
    xml_genes = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<!DOCTYPE Query>'
        '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" datasetConfigVersion="0.6">'
        '<Dataset name="hsapiens_gene_ensembl" interface="default">'
        '<Filter name="chromosome_name" value="1,3,5,7,9"/>'
        '<Filter name="biotype" value="protein_coding"/>'
        '<Attribute name="ensembl_gene_id"/>'
        '<Attribute name="chromosome_name"/>'
        '<Attribute name="external_gene_name"/>'
        '</Dataset></Query>'
    )
    gene_rows = query_biomart(xml_genes)
    genes = {}
    for row in gene_rows:
        if len(row) >= 2 and row[1] in TEST_CHROMS:
            genes[row[0]] = (row[1], row[2] if len(row) > 2 else "")
    print(f"  Retrieved {len(genes):,} protein-coding genes on chr1,3,5,7,9", flush=True)

    print("Query 2/2: Fetching Ensembl human paralogs for chr1,3,5,7,9 protein-coding genes...", flush=True)
    xml_para = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<!DOCTYPE Query>'
        '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" datasetConfigVersion="0.6">'
        '<Dataset name="hsapiens_gene_ensembl" interface="default">'
        '<Filter name="chromosome_name" value="1,3,5,7,9"/>'
        '<Filter name="biotype" value="protein_coding"/>'
        '<Attribute name="ensembl_gene_id"/>'
        '<Attribute name="hsapiens_paralog_ensembl_gene"/>'
        '<Attribute name="hsapiens_paralog_chromosome"/>'
        '<Attribute name="hsapiens_paralog_perc_id"/>'
        '</Dataset></Query>'
    )
    para_rows = query_biomart(xml_para)
    train_paralogs = defaultdict(list)
    for row in para_rows:
        if len(row) < 4:
            continue
        gid, pgid, pchr, ppid = row[0], row[1], row[2], row[3]
        if gid in genes and pgid and pchr in TRAIN_CHROMS:
            pid = float(ppid) if ppid else 0.0
            train_paralogs[gid].append((pgid, pchr, pid))

    counts_by_chrom = {}
    with OUT_TSV.open("w", encoding="utf-8", newline="\n") as out:
        out.write("ensembl_gene_id\tchr\tgene_name\thas_any_train_paralog\tn_train_paralogs\tmax_train_paralog_perc_id\n")
        for gid in sorted(genes.keys()):
            ch, name = genes[gid]
            plist = train_paralogs.get(gid, [])
            has_any = 1 if plist else 0
            max_pid = max((x[2] for x in plist), default=0.0)
            out.write(f"{gid}\tchr{ch}\t{name}\t{has_any}\t{len(plist)}\t{max_pid:.2f}\n")
            cdict = counts_by_chrom.setdefault(f"chr{ch}", {"total_pc_genes": 0, "paralog_free_genes": 0, "excluded_paralog_genes": 0})
            cdict["total_pc_genes"] += 1
            if has_any:
                cdict["excluded_paralog_genes"] += 1
            else:
                cdict["paralog_free_genes"] += 1

    tot = len(genes)
    free = sum(v["paralog_free_genes"] for v in counts_by_chrom.values())
    summary = {
        "source": "Ensembl BioMart hsapiens_gene_ensembl (GRCh38 protein_coding)",
        "test_chroms": ["chr1", "chr3", "chr5", "chr7", "chr9"],
        "total_protein_coding_genes": tot,
        "strict_paralog_free_genes": free,
        "excluded_train_paralog_genes": tot - free,
        "by_chrom": counts_by_chrom,
        "output_tsv": str(OUT_TSV),
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
