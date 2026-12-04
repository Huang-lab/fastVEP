#!/usr/bin/env python3
"""How a GENCODE GFF3 names its genes, against Ensembl's GFF3 of the same release, and what Ensembl VEP
and fastVEP write for those names (#199).

    census   GENCODE.gff3[.gz] ENSEMBL.gff3[.gz]
        For the genes both files hold (matched on the gene id without its version): how many have a
        `gene_name` equal to Ensembl's `Name`, how many have the gene's own accession as `gene_name`
        (GENCODE's way of saying a gene has no symbol), how many have an `hgnc_id` and whether
        Ensembl's description says `Source:HGNC Symbol` with the same accession, and what Ensembl says
        of the symbol source of the genes that have a `gene_name` and no `hgnc_id`.
        Both files are read whole, and a gene is compared only if it is in both.

    columns  VEP.vcf FASTVEP.vcf
        For the (variant, transcript) rows both annotated: how many agree in SYMBOL, SYMBOL_SOURCE and
        HGNC_ID, how many rows VEP gives an Ensembl accession as SYMBOL (and fastVEP none), and how many
        rows have a SYMBOL_SOURCE or an HGNC_ID in VEP's output. The transcript is matched without its
        version. Both VCFs carry the CSQ field that `--symbol` adds to.

The VEP run is what `benchmarks/run_vep_side.py` does for Ensembl's GFF3: `--gff` over a bgzipped and
tabix-indexed, position-sorted copy of the GFF3 (VEP refuses an unindexed one), `--fasta`, and
`VEP_DATABASE=0`:

    docker run --rm -e VEP_DATABASE=0 -v DIR:/ref ensemblorg/ensembl-vep:release_116.3 \\
        vep --input_file /ref/in.vcf --gff /ref/gencode.gff3.gz --fasta /ref/genome.fa \\
        --output_file /ref/vep.vcf --vcf --force_overwrite --no_stats --symbol --canonical
"""
import gzip
import re
import sys
import urllib.parse
from collections import Counter

ACCESSION = re.compile(r"^ENS[A-Z]*G\d{11}(\.\d+)?(_PAR_Y)?$")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def attributes(text):
    out = {}
    for item in text.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            out[key] = urllib.parse.unquote(value)
    return out


def genes_of(path):
    """gene id without version -> attributes, for every gene record of the file."""
    genes = {}
    with opener(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or not (fields[2] == "gene" or fields[2].endswith("_gene") or fields[2] == "pseudogene"):
                continue
            attrs = attributes(fields[8])
            gene_id = attrs.get("gene_id") or attrs.get("ID", "").removeprefix("gene:")
            if gene_id:
                genes[gene_id.split(".")[0]] = attrs
    return genes


def ensembl_source(attrs):
    match = re.search(r"\[Source:([^;]*);Acc:([^\]]*)\]", attrs.get("description", ""))
    return (match.group(1), match.group(2)) if match else (None, None)


def census(gencode_path, ensembl_path):
    gencode, ensembl = genes_of(gencode_path), genes_of(ensembl_path)
    both = sorted(set(gencode) & set(ensembl))
    print(f"genes: GENCODE {len(gencode)}, Ensembl {len(ensembl)}, in both {len(both)}")
    named = [g for g in both if "gene_name" in gencode[g]]
    accession = [g for g in named if ACCESSION.match(gencode[g]["gene_name"])]
    symbols = [g for g in named if g not in set(accession)]
    print(f"gene_name is an Ensembl accession: {len(accession)} (Ensembl has a Name for {sum(1 for g in accession if ensembl[g].get('Name'))})")
    print(f"gene_name is a symbol: {len(symbols)}, equal to Ensembl's Name: {sum(1 for g in symbols if gencode[g]['gene_name'] == ensembl[g].get('Name'))}")
    hgnc = [g for g in both if "hgnc_id" in gencode[g]]
    agree = [g for g in hgnc if ensembl_source(ensembl[g]) == ("HGNC Symbol", gencode[g]["hgnc_id"])]
    print(f"hgnc_id: {len(hgnc)}, Ensembl says Source:HGNC Symbol with the same accession: {len(agree)}")
    wrongway = [g for g in both if "hgnc_id" not in gencode[g] and ensembl_source(ensembl[g])[0] == "HGNC Symbol"]
    print(f"genes with no hgnc_id that Ensembl says are HGNC Symbol: {len(wrongway)}")
    rest = Counter(ensembl_source(ensembl[g])[0] for g in symbols if "hgnc_id" not in gencode[g])
    print(f"symbol and no hgnc_id: {sum(rest.values())}; Ensembl's source for them: {dict(rest.most_common())}")


def csq_rows(path):
    fmt, rows = None, {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("##INFO=<ID=CSQ"):
                fmt = re.search(r'Format: ([^"]*)', line).group(1).split("|")
            elif not line.startswith("#"):
                fields = line.split("\t")
                for csq in fields[7].split("CSQ=")[1].split(","):
                    row = dict(zip(fmt, csq.split("|")))
                    if row["Feature"]:
                        rows[(fields[0], int(fields[1]), row["Feature"].split(".")[0])] = row
    return rows


def columns(vep_path, fastvep_path):
    vep, fastvep = csq_rows(vep_path), csq_rows(fastvep_path)
    shared = sorted(set(vep) & set(fastvep))
    print(f"rows: VEP {len(vep)}, fastVEP {len(fastvep)}, in both {len(shared)}")
    for column in ("SYMBOL", "SYMBOL_SOURCE", "HGNC_ID"):
        same = sum(1 for k in shared if vep[k][column] == fastvep[k][column])
        print(f"{column}: the same in {same} of {len(shared)}")
    as_symbol = [k for k in shared if ACCESSION.match(vep[k]["SYMBOL"])]
    print(f"VEP writes an Ensembl accession as SYMBOL on {len(as_symbol)} rows; fastVEP writes one on {sum(1 for k in as_symbol if ACCESSION.match(fastvep[k]['SYMBOL']))}")
    other = [k for k in shared if vep[k]["SYMBOL"] != fastvep[k]["SYMBOL"] and k not in set(as_symbol)]
    print(f"SYMBOL differences that are not that: {len(other)}")
    print(f"VEP rows with a SYMBOL_SOURCE: {sum(1 for r in vep.values() if r['SYMBOL_SOURCE'])}, with an HGNC_ID: {sum(1 for r in vep.values() if r['HGNC_ID'])}")
    print(f"fastVEP rows with a SYMBOL_SOURCE: {sum(1 for r in fastvep.values() if r['SYMBOL_SOURCE'])}, with an HGNC_ID: {sum(1 for r in fastvep.values() if r['HGNC_ID'])}")


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "census":
        census(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 4 and sys.argv[1] == "columns":
        columns(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
