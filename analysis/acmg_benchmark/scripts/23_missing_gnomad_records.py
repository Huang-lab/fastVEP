#!/usr/bin/env python3
"""How often PM2 is met for a variant that gnomAD has no record of, where gnomAD called its place and where it did not.

A missing record is evidence of a rare variant only where gnomAD looked, and PM2 infers that from the records beside
the place (docs/ACMG.md, limitation 30). gnomAD also publishes how many chromosomes of its v4.1 exomes were called at
each place, in `tsv/exomes/gnomad.exomes.v4.1.allele_number_all_sites.tsv.bgz` of the release (1.1 GB), which is what
the inference is compared with here. A place counts as called at 2,000 chromosomes, the number that a record needs for
BA1 and BS1 (`min_an_for_frequency_criteria`).

    run_benchmark.sh NAME
    ACMG_CONFIG=without.toml run_benchmark.sh NAME_without      # without.toml: pm2_absence_flank = 0
    23_missing_gnomad_records.py ALLELE_NUMBERS.tsv.bgz NAME.vcf.gz NAME_without.vcf.gz

Each VCF is one that `fastvep annotate --acmg --pick` wrote with the exomes of gnomAD v4.1 among its databases. Only
records with one alternate allele are counted, because the tag of gnomAD does not say which allele it is missing for,
and no mitochondrial ones, which the exomes have neither a database nor an allele number for.
"""

from __future__ import annotations

import subprocess
import sys
from collections import Counter

CALLED = 2000


def lines(path: str):
    """The lines of a bgzipped file, decompressed beside this process."""
    with subprocess.Popen(["bgzip", "-dc", "-@", "2", path], stdout=subprocess.PIPE, bufsize=1 << 20) as source:
        yield from source.stdout
    if source.returncode:
        sys.exit(f"{path}: bgzip ended with status {source.returncode}")


def main() -> None:
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    numbers, *runs = sys.argv[1:]
    counted, missing = {}, {}
    for run in runs:
        counted[run], missing[run] = Counter(), Counter()
        for line in lines(run):
            if line.startswith(b"#"):
                continue
            chrom, pos, _, _, alt, _, _, info = line.split(b"\t", 8)[:8]
            chrom = chrom.removeprefix(b"chr")
            if b"," in alt or chrom in (b"M", b"MT"):
                continue
            counted[run]["records"] += 1
            pm2 = b"PM2_Supporting" in info
            counted[run]["PM2 met"] += pm2
            if b"FV_GNOMAD=" not in info:
                missing[run][b"chr" + chrom + b":" + pos, pm2] += 1
    at = {locus: 0 for run in runs for locus, _ in missing[run]}
    for line in lines(numbers):
        locus, _, rest = line.partition(b"\t")
        if locus in at:
            at[locus] = int(rest.partition(b"\t")[0])
    print("run\trecords\tPM2 met\twithout a gnomAD record\tcalled there\tPM2 met\tnot called there\tPM2 met")
    for run in runs:
        found = Counter()
        for (locus, pm2), times in missing[run].items():
            found[at[locus] >= CALLED, pm2] += times
        called, not_called = ([found[there, True] + found[there, False], found[there, True]] for there in (True, False))
        print(run, *counted[run].values(), called[0] + not_called[0], *called, *not_called, sep="\t")


if __name__ == "__main__":
    main()
