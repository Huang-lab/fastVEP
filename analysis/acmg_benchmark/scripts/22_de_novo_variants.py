#!/usr/bin/env python3
"""What the classifier calls a variant that is new in the child, for each value of `[trio] phenotype`.

Two sets of variants that were seen de novo are written as the VCF of a trio, where the child has every variant and
neither parent has one:

  - ClinVar's: the variants of the benchmark whose `ORIGIN` has the bit for "de-novo" (32), at most four of a gene,
    drawn with a fixed seed. Each of the four VCFs has one variant of a gene, so that none is another's second variant.
  - gnomAD's: the variants that its v4.1 exomes saw de novo in a participant, which its release lists in
    `tsv/exomes/gnomad.exomes.v4.1.de_novo.high_quality_coding.tsv.bgz`.

Each is annotated without a trio and with each of the three phenotypes, and the calls are read as those of the
benchmark are (`03_evaluate_concordance.py`). The output is the table of "What a de novo variant is worth" in
docs/ACMG.md, with the calls on the benign side and the strength that PS2 had.

    22_de_novo_variants.py gnomad.exomes.v4.1.de_novo.high_quality_coding.tsv.bgz

Reads the inputs of `run_benchmark.sh`, by the names that it gives them (`FASTVEP`, `GFF3`, `FASTA`, `SA_DIR`).
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BENCH = ROOT / "data/benchmark"
HUMAN = ROOT / "test_data/organisms/human"
FASTVEP = os.environ.get("FASTVEP", str(ROOT / "target/release/fastvep"))
GFF3 = os.environ.get("GFF3", str(HUMAN / "Homo_sapiens.GRCh38.115.gff3"))
FASTA = os.environ.get("FASTA", str(HUMAN / "Homo_sapiens.GRCh38.dna.primary_assembly.fa"))
SA_DIR = os.environ.get("SA_DIR", str(BENCH / "sa_db_complete"))

DE_NOVO = 32  # of ClinVar's ORIGIN, by the header of its VCF
OF_A_GENE = 4
SETTINGS = ["no trio", "high_heterogeneity", "consistent", "highly_specific"]
SIDE = {"Pathogenic": "P/LP", "Likely_pathogenic": "P/LP", "VUS": "VUS", "Benign": "B/LB", "Likely_benign": "B/LB"}
CHROMOSOMES = [str(n) for n in range(1, 23)] + ["X", "Y", "MT"]
HEADER = """##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tmother\tfather
"""

_spec = importlib.util.spec_from_file_location("evaluate_concordance", HERE / "03_evaluate_concordance.py")
ev = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ev)


def of_clinvar(labels: dict) -> list[list[tuple]]:
    """Four lists of variants, each with one of a gene."""
    genes = defaultdict(list)
    with (BENCH / "clinvar_2star.vcf").open() as vcf:
        for line in vcf:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, _, info = line.rstrip("\n").split("\t")[:8]
            origin = next((f[7:] for f in info.split(";") if f.startswith("ORIGIN=")), "0")
            variant = (chrom.removeprefix("chr"), pos, ref, alt)
            if int(origin) & DE_NOVO and variant in labels:
                genes[labels[variant]["gene"]].append(variant)
    random.seed(1)
    for variants in genes.values():
        random.shuffle(variants)
    return [[v[n] for v in genes.values() if len(v) > n] for n in range(OF_A_GENE)]


def of_gnomad(path: str) -> list[tuple]:
    found = set()
    with gzip.open(path, "rt") as rows:
        names = rows.readline().rstrip("\n").split("\t")
        for line in rows:
            row = dict(zip(names, line.rstrip("\n").split("\t")))
            chrom, pos = row["locus"].removeprefix("chr").split(":")
            alleles = json.loads(row["alleles"])
            if chrom in CHROMOSOMES and len(alleles) == 2:
                found.add((chrom, pos, *alleles))
    return list(found)


def calls(name: str, variants: list[tuple], setting: str, folder: Path) -> dict[tuple, tuple[str, str]]:
    """The call and the criteria of each variant, with this setting."""
    vcf, out = folder / f"{name}.vcf", folder / f"{name}.{setting}.out.vcf"
    command = [FASTVEP, "annotate", "-i", vcf, "-o", out, "--gff3", GFF3, "--fasta", FASTA, "--sa-dir", SA_DIR]
    command += ["--acmg", "--pick", "--output-format", "vcf", "--no-progress"]
    if setting != "no trio":
        config = folder / f"{setting}.toml"
        config.write_text(f'[trio]\nphenotype = "{setting}"\n')
        command += ["--proband", "child", "--mother", "mother", "--father", "father", "--acmg-config", config]
    run = subprocess.run(command, stderr=subprocess.PIPE, text=True)
    if run.returncode:
        sys.exit(run.stderr)
    found = {}
    for *variant, fields, rows in ev.variant_records(str(out)):
        label, criteria, *_ = ev.pick_csq(rows, fields)
        found[tuple(variant)] = (SIDE.get(ev.class_label(label or "") or "", "no call"), criteria or "")
    if set(found) != set(variants):
        sys.exit(f"{out}: {len(found)} variants for the {len(variants)} of {vcf}")
    return found


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    labels = ev.load_labels(BENCH / "clinvar_2star_labels.tsv")
    inputs = {f"clinvar{n}": variants for n, variants in enumerate(of_clinvar(labels))}
    inputs["gnomad"] = of_gnomad(sys.argv[1])
    with tempfile.TemporaryDirectory() as name, ThreadPoolExecutor(4) as pool:
        folder = Path(name)
        for name, variants in inputs.items():
            variants.sort(key=lambda v: (CHROMOSOMES.index(v[0]), int(v[1]), v[2:]))
            rows = (f"{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:DP:GQ\t0/1:40:99\t0/0:40:99\t0/0:40:99\n" for c, p, r, a in variants)
            (folder / f"{name}.vcf").write_text(HEADER + "".join(rows))
        runs = {(n, s): pool.submit(calls, n, inputs[n], s, folder) for s in SETTINGS for n in inputs}
        n, said, strength = Counter(), Counter(), defaultdict(Counter)
        for (name, setting), run in runs.items():
            for variant, (side, criteria) in run.result().items():
                group = "gnomAD" if name == "gnomad" else f"ClinVar {SIDE[labels[variant]['normalized_class']]}"
                n[group, setting] += 1
                said[group, setting, side] += 1
                ps2 = next((c for c in criteria.split("&") if c.startswith("PS2")), "none")
                strength[group, setting][ps2] += 1
    print("seen de novo\tphenotype\tn\tcalled P/LP\tcalled B/LB\tPS2")
    for group, setting in sorted(n, key=lambda key: key[0]):
        of = n[group, setting]
        sides = (f"{said[group, setting, side]} ({said[group, setting, side] / of:.1%})" for side in ("P/LP", "B/LB"))
        met = ", ".join(f"{code} {times}" for code, times in sorted(strength[group, setting].items()))
        print(group, setting, of, *sides, met, sep="\t")


if __name__ == "__main__":
    main()
