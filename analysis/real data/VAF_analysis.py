#!/usr/bin/env python3

"""
Add LiRA_VAF>=0.3 and SCcaller_VAF>=0.3 columns tsv files.
"""

import csv
import gzip
from pathlib import Path

SAMPLES = [
    "SRR2976561",
    "SRR2976562",
    "SRR2976563",
]

BASE_DIR = Path("/analysis/tingting/Pipeline_realdata_rescue/rescue_per_sample")

LIRA_DIR = Path("/analysis/tingting/testLiRA/LiRA")

SCCALLER_DIR = Path("/analysis/tingting/Sccaller/results_SRR2976567")

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

THRESHOLD = 0.3


def calculate_vaf(format_str, sample_str):
    format_fields = format_str.split(":")
    sample_fields = sample_str.split(":")
    data = dict(zip(format_fields, sample_fields))
    ad = data.get("AD", ".")

    if ad in (".", "", "NA"):
        return "NA"
    try:
        depths = [int(x) for x in ad.split(",")]
        if len(depths) < 2:
            return "NA"
        total = sum(depths)
        if total <= 0:
            return "NA"
        alt_depth = sum(depths[1:])
        vaf = alt_depth / total
        return "True" if vaf >= THRESHOLD else "False"
    except (ValueError, TypeError):
        return "NA"


def update_result(results, key, value):
    priority = {"NA": 0, "False": 1, "True": 2}
    old = results.get(key, "NA")
    if priority[value] > priority[old]:
        results[key] = value


def read_vcf(vcf_path, results):
    opener = gzip.open if str(vcf_path).endswith(".gz") else open
    with opener(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            chrom = fields[0]
            pos = fields[1]
            key = (chrom, pos)
            flag = calculate_vaf(fields[8],fields[9])
            update_result(results, key, flag)


def load_lira(sample):
    results = {}
    for chrom in CHROMS:
        vcf_path = (LIRA_DIR / sample / chrom / "calls.vcf.gz")

        if not vcf_path.exists():
            print(f"WARNING: Missing LiRA file: {vcf_path}")
            continue
        read_vcf(vcf_path, results)
    return results


def load_sccaller(sample):
    results = {}
    vcf_path = SCCALLER_DIR / f"{sample}.vcfs"
    if not vcf_path.exists():
        print(f"WARNING: Missing SCcaller file: {vcf_path}")
        return results
    read_vcf(vcf_path, results)
    return results


def process_sample(sample):
    input_file = BASE_DIR / f"{sample}.keep.tsv"
    output_file = BASE_DIR / f"{sample}.keep.addVAF.tsv"
    if not input_file.exists():
        print(f"ERROR: Input not found: {input_file}")
        return

    lira_results = load_lira(sample)
    scc_results = load_sccaller(sample)
    counts = {"LiRA": {"True": 0, "False": 0, "NA": 0},"SCcaller": {"True": 0, "False": 0, "NA": 0},}

    with open(input_file, "r", newline="") as fin, open(output_file, "w", newline="") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        original_columns = [
            c for c in reader.fieldnames
            if c not in ("LiRA_VAF>=0.3","SCcaller_VAF>=0.3")
        ]

        columns = original_columns + ["LiRA_VAF>=0.3","SCcaller_VAF>=0.3"]

        writer = csv.DictWriter(fout,fieldnames=columns,delimiter="\t",extrasaction="ignore")
        writer.writeheader()

        for row in reader:
            key = (row["CHROM"], row["POS"])

            lira_flag = lira_results.get(key, "NA")
            scc_flag = scc_results.get(key, "NA")
            row["LiRA_VAF>=0.3"] = lira_flag
            row["SCcaller_VAF>=0.3"] = scc_flag
            counts["LiRA"][lira_flag] += 1
            counts["SCcaller"][scc_flag] += 1

            writer.writerow(row)

    print(f"Output: {output_file}")

    print("\nLiRA_VAF>=0.3:")
    for value, count in counts["LiRA"].items():
        print(f"  {value}: {count}")

    print("\nSCcaller_VAF>=0.3:")
    for value, count in counts["SCcaller"].items():
        print(f"  {value}: {count}")


if __name__ == "__main__":
    for sample in SAMPLES:
        process_sample(sample)
    print("END")
