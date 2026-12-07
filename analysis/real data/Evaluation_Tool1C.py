#!/usr/bin/env python3

"""
Compare variant calls against sample 1c for three methods:
    LiRA
    SCcaller
    Tcaller
"""

import csv
from pathlib import Path


BASE_DIR = Path("/analysis/tingting/Evaluation/ground_truth")
OUTPUT_DIR = BASE_DIR / "Method1"
OUTPUT_DIR.mkdir(parents=True,exist_ok=True)

SAMPLES = {
    "1c": "SRR2976561",
    "11": "SRR2976562",
    "12": "SRR2976563",
}

METHODS = {
    "LiRA": {
        "prefix": "LiRA",
        "suffix": ".LiRA_variants.tsv",
    },
    "SCcaller": {
        "prefix": "SCcaller",
        "suffix": ".SCcaller_variants.tsv",
    },
    "Tingting": {
        "prefix": "Tcaller",
        "suffix": ".keep.tsv",
    },
}


def normalize_chrom(chrom):
    chrom = chrom.strip()
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    return chrom.upper()


def normalize_variant(chrom, pos, ref, alt):
    return (
        normalize_chrom(chrom),
        int(pos),
        ref.strip().upper(),
        alt.strip().upper(),
    )


def load_variants(filename):
    variants = set()
    with open(filename, newline="") as f:
        reader = csv.DictReader(f,delimiter="\t")

        if not reader.fieldnames:
            raise ValueError(f"Empty file: {filename}")

        reader.fieldnames = [
            name.strip().lstrip("#")
            for name in reader.fieldnames
        ]

        required = {"CHROM","POS","REF","ALT",}
        missing = required - set(reader.fieldnames)

        if missing:
            raise ValueError(f"Missing columns in {filename}: {missing}")

        for line_number, row in enumerate(reader,start=2
        ):
            try:
                key = normalize_variant(row["CHROM"],row["POS"],row["REF"],row["ALT"])
                variants.add(key)
            except (ValueError, TypeError) as e:
                print(f"WARNING: Skipping invalid row {line_number} in {filename}: {e}")

    return variants



def chromosome_sort_key(chrom):
    if chrom.isdigit():
        return (0, int(chrom))
    if chrom == "X":
        return (1, 23)
    if chrom == "Y":
        return (1, 24)
    if chrom in ("M", "MT"):
        return (1, 25)
    return (2, chrom)


def variant_sort_key(variant):
    chrom, pos, ref, alt = variant
    return (chromosome_sort_key(chrom),pos,ref,alt,)



def write_variants(filename, variants):
    with open(filename, "w", newline="") as f:
        writer = csv.writer(f,delimiter="\t")
        writer.writerow(["CHROM","POS","REF","ALT",])

        for chrom, pos, ref, alt in sorted(variants,key=variant_sort_key):
            writer.writerow(["chr" + chrom,pos,ref,alt,])



summary = []
for method, config in METHODS.items():
    calls = {}
    for sample_label, sample_id in SAMPLES.items():
        filename = (
            BASE_DIR f"{sample_id}{config['suffix']}"
        )

        if not filename.exists():
            raise FileNotFoundError(filename)

        calls[sample_label] = load_variants(
            filename
        )

        print(f"{sample_label} ({sample_id}): {len(calls[sample_label]):,} variants")

    reference = calls["1c"]

    for sample_label in ("11", "12"):
        sample_calls = calls[sample_label]

        tp = sample_calls & reference
        fp = sample_calls - reference
        fn = reference - sample_calls

        prefix = config["prefix"]

        tp_file = (
            OUTPUT_DIR f"{prefix}_TP_in{sample_label}_in1c.tsv"
        )

        fp_file = (
            OUTPUT_DIR f"{prefix}_FP_in{sample_label}_not1c.tsv"
        )

        fn_file = (
            OUTPUT_DIR f"{prefix}_FN_not{sample_label}_in1c.tsv"
        )

        write_variants(tp_file, tp)
        write_variants(fp_file, fp)
        write_variants(fn_file, fn)

        precision = (
            len(tp) / (len(tp) + len(fp))
            if len(tp) + len(fp) > 0
            else 0
        )

        recall = (
            len(tp) / (len(tp) + len(fn))
            if len(tp) + len(fn) > 0
            else 0
        )

        f1 = (
            2 * precision * recall /
            (precision + recall)
            if precision + recall > 0
            else 0
        )

        summary.append({
            "Method": method,
            "Sample": sample_label,
            "Reference": "1c",
            "Sample_calls": len(sample_calls),
            "Reference_calls": len(reference),
            "TP": len(tp),
            "FP": len(fp),
            "FN": len(fn),
            "Precision": f"{precision:.6f}",
            "Recall": f"{recall:.6f}",
            "F1": f"{f1:.6f}",
        })

        print(f"\n{sample_label} vs 1c")
        print(f"  TP: {len(tp):,}")
        print(f"  FP: {len(fp):,}")
        print(f"  FN: {len(fn):,}")
        print(f"  Precision: {precision:.6f}")
        print(f"  Recall:    {recall:.6f}")
        print(f"  F1:        {f1:.6f}")


summary_file = (OUTPUT_DIR "variant_comparison_summary.tsv")

with open(summary_file, "w", newline="") as f:
    fields = ["Method","Sample","Reference","Sample_calls","Reference_calls","TP","FP","FN","Precision","Recall","F1",]
    writer = csv.DictWriter(f,fieldnames=fields,delimiter="\t")
    writer.writeheader()
    writer.writerows(summary)


print("END")
