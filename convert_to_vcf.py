#!/usr/bin/env python3

"""
Convert TSV to standard VCF 4.2.
"""

import csv
import re

INPUT = "results/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock_marked_rescue.tsv"
OUTPUT = "results/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock_marked_rescue.vcf"

SOURCE_VCF = "results/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock.vcf"
STANDARD_COLUMNS = ["#CHROM", "POS", "ID", "REF", "ALT","QUAL", "FILTER", "INFO", "FORMAT"]
MISS_COLUMNS = ["variant_cell_count","variant_cells","bulk_support","multiple_tools_support","haplotype_status","mark","reason"]


def sanitize_reason(value):
    value = value.strip()
    if not value or value == ".":
        return "."
    value = re.sub(r"[\s:;,=]+", "_", value)
    return value

metadata = []
with open(SOURCE_VCF) as f:
    for line in f:
        if line.startswith("##"):
            metadata.append(line.rstrip("\n"))
        elif line.startswith("#CHROM"):
            break

metadata = [
    line for line in metadata
    if not line.startswith("##FORMAT=<ID=MARK,")
    and not line.startswith("##FORMAT=<ID=REASON,")
]

if not any(x.startswith("##fileformat=") for x in metadata):
    metadata.insert(0, "##fileformat=VCFv4.2")

metadata.append('##FORMAT=<ID=MARK,Number=1,Type=String,Description="SCUP filtering decision: keep or filter">')
metadata.append('##FORMAT=<ID=REASON,Number=1,Type=String,Description="Reason for SCUP filtering">')


total = 0
keep_count = 0
filter_count = 0
with open(INPUT, newline="") as fin, open(OUTPUT, "w") as fout:
    reader = csv.reader(fin, delimiter="\t")
    header = next(reader)
    header = [x.strip() for x in header]
    if header[:9] != STANDARD_COLUMNS:
        raise ValueError("Invalid input VCF columns")
    for col in MISS_COLUMNS:
        if col not in header:
            raise ValueError(f"Missing column: {col}")
    mark_idx = header.index("mark")
    reason_idx = header.index("reason")
    sample_end = header.index("variant_cell_count")
    sample_names = header[9:sample_end]

    if not sample_names:
        raise ValueError("No sample columns found")

    for line in metadata:
        fout.write(line + "\n")

    fout.write(
        "\t".join(STANDARD_COLUMNS + sample_names) + "\n"
    )

    for row in reader:
        if not row:
            continue
        if len(row) != len(header):
            raise ValueError(f"Unexpected column count at record {total + 1}")
        mark = row[mark_idx].strip().lower()
        reason = row[reason_idx].strip()
        if mark not in ("keep", "filter"):
            raise ValueError(f"Unknown mark: {mark}")
        if mark == "keep":
            reason = "."
            keep_count += 1
        else:
            reason = sanitize_reason(reason)
            filter_count += 1

        vcf_fields = row[:sample_end]
        original_format = vcf_fields[8]
        vcf_fields[8] = original_format + ":MARK:REASON"

        for i in range(9, sample_end):
            vcf_fields[i] = (
                vcf_fields[i] + ":" + mark + ":" + reason
            )

        fout.write("\t".join(vcf_fields) + "\n")
        total += 1

print("END")
