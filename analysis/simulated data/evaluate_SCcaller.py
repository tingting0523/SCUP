#!/usr/bin/env python3
"""
Evaluate SCcaller calls against simulated ground truth
"""

import csv
from collections import defaultdict
from pathlib import Path

DIR = Path("/analysis/tingting/Sccaller/results_tumor_tree_sim_4chr")
TRUTH_ALL = DIR / "all_nodes_variantsChr12Chr15.txt"
TRUTH_SOMATIC = DIR / "all_nodes_variantsChr12Chr15_without_node1.txt"
OUT_DIR = DIR / "SCcaller_evaluation"

SAMPLES = [
    "node2cell1", 
    "node2cell2", 
    "node2cell3", 
    "node2cell4",
    "node3cell1", 
    "node3cell2", 
    "node3cell3", 
    "node3cell4", 
    "node3cell5",
    "node4cell1", 
    "node4cell2", 
    "node4cell3", 
    "node4cell4", 
    "node4cell5", 
    "node4cell6",
    "node5cell1", 
    "node6cell1",
]

CHROMS = {"chr12", "chr15"}
HEADER = ["CHROM", "POS", "REF", "ALT"]


def read_truth(path):
    truth = defaultdict(set)
    with path.open(encoding="utf-8-sig") as f:
        for line in f:
            x = line.split()
            if len(x) < 7 or x[1] not in ("s", "i", "d"):
                continue
            if x[2] not in CHROMS or not x[3].isdigit():
                continue
            truth[x[0]].add((x[2], int(x[3]), x[4].upper(), x[5].upper()))
    return truth


def read_vcf(path):
    calls = set()
    with path.open(encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            x = line.rstrip("\r\n").split("\t")
            if len(x) < 5 or x[0] not in CHROMS or not x[1].isdigit():
                continue
            for alt in x[4].upper().split(","):
                if alt not in ("", ".", "*"):
                    calls.add((x[0], int(x[1]), x[3].upper(), alt))
    return calls


def write_variants(path, variants):
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(HEADER)
        for v in sorted(variants, key=lambda v: (int(v[0][3:]), v[1], v[2], v[3])):
            w.writerow(v)


def ratio(a, b):
    return "NA" if b == 0 else f"{a / b:.6f}"


def main():
    truth_all = read_truth(TRUTH_ALL)
    truth_somatic = read_truth(TRUTH_SOMATIC)
    germline = truth_all["node1"]
    print(f"Germline truth (node1): {len(germline)}\n")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = []

    for sample in SAMPLES:
        node = sample.split("cell")[0]

        calls = set()
        for kind in ("snv", "indel"):
            calls |= read_vcf(DIR / f"{sample}_variants.vcf")

        somatic = truth_somatic[node]
        node_truth = truth_all[node] | germline | somatic

        res = {
            "TP-germline": calls & germline,
            "TP-somatic":  calls & somatic,
            "FN-germline": germline - calls,
            "FN-somatic":  somatic - calls,
            "FP":          calls - node_truth,
        }

        sdir = OUT_DIR / sample
        sdir.mkdir(exist_ok=True)
        for name, variants in res.items():
            write_variants(sdir / f"{sample}.{name}.tsv", variants)

        n = {k: len(v) for k, v in res.items()}
        tp = n["TP-germline"] + n["TP-somatic"]
        fn = n["FN-germline"] + n["FN-somatic"]
        rows.append({
            "Sample": sample, "Node": node, "Unique_calls": len(calls), **n,
            "Precision": ratio(tp, tp + n["FP"]),
            "Recall_germline+somatic": ratio(tp, tp + fn),
            "Recall_somatic": ratio(n["TP-somatic"], n["TP-somatic"] + n["FN-somatic"]),
        })
        print(f"{sample:<11} calls={len(calls):<8} TPg={n['TP-germline']:<7} "
              f"TPs={n['TP-somatic']:<5} FNg={n['FN-germline']:<7} "
              f"FNs={n['FN-somatic']:<5} FP={n['FP']}")

    summary = OUT_DIR / "SCcaller_evaluation_summary.tsv"
    with summary.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print(f"\nDone. Output: {OUT_DIR}\nSummary: {summary}")


if __name__ == "__main__":
    main()
