#!/usr/bin/env python3

"""
haplotype inconsistent then joint filtering
"""


############################################################
# Input / Output
############################################################

INPUT = "results/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock.vcf"
OUTPUT = "results/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock_marked_rescue.tsv"
BULK_NAME = "bulk"

multipleToolsFilter = True


CELL_NAMES = [
 "node3cell1"
,"node4cell1"
,"node4cell2"
,"node6cell1"
]


def parse_sample(fmt_keys, sample):
    return dict(
        zip(
            fmt_keys,
            sample.split(":")
        )
    )

def get_field(sample_dict,key,default="."):
    return sample_dict.get(
        key,
        default
    )

def normalize_gt(gt):
    return gt.replace("|","/")

def is_missing_gt(gt):
    return gt in ("./.",".|.",".")


def is_variant_gt(gt):
    if is_missing_gt(gt):
        return False
    return normalize_gt(gt) not in ("0/0",".")


def is_gt_conflict(gts):
    non_missing = [
        normalize_gt(gt)
        for gt in gts
        if not is_missing_gt(gt)
    ]
    has_11 = any(
        gt == "1/1"
        for gt in non_missing
    )
    has_different_gt = any(
        gt != "1/1"
        for gt in non_missing
    )
    return (
        has_11
        and has_different_gt
    )



def called_by_multiple_tools(sample_dict):
    support_count = 0

    for tool in ("L","S","Q"):
        value = get_field(sample_dict,tool,".")
        if value == "1":
            support_count += 1
    return support_count >= 2


def allele_to_base(allele,ref,alt):
    alts = alt.split(",")
    if allele == ".":
        return "N"
    if allele == "0":
        return ref
    if allele.isdigit():
        idx = int(allele) - 1
        if (
            0 <= idx < len(alts)
        ):
            return alts[idx]
    return "N"



def gt_to_haplotypes(gt,ref,alt):
    if is_missing_gt(gt):
        return ("N", "N")
    if "|" in gt:
        a1, a2 = gt.split("|")
        return (allele_to_base(a1,ref,alt),allele_to_base(a2,ref,alt))
    
    gt_norm = normalize_gt(gt)
    if gt_norm == "1/1":
        base = allele_to_base("1",ref,alt)
        return (base,base)
    if gt_norm == "0/0":
        return (ref,ref)
    return ("N","N")


def informative(hap):
    return not (
        hap[0] == "N"
        and hap[1] == "N"
    )

def phased_info_count(haps):
    return sum(
        1
        for hap in haps
        if informative(hap)
    )


def compatible(a, b):
    return (
        a == "N"
        or b == "N"
        or a == b
    )


def compare_orientation(anchor_hap,sample_hap):
    a0, a1 = anchor_hap
    s0, s1 = sample_hap

    same_ok = (
        compatible(a0, s0)
        and compatible(a1, s1)
    )

    swap_ok = (
        compatible(a0, s1)
        and compatible(a1, s0)
    )

    if same_ok and not swap_ok:
        return "same"
    if swap_ok and not same_ok:
        return "swap"
    return "unknown"


def choose_anchor_sample(block_rows,nsample):
    best_sample = 0
    best_count = -1

    for s in range(nsample):
        count = 0
        for row in block_rows:
            if row["gt_conflict"]:
                continue
            if informative(row["haps"][s]):
                count += 1
        if count > best_count:
            best_count = count
            best_sample = s
    return best_sample

def determine_orientations(block_rows,nsample):
    anchor = choose_anchor_sample(block_rows,nsample)
    orientations = {anchor: "same"}

    for s in range(nsample):
        if s == anchor:
            continue
        orientations[s] = "unknown"
        for row in block_rows:
            if row["gt_conflict"]:
                continue
            anchor_hap = (row["haps"][anchor])
            sample_hap = (row["haps"][s])
            if (not informative(anchor_hap) or not informative(sample_hap)):
                continue

            ori = compare_orientation(anchor_hap,sample_hap)
            if ori != "unknown":
                orientations[s] = ori
                break
    return (anchor,orientations)

def orient_haps(hap,orientation):
    if orientation == "swap":
        return (hap[1],hap[0])
    return hap


def haplotype_consistent(row,anchor,orientations):
    oriented = []

    for i, hap in enumerate(row["haps"]):
        if i == anchor:
            oriented.append(hap)
        else:
            oriented.append(orient_haps(hap,orientations.get(i,"same")))

    h0 = [
        x[0]
        for x in oriented
        if x[0] != "N"
    ]
    h1 = [
        x[1]
        for x in oriented
        if x[1] != "N"
    ]

    if (len(h0) < 2 or len(h1) < 2):
        return False
    return (len(set(h0)) == 1 and len(set(h1)) == 1)



def get_variant_support(row,cell_indices,bulk_indices):
    variant_cells = [
        i
        for i in cell_indices
        if is_variant_gt(
            row["gts"][i]
        )
    ]

    bulk_support = any(
        is_variant_gt(
            row["gts"][i]
        )
        for i in bulk_indices
    )
    return (variant_cells,bulk_support)



def one_cell_multiple_tools(row,variant_cells):
    if len(variant_cells) != 1:
        return False
    cell_index = (variant_cells[0])
    return (called_by_multiple_tools(row["samples"][cell_index]))



rows = []
header = None
sample_names = []
nsample = len(sample_names)
cell_indices = [i for i, name in enumerate(sample_names) if name in CELL_NAMES]
bulk_indices = [i for i, name in enumerate(sample_names) if name == BULK_NAME]

with open(INPUT) as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            header = line
            header_cols = (line.split("\t"))
            sample_names = (header_cols[9:])
            continue
        if not line:
            continue

        cols = line.split("\t")
        fmt_keys = (cols[8].split(":"))
        samples = [parse_sample(fmt_keys,sample_col) for sample_col in cols[9:]]
        gts = [get_field(sample,"GT","./.") for sample in samples]
        npb = get_field(samples[0],"NPB",".")
        haps = [gt_to_haplotypes(gt,cols[3],cols[4]) for gt in gts]

        rows.append({"line":line,"gts":gts,"npb":npb,"haps":haps,"samples":samples,"gt_conflict":is_gt_conflict(gts)})




# Group by NPB
blocks = {}
for row in rows:
    blocks.setdefault(row["npb"],[]).append(row)



# Apply filtering
with open(OUTPUT, "w") as out:
    out.write(
        header
        + "\tvariant_cell_count"
        + "\tvariant_cells"
        + "\tbulk_support"
        + "\tmultiple_tools_support"
        + "\thaplotype_status"
        + "\tmark"
        + "\treason\n"
    )

    for npb, block_rows in blocks.items():
        anchor, orientations = (determine_orientations(block_rows,nsample))

        for row in block_rows:
            variant_cells, bulk_support = (get_variant_support(row,cell_indices,bulk_indices))
            variant_cell_count = (len(variant_cells))
            variant_cell_names = [sample_names[i] for i in variant_cells]
            multi_tools = (one_cell_multiple_tools(row,variant_cells))
            multi_tools_text = ("yes" if multi_tools else "no")
            has_haplotype = (phased_info_count(row["haps"]) > 0)

            if has_haplotype:
                hap_consistent = (haplotype_consistent(row,anchor,orientations))
            else:
                hap_consistent = False
            if not has_haplotype:
                haplotype_status = ("no haplotype information")
            elif hap_consistent:
                haplotype_status = ("consistent")
            else:
                haplotype_status = ("inconsistent")



            # GT conflict
            if row["gt_conflict"]:
                mark = "keep"
                reason = ("GT conflict")
            # Haplotype exists AND is consistent
            elif (has_haplotype and hap_consistent):
                mark = "keep"
                reason = ("haplotype consistent")
            # Joint filtering
            elif (not has_haplotype or not hap_consistent):
                # one cell
                if variant_cell_count == 1:
                    # One cell + bulk
                    if bulk_support:
                        mark = "keep"
                        reason = ("Variant called by one cell and bulk")
                    # One cell + multiple tools
                    elif (multipleToolsFilter and multi_tools):
                        mark = "keep"
                        reason = ("Variant called by one cell and multiple tools")
                    # One cell + one tool
                    else:
                        mark = "filter"
                        reason = ("Joint filter,only one tool/cell support")
                # Multiple cells
                elif variant_cell_count >= 2:
                    mark = "keep"
                    reason = ("Variant called by multiple cells")
                else:
                    mark = "filter"
                    reason = "other"
            else:
                mark = "filter"
                reason = "other"


            out.write(row["line"]
                + "\t"+ str(variant_cell_count)
                + "\t"+ (",".join(variant_cell_names)if variant_cell_names else ".")
                + "\t"+ ("yes" if bulk_support else "no")
                + "\t"+ multi_tools_text
                + "\t"+ haplotype_status
                + "\t"+ mark
                + "\t"+ reason
                + "\n"
            )


print("END")
