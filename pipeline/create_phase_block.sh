#!/usr/bin/env bash

set -euo pipefail

INPUT="results/Whatshap_phase_Pipeline_mergedHT_LS.vcf"
OUTPUT="results/Whatshap_phase_Pipeline_mergedHT_LS_with_new_PhaseBlock.vcf"


# Create PB and NPB
awk '
BEGIN {

    FS = OFS = "\t"

}


function get_ps(format, sample, fmt, val, i, ps_idx, nfmt, nval) {
    nfmt = split(format, fmt, ":")
    nval = split(sample, val, ":")
    ps_idx = 0

    for (i = 1; i <= nfmt; i++) {
        if (fmt[i] == "PS") {
            ps_idx = i
            break
        }
    }
    
    # FORMAT does not contain PS
    if (ps_idx == 0) {
        return ""
    }

    # Sample does not have enough FORMAT values
    if (ps_idx > nval) {
        return ""
    }

    # Missing PS
    if (val[ps_idx] == "." || val[ps_idx] == "") {
        return ""
    }

    return val[ps_idx]
}


function append_format(sample_value, pb, npb) {
    return sample_value ":" pb ":" npb
}


# Save VCF meta header
/^##/ {
    meta[++n_meta] = $0
    next
}

# Save #CHROM header
/^#CHROM/ {
    chrom_header = $0
    nsample = NF - 9

    for (s = 1; s <= nsample; s++) {
        sample_name[s] = $(s + 9)
    }
    next
}


# Ignore other header lines
/^#/ {
    next
}



# Store variant records
{
    n++

    for (i = 1; i <= NF; i++) {
        field[n, i] = $i
    }

    nf[n] = NF
    chrom[n] = $1
    pos[n] = $2

    for (s = 1; s <= nsample; s++) {
        sample_col = s + 9
        ps[n, s] = get_ps($9, $sample_col)
    }
}

END {
    if (n == 0) {
        print "ERROR: no variant records found" > "/dev/stderr"
        exit 1
    }


    # Create sample-specific phase blocks (PB)
    for (s = 1; s <= nsample; s++) {
        current_ps = ""
        current_chr = ""
        block_id = 0

        for (i = 1; i <= n; i++) {
            row_ps = ps[i, s]
            if (chrom[i] != current_chr) {
                current_chr = chrom[i]
                current_ps = ""

                if (row_ps != "") {
                    block_id++
                    current_ps = row_ps
                    subblock[i, s] = "PS" block_id
                }
                else {
                    subblock[i, s] = "."
                }
                continue
            }


            # If no phase block started yet
            if (current_ps == "") {
                if (row_ps == "") {
                    subblock[i, s] = "."
                }
                else {
                    block_id++
                    current_ps = row_ps
                    subblock[i, s] = "PS" block_id
                }
            }


            # if already inside a phase block
            else {
                if (row_ps == "" || row_ps == current_ps) {
                    subblock[i, s] = "PS" block_id
                }
                else {
                    block_id++
                    current_ps = row_ps
                    subblock[i, s] = "PS" block_id
                }
            }
        }
    }



    # Create merged phase blocks (NPB): A new NPB starts when: chromosome changes or PB changes in ANY sample
    merged_id = 1
    merged_block[1] = "PS" merged_id

    for (i = 2; i <= n; i++) {
        new_block = 0

        if (chrom[i] != chrom[i - 1]) {
            new_block = 1
        }
        else {
            for (s = 1; s <= nsample; s++) {
                if (subblock[i, s] != subblock[i - 1, s]) {
                    new_block = 1
                    break
                }
            }
        }

        # Start new merged phase block
        if (new_block == 1) {
            merged_id++
        }

        merged_block[i] = "PS" merged_id
    }


    
    

    for (i = 1; i <= n_meta; i++) {
        print meta[i]
    }

    print "##FORMAT=<ID=PB,Number=1,Type=String,Description=\"Sample-specific phase block\">"
    print "##FORMAT=<ID=NPB,Number=1,Type=String,Description=\"New merged phase block across all samples\">"


    for (i = 1; i <= n; i++) {
        field[i, 9] = field[i, 9] ":PB:NPB"

        for (s = 1; s <= nsample; s++) {
            sample_col = s + 9
            field[i, sample_col] = append_format(field[i, sample_col], subblock[i, s], merged_block[i])
        }

        for (c = 1; c <= nf[i]; c++) {
            printf "%s%s", (c == 1 ? "" : OFS), field[i, c]
        }
        printf "\n"
    }

}

' "${INPUT}" > "${OUTPUT}"


echo "END"
