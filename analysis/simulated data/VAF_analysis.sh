#!/bin/bash
# (filter : both | lira | scc | or | none)
set -uo pipefail

filter=${1:-both}

samples=(
node2cell1
node2cell2
node2cell3
node2cell4
node3cell1
node3cell2
node3cell3
node3cell4
node3cell5
node4cell1
node4cell2
node4cell3
node4cell4
node4cell5
node4cell6
node5cell1
node6cell1 
)

full_log="batch_${filter}.full.log"      
summary="batch_${filter}.summary.tsv"    

: > "$full_log"
printf "Sample\tFilter\tTP-somatic\tTP-germline\tFN-somatic\tFN-germline\tFP\tPrecision\tRecall_somatic\tRecall_germline+somatic\n" > "$summary"


get() {
    echo "$out" | awk -F'=' -v k="$1" '
        { gsub(/^ +| +$/, "", $1) }
        $1==k { gsub(/^ +/, "", $2); print $2; exit }'
}

for s in "${samples[@]}"; do
    echo "===== $s ($filter) =====" | tee -a "$full_log"

    out=$(bash 5-run_analysis_withFilters.sh "$s" "$filter" 2>&1)
    status=$?
    echo "$out" >> "$full_log"

    if [ $status -ne 0 ]; then
        echo "FAILED: $s (exit $status)" | tee -a "$full_log"
        printf "%s\t%s\tFAILED\n" "$s" "$filter" >> "$summary"
        continue
    fi

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$s" "$filter" \
        "$(get 'TP-somatic')" "$(get 'TP-germline')" \
        "$(get 'FN-somatic')" "$(get 'FN-germline')" \
        "$(get 'FP')" \
        "$(get 'Precision')" "$(get 'Recall_somatic')" "$(get 'Recall_germline+somatic')" \
        >> "$summary"
done


echo "END"
