#!/usr/bin/env python3
"""
compare calls for samples 11/12 to GroundTruthIntersection.tsv.
"""

import csv
from pathlib import Path

BASE_DIR = Path('/analysis/tingting/Evaluation/ground_truth')
OUTPUT_DIR = BASE_DIR / 'Method3'
TRUTH_FILE = BASE_DIR / 'GroundTruthIntersection.tsv'
SAMPLES = {'1c': 'SRR2976561', '11': 'SRR2976562', '12': 'SRR2976563'}
METHODS = {
    'LiRA': ('LiRA_variants.tsv', 'LiRA'),
    'SCcaller': ('SCcaller_variants.tsv', 'SCcaller'),
    'Tingting': ('keep.tsv', 'Tcaller'),
}
SUMMARY_FIELDS = ['Method', 'Sample', 'Reference', 'Sample_calls', 'Reference_calls',
                  'TP', 'FP', 'FN', 'Precision', 'Recall', 'F1']


def normalize_variant(chrom, pos, ref, alt):
    chrom = chrom.strip().lower()
    if chrom.startswith('chr'):
        chrom = chrom[3:]
    return (chrom, str(int(pos.strip())), ref.strip().upper(), alt.strip().upper())


def load_variants(path):
    variants = set()
    with path.open('r', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not reader.fieldnames:
            raise ValueError(f'No header in {path}')
        reader.fieldnames = [x.strip().lstrip('#') for x in reader.fieldnames]
        missing = {'CHROM', 'POS', 'REF', 'ALT'} - set(reader.fieldnames)
        if missing:
            raise ValueError(f'{path}: missing columns {sorted(missing)}')
        for line_no, row in enumerate(reader, 2):
            try:
                variants.add(normalize_variant(row['CHROM'], row['POS'],
                                               row['REF'], row['ALT']))
            except (ValueError, TypeError, AttributeError) as exc:
                raise ValueError(f'{path}:{line_no}: invalid variant: {exc}') from exc
    return variants


def chrom_sort_key(chrom):
    if chrom.isdigit():
        return (0, int(chrom))
    return (1, chrom)


def write_variants(path, variants):
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['CHROM', 'POS', 'REF', 'ALT'])
        for chrom, pos, ref, alt in sorted(
            variants, key=lambda x: (chrom_sort_key(x[0]), int(x[1]), x[2], x[3])
        ):
            writer.writerow([f'chr{chrom}', pos, ref, alt])


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    truth = load_variants(TRUTH_FILE)
    print(f'GroundTruthIntersection.tsv: {len(truth):,} variants', flush=True)
    summary = []

    for method, (suffix, prefix) in METHODS.items():
        print(f'\n========== {method} ==========', flush=True)
        calls = {}
        for label, sra_id in SAMPLES.items():
            path = BASE_DIR / f'{sra_id}.{suffix}'
            calls[label] = load_variants(path)
            print(f'{label} ({sra_id}): {len(calls[label]):,} variants', flush=True)

        for label in ('11', '12'):
            sample = calls[label]
            tp = sample & truth
            fp = sample - truth
            fn = truth - sample
            precision = len(tp) / (len(tp) + len(fp)) if (tp or fp) else 0.0
            recall = len(tp) / (len(tp) + len(fn)) if (tp or fn) else 0.0
            f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0

            output_files = {
                'TP': OUTPUT_DIR / f'{prefix}_TP_in{label}_inTruth.tsv',
                'FP': OUTPUT_DIR / f'{prefix}_FP_in{label}_notTruth.tsv',
                'FN': OUTPUT_DIR / f'{prefix}_FN_not{label}_inTruth.tsv',
            }
            for kind, data in [('TP', tp), ('FP', fp), ('FN', fn)]:
                write_variants(output_files[kind], data)

            assert len(tp) + len(fp) == len(sample)
            assert len(tp) + len(fn) == len(truth)
            print(f'\n{label} vs GroundTruthIntersection.tsv')
            print(f'  TP: {len(tp):,}')
            print(f'  FP: {len(fp):,}')
            print(f'  FN: {len(fn):,}')
            print(f'  Precision: {precision:.6f}')
            print(f'  Recall:    {recall:.6f}')
            print(f'  F1:        {f1:.6f}', flush=True)
            summary.append({
                'Method': method, 'Sample': label, 'Reference': 'GroundTruthIntersection.tsv',
                'Sample_calls': len(sample), 'Reference_calls': len(truth),
                'TP': len(tp), 'FP': len(fp), 'FN': len(fn),
                'Precision': f'{precision:.6f}', 'Recall': f'{recall:.6f}',
                'F1': f'{f1:.6f}',
            })

    summary_file = OUTPUT_DIR / 'variant_comparison_summary.tsv'
    with summary_file.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_FIELDS, delimiter='\t')
        writer.writeheader()
        writer.writerows(summary)
    print(f'\nSaved 18 detail files and summary to: {OUTPUT_DIR}', flush=True)


if __name__ == '__main__':
    main()
