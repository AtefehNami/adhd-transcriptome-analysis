#!/usr/bin/env python3
"""Parse rMATS 4.4.0 per-BAM outcomes without changing any input alignment."""
import argparse
import csv
import json
import statistics
from pathlib import Path

CATEGORIES = ['USED', 'NOT_PAIRED', 'NOT_NH_1', 'NOT_EXPECTED_CIGAR', 'NOT_EXPECTED_READ_LENGTH', 'NOT_EXPECTED_STRAND', 'EXON_NOT_MATCHED_TO_ANNOTATION', 'JUNCTION_NOT_MATCHED_TO_ANNOTATION', 'CLIPPED']


def parse_outcomes(paths):
    records = {}
    for path in paths:
        current = None
        for line in path.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            if line.endswith('.bam'):
                if line in records:
                    raise ValueError(f'Duplicate BAM outcome block (do not double-count prep runs): {line}')
                current = line
                records[current] = {}
                continue
            if current is None or ': ' not in line:
                raise ValueError(f'Unexpected outcome format in {path}: {line}')
            key, count = line.rsplit(': ', 1)
            if key not in CATEGORIES + ['TOTAL_FOR_BAM'] or key in records[current]:
                raise ValueError(f'Unexpected/duplicate outcome category: {key}')
            records[current][key] = int(count)
    for bam, values in records.items():
        if set(values) != set(CATEGORIES + ['TOTAL_FOR_BAM']):
            raise ValueError(f'Missing categories for {bam}')
        if any(v < 0 for v in values.values()) or values['TOTAL_FOR_BAM'] <= 0:
            raise ValueError(f'Invalid/zero total for {bam}')
        if sum(values[c] for c in CATEGORIES) != values['TOTAL_FOR_BAM']:
            raise ValueError(f'Category sum does not equal TOTAL_FOR_BAM for {bam}')
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tmp-dir', type=Path, required=True)
    p.add_argument('--config-dir', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    a = p.parse_args()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    files = sorted(a.tmp_dir.rglob('*_read_outcomes_by_bam.txt'))
    if not files:
        raise SystemExit('No rMATS read-outcome file found.')
    records = parse_outcomes(files)
    with (a.config_dir / 'sample_metadata.tsv').open() as f:
        samples = list(csv.DictReader(f, delimiter='\t'))
    bams = []
    for filename in ['b1_ADHD.txt', 'b2_HDFn.txt']:
        bams.extend((a.config_dir / filename).read_text().strip().split(','))
    if len(bams) != 9 or len(samples) != 9 or set(bams) != set(records):
        raise SystemExit('Read-outcome BAMs do not match the nine configured BAMs exactly.')
    rows = []
    for sample, bam in zip(samples, bams):
        if Path(bam).name != sample['BAM_filename']:
            raise SystemExit('BAM order differs from sample metadata.')
        values = records[bam]
        row = {**sample, 'BAM_path': bam, **values}
        row.update({c + '_pct': 100 * values[c] / values['TOTAL_FOR_BAM'] for c in CATEGORIES + ['TOTAL_FOR_BAM']})
        row['Filtered_pct'] = 100 - row['USED_pct']
        rows.append(row)
    extreme, warnings = [], []
    # Declared operational screening rules, not rMATS criteria or hypothesis tests.
    for i, row in enumerate(rows):
        if row['USED'] == 0:
            extreme.append(f"{row['Sample']}: no USED records")
        for category in CATEGORIES:
            others = [r[category + '_pct'] for j, r in enumerate(rows) if j != i]
            median = statistics.median(others)
            mad = statistics.median(abs(v - median) for v in others)
            value = row[category + '_pct']
            outside = value < min(others) - 5 or value > max(others) + 5
            if outside and abs(value - median) > max(10, 6 * 1.4826 * mad):
                extreme.append(f"{row['Sample']}: {category}={value:.3f}%, other-sample median={median:.3f}%")
    group_rows = []
    for condition in ['ADHD', 'HDFn']:
        subset = [r for r in rows if r['Condition'] == condition]
        for category in CATEGORIES:
            values = [r[category + '_pct'] for r in subset]
            group_rows.append({'Condition': condition, 'Category': category, 'n': len(subset), 'Count': sum(r[category] for r in subset), 'Total': sum(r['TOTAL_FOR_BAM'] for r in subset), 'Mean_sample_pct': statistics.mean(values), 'Min_sample_pct': min(values), 'Max_sample_pct': max(values), 'Pooled_pct': 100 * sum(r[category] for r in subset) / sum(r['TOTAL_FOR_BAM'] for r in subset)})
    differences = {}
    for category in CATEGORIES:
        subset = [r for r in group_rows if r['Category'] == category]
        diff = subset[0]['Mean_sample_pct'] - subset[1]['Mean_sample_pct']
        differences[category] = diff
        if abs(diff) > 10:
            warnings.append(f'{category}: ADHD minus HDFn mean percentage difference is {diff:.3f} percentage points (>10).')
    for filename, table in [('rmats_read_outcomes_by_sample.tsv', rows), ('rmats_read_outcomes_by_condition.tsv', group_rows)]:
        with (a.output_dir / filename).open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(table[0]), delimiter='\t')
            w.writeheader()
            w.writerows(table)
    report = {'status': 'STOP_EXTREME_SAMPLE' if extreme else 'PASS', 'source_files': [str(f) for f in files], 'samples_processed': len(rows), 'denominator': 'Each category / rMATS TOTAL_FOR_BAM * 100. These are alignment-record outcomes, not unique fragments or unique molecules; multimapping/secondary records can contribute.', 'category_note': 'Sequential mutually exclusive rejection categories. NOT_NH_1 means NH=1 was not satisfied among records reaching that check, not the full multimapping rate.', 'extreme_rule': 'Zero USED, or any outcome percentage >max(10 percentage points, 6 scaled MAD) from the other eight samples median AND at least 5 percentage points beyond their range. Operational heuristic, not a formal statistical test.', 'group_comparability_rule': 'Warn if any category differs by >10 percentage points between unweighted group mean sample percentages.', 'group_difference_percentage_points_ADHD_minus_HDFn': differences, 'broadly_comparable_under_rule': not warnings, 'warnings': warnings, 'extreme_samples': extreme}
    (a.output_dir / 'read_outcome_qc.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))
    if extreme:
        raise SystemExit(3)


if __name__ == '__main__':
    main()
