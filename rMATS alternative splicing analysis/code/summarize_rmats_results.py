#!/usr/bin/env python3
"""Audit all ten rMATS tables and apply FDR <=0.05 AND abs(dPSI) >=0.10."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

EVENTS = ['SE', 'A5SS', 'A3SS', 'MXE', 'RI']
COORDS = {
    'SE': ['exonStart_0base', 'exonEnd', 'upstreamES', 'upstreamEE', 'downstreamES', 'downstreamEE'],
    'A5SS': ['longExonStart_0base', 'longExonEnd', 'shortES', 'shortEE', 'flankingES', 'flankingEE'],
    'A3SS': ['longExonStart_0base', 'longExonEnd', 'shortES', 'shortEE', 'flankingES', 'flankingEE'],
    'MXE': ['1stExonStart_0base', '1stExonEnd', '2ndExonStart_0base', '2ndExonEnd', 'upstreamES', 'upstreamEE', 'downstreamES', 'downstreamEE'],
    'RI': ['riExonStart_0base', 'riExonEnd', 'upstreamES', 'upstreamEE', 'downstreamES', 'downstreamEE'],
}
MISSING = {'', 'NA', 'NAN', 'NONE'}


def numeric(value):
    if str(value).upper() in MISSING:
        return float('nan')
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f'Non-finite numeric value: {value}')
    return result


def psi(raw, n):
    parts = str(raw).split(',')
    if len(parts) == 1 and parts[0].upper() in MISSING:
        parts *= n  # wholly missing group; documented in MissingPSI and raw columns
    if len(parts) != n:
        raise ValueError(f'Expected {n} PSI entries, found {len(parts)}: {raw}')
    values = [numeric(v) for v in parts]
    usable = [v for v in values if math.isfinite(v)]
    if any(not 0 <= v <= 1 for v in usable):
        raise ValueError(f'PSI outside [0,1]: {raw}')
    return (sum(usable) / len(usable) if usable else float('nan'), n - len(usable))


def save(df, path):
    df.to_csv(path, sep='\t', index=False, na_rep='NA')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rmats-dir', required=True, type=Path)
    p.add_argument('--config-dir', required=True, type=Path)
    p.add_argument('--output-dir', required=True, type=Path)
    a = p.parse_args()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    with (a.config_dir / 'sample_metadata.tsv').open() as f:
        metadata = list(csv.DictReader(f, delimiter='\t'))
    if [r['Condition'] for r in metadata] != ['ADHD'] * 6 + ['HDFn'] * 3:
        raise SystemExit('Sample metadata group/order mismatch.')
    for filename, condition in [('b1_ADHD.txt', 'ADHD'), ('b2_HDFn.txt', 'HDFn')]:
        observed = [Path(v).name for v in (a.config_dir / filename).read_text().strip().split(',')]
        expected = [r['BAM_filename'] for r in metadata if r['Condition'] == condition]
        if observed != expected:
            raise SystemExit(f'Group reversal/order mismatch in {filename}')
    required = ['summary.txt']
    for event in EVENTS:
        required.extend([f'{event}.MATS.{method}.txt' for method in ['JC', 'JCEC']])
        required.extend([f'fromGTF.{event}.txt', f'JC.raw.input.{event}.txt', f'JCEC.raw.input.{event}.txt', f'individualCounts.{event}.txt'])
    inventory = [{'Filename': f, 'Exists': (a.rmats_dir / f).is_file(), 'Bytes': (a.rmats_dir / f).stat().st_size if (a.rmats_dir / f).is_file() else 0} for f in required]
    save(pd.DataFrame(inventory), a.output_dir / 'required_output_validation.tsv')
    if any(not r['Exists'] or not r['Bytes'] for r in inventory):
        raise SystemExit('Required output missing/empty; see required_output_validation.tsv')
    tables, selected, qc, summary, concordant = {}, {}, [], [], []
    method_overlap = {}
    for event in EVENTS:
        for method in ['JC', 'JCEC']:
            source = a.rmats_dir / f'{event}.MATS.{method}.txt'
            df = pd.read_csv(source, sep='\t', dtype=str, keep_default_na=False)
            required_cols = ['ID', 'GeneID', 'chr', 'strand', 'IncLevel1', 'IncLevel2', 'IncLevelDifference', 'PValue', 'FDR'] + COORDS[event]
            if set(required_cols) - set(df.columns):
                raise ValueError(f'Missing columns in {source}: {set(required_cols)-set(df.columns)}')
            if df.ID.duplicated().any():
                raise ValueError(f'Duplicate event IDs in {source}')
            if 'ID.1' in df and not df.ID.eq(df['ID.1']).all():
                raise ValueError(f'Annotation/count IDs differ in {source}')
            means1, missing1 = [], []
            means2, missing2 = [], []
            for raw1, raw2 in zip(df.IncLevel1, df.IncLevel2):
                mean1, miss1 = psi(raw1, 6)
                mean2, miss2 = psi(raw2, 3)
                means1.append(mean1); missing1.append(miss1)
                means2.append(mean2); missing2.append(miss2)
            for col, n in [('IJC_SAMPLE_1', 6), ('SJC_SAMPLE_1', 6), ('IJC_SAMPLE_2', 3), ('SJC_SAMPLE_2', 3)]:
                for raw in df[col]:
                    entries = raw.split(',')
                    if len(entries) != n or any(int(v) < 0 for v in entries):
                        raise ValueError(f'Invalid count vector {source} {col}: {raw}')
            delta = df.IncLevelDifference.map(numeric).astype(float)
            fdr = df.FDR.map(numeric).astype(float)
            pvalue = df.PValue.map(numeric).astype(float)
            if ((delta.abs() > 1) | (fdr.notna() & ~fdr.between(0, 1)) | (pvalue.notna() & ~pvalue.between(0, 1))).any():
                raise ValueError(f'Invalid delta PSI/FDR/PValue in {source}')
            difference = pd.Series(np.array(means1) - np.array(means2), index=df.index, dtype=float)
            # rMATS reports PSI and differences rounded to 3 decimal places.
            deviation = (delta - difference).abs()
            if (delta.notna() & difference.isna()).any() or (deviation > 0.001501).any():
                raise ValueError(f'ADHD-minus-HDFn difference check failed in {source}')
            df['EventType'] = event
            df['CountMethod'] = method
            df['Comparison'] = 'ADHD_vs_HDFn'
            df['Group1'] = 'ADHD'
            df['Group2'] = 'HDFn'
            df['MeanPSI_ADHD'] = means1
            df['MeanPSI_HDFn'] = means2
            df['DeltaPSI'] = delta  # exact numeric copy of IncLevelDifference, never reversed
            df['Direction'] = ['missing' if pd.isna(v) else 'higher inclusion in ADHD' if v > 0 else 'lower inclusion in ADHD' if v < 0 else 'no difference' for v in delta]
            df['MissingPSI_ADHD'] = missing1
            df['MissingPSI_HDFn'] = missing2
            tested = fdr.notna() & pvalue.notna()
            significant = tested & fdr.le(0.05) & delta.abs().ge(0.10)
            df['StatisticallyTested'] = tested
            df['Significant_FDR005_absDeltaPSI010'] = significant
            tables[event, method] = df
            selected[event, method] = df.loc[significant].copy()
            qc.append({'EventType': event, 'CountMethod': method, 'Total_rows': len(df), 'Total_tested': int(tested.sum()), 'Missing_FDR': int(fdr.isna().sum()), 'Missing_PValue': int(pvalue.isna().sum()), 'Missing_DeltaPSI': int(delta.isna().sum()), 'Missing_PSI_ADHD_values': sum(missing1), 'Missing_PSI_HDFn_values': sum(missing2), 'Events_with_missing_PSI': int(((df.MissingPSI_ADHD > 0) | (df.MissingPSI_HDFn > 0)).sum()), 'Max_delta_vs_rounded_means_error': float(deviation.max()) if deviation.notna().any() else None, 'Status': 'PASS'})
        left, right = tables[event, 'JC'], tables[event, 'JCEC']
        keys = ['ID', 'GeneID', 'chr', 'strand'] + COORDS[event]
        # Same-run event ID must map to exactly the same gene/strand/coordinates.
        # rMATS filters count files per method, so final ID sets can differ.
        common = sorted(set(left.ID) & set(right.ID))
        method_overlap[event] = {'shared_IDs': len(common), 'JC_only_IDs': len(set(left.ID) - set(right.ID)), 'JCEC_only_IDs': len(set(right.ID) - set(left.ID))}
        lkeys, rkeys = left.set_index('ID')[keys[1:]], right.set_index('ID')[keys[1:]]
        if not lkeys.loc[common].equals(rkeys.loc[common]):
            raise ValueError(f'JC/JCEC coordinate mismatch for {event}')
        joined = selected[event, 'JC'].merge(selected[event, 'JCEC'], on=keys + ['EventType', 'Comparison', 'Group1', 'Group2'], suffixes=('_JC', '_JCEC'), validate='one_to_one')
        joined = joined.loc[joined.DeltaPSI_JC * joined.DeltaPSI_JCEC > 0]
        concordant.append(joined)
        row = {'Event type': event}
        for method in ['JC', 'JCEC']:
            df, sig = tables[event, method], selected[event, method]
            row[f'Total {method} tested'] = int(df.StatisticallyTested.sum())
            row[f'Significant {method}'] = len(sig)
            row[f'ADHD higher inclusion {method}'] = int(sig.DeltaPSI.gt(0).sum())
            row[f'ADHD lower inclusion {method}'] = int(sig.DeltaPSI.lt(0).sum())
        summary.append(row)
    # Only publish summary tables after all ten tables pass the checks.
    for (event, method), df in tables.items():
        save(df, a.output_dir / f'all_events_{event}_{method}.tsv')
        save(selected[event, method], a.output_dir / f'significant_{event}_{method}.tsv')
    for method in ['JC', 'JCEC']:
        save(pd.concat([selected[e, method] for e in EVENTS], ignore_index=True, sort=False), a.output_dir / f'all_significant_{method}.tsv')
    concordance = pd.concat(concordant, ignore_index=True, sort=False)
    save(concordance, a.output_dir / 'high_confidence_JC_JCEC_concordant.tsv')
    save(pd.DataFrame(summary), a.output_dir / 'rmats_event_summary.tsv')
    save(pd.DataFrame(qc), a.output_dir / 'psi_sanity_checks.tsv')
    report = {'status': 'PASS', 'comparison': 'ADHD_vs_HDFn', 'group1': 'ADHD', 'group1_n': 6, 'group2': 'HDFn', 'group2_n': 3, 'DeltaPSI_definition': 'numeric IncLevelDifference = ADHD minus HDFn', 'mean_PSI_definition': 'arithmetic mean over nonmissing per-sample PSI; missing values are never zero-filled', 'rounding_tolerance': 0.001501, 'FDR_max': 0.05, 'abs_DeltaPSI_min': 0.10, 'tested_definition': 'finite PValue and FDR; output row counts and missing values separately in psi_sanity_checks.tsv', 'high_confidence_count': len(concordance), 'high_confidence_by_event': {e: len(d) for e, d in zip(EVENTS, concordant)}, 'method_event_overlap': method_overlap, 'summary': summary}
    (a.output_dir / 'summary_qc.json').write_text(json.dumps(report, indent=2) + '\n')
    print(pd.DataFrame(summary).to_string(index=False))
    print(f'High-confidence JC/JCEC concordant events: {len(concordance)}')


if __name__ == '__main__':
    main()
