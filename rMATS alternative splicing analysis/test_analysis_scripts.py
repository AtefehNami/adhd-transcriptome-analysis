#!/usr/bin/env python3
"""Synthetic edge-case checks; never reads or changes study BAMs."""
import csv
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if ROOT.name == 'code':
    ROOT = ROOT.parent


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / 'code' / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    summary = load('summarize_rmats_results')
    qc = load('qc_rmats_read_outcomes')
    assert summary.psi('0.2,NA,0.4', 3) == (0.30000000000000004, 1)
    for bad in ['0.1,0.2', '0.1,1.1,0.3']:
        try:
            summary.psi(bad, 3)
        except ValueError:
            pass
        else:
            raise AssertionError('Invalid PSI accepted')
    with tempfile.TemporaryDirectory(prefix='rmats_script_test_') as tmp:
        base = Path(tmp)
        config, raw, out = [base / p for p in ['config', 'raw', 'out']]
        config.mkdir(); raw.mkdir()
        shutil.copyfile(ROOT / 'config/sample_metadata.tsv', config / 'sample_metadata.tsv')
        samples = list(csv.DictReader((config / 'sample_metadata.tsv').open(), delimiter='\t'))
        for name, condition in [('b1_ADHD', 'ADHD'), ('b2_HDFn', 'HDFn')]:
            (config / (name + '.txt')).write_text(','.join('/synthetic/' + r['BAM_filename'] for r in samples if r['Condition'] == condition) + '\n')
        for e in summary.EVENTS:
            for name in [f'fromGTF.{e}.txt', f'JC.raw.input.{e}.txt', f'JCEC.raw.input.{e}.txt', f'individualCounts.{e}.txt']:
                (raw / name).write_text('synthetic\n')
            for method in ['JC', 'JCEC']:
                columns = ['ID', 'GeneID', 'geneSymbol', 'chr', 'strand'] + summary.COORDS[e] + ['IJC_SAMPLE_1', 'SJC_SAMPLE_1', 'IJC_SAMPLE_2', 'SJC_SAMPLE_2', 'IncLevel1', 'IncLevel2', 'IncLevelDifference', 'PValue', 'FDR']
                with (raw / f'{e}.MATS.{method}.txt').open('w', newline='') as f:
                    w = csv.DictWriter(f, fieldnames=columns, delimiter='\t'); w.writeheader()
                    # Exact threshold, below delta threshold, above FDR threshold,
                    # opposite direction across methods, missing PSI, negative hit.
                    cases = [('0.2', '0.1', '0.1', '0.05'), ('0.199', '0.1', '0.099', '0.01'), ('0.4', '0.1', '0.3', '0.0501'), ('0.4', '0.1', '0.3', '0.01'), ('NA', '0.1', 'NA', 'NA'), ('0.1', '0.4', '-0.3', '0.01')]
                    if method == 'JCEC':
                        cases[3] = ('0.1', '0.4', '-0.3', '0.01')
                        cases.append(('0.19', '0.1', '0.09', '0.01'))
                    for i, (psi1, psi2, delta, fdr) in enumerate(cases):
                        r = {c: str(100 + j + i * 100) for j, c in enumerate(summary.COORDS[e])}
                        r.update(ID=str(i), GeneID='ENSG_TEST', geneSymbol='TEST', chr='1', strand='+', IJC_SAMPLE_1=','.join(['10'] * 6), SJC_SAMPLE_1=','.join(['10'] * 6), IJC_SAMPLE_2=','.join(['10'] * 3), SJC_SAMPLE_2=','.join(['10'] * 3), IncLevel1=','.join([psi1] * 6), IncLevel2=','.join([psi2] * 3), IncLevelDifference=delta, PValue=fdr, FDR=fdr)
                        w.writerow(r)
        (raw / 'summary.txt').write_text('synthetic\n')
        cmd = [sys.executable, str(ROOT / 'code/summarize_rmats_results.py'), '--rmats-dir', str(raw), '--config-dir', str(config), '--output-dir', str(out)]
        subprocess.run(cmd, check=True, capture_output=True, text=True)
        report = json.loads((out / 'summary_qc.json').read_text())
        assert report['high_confidence_count'] == 10
        assert all(r['Significant JC'] == 3 and r['Significant JCEC'] == 3 and r['Total JC tested'] == 5 for r in report['summary'])
        assert all(v == 2 for v in report['high_confidence_by_event'].values())
        assert all(v['JCEC_only_IDs'] == 1 for v in report['method_event_overlap'].values())
        b1 = config / 'b1_ADHD.txt'; b2 = config / 'b2_HDFn.txt'
        original = b1.read_text(); b1.write_text(b2.read_text())
        assert subprocess.run(cmd, capture_output=True).returncode != 0
        b1.write_text(original)
        target = raw / 'SE.MATS.JC.txt'
        original = target.read_text(); target.write_text(original.replace('\t0.1\t0.05\t0.05', '\t-0.1\t0.05\t0.05', 1))
        assert subprocess.run(cmd, capture_output=True).returncode != 0
        outcomes = base / 'x_read_outcomes_by_bam.txt'
        outcomes.write_text('/synthetic/a.bam\n' + ''.join(f'{c}: {90 if c == "USED" else 10 if c == "NOT_NH_1" else 0}\n' for c in qc.CATEGORIES) + 'TOTAL_FOR_BAM: 100\n')
        assert qc.parse_outcomes([outcomes])['/synthetic/a.bam']['USED'] == 90
        try:
            qc.parse_outcomes([outcomes, outcomes])
        except ValueError:
            pass
        else:
            raise AssertionError('Duplicate outcome file was accepted')
    print('PASS: inclusive thresholds, negative direction, concordance exclusion, method-specific event sets, missing PSI, group reversal, sign reversal, invalid PSI, outcome totals and duplicate blocks.')


if __name__ == '__main__':
    main()
