#!/usr/bin/env python3
"""Read-only validation of this study's exact nine BAMs; generate ordered lists."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

SAMPLES = [f'AN_002{clone}-{i}' for clone in 'AB' for i in range(1, 4)] + [f'AN_HDFn-{i}' for i in range(1, 4)]


def snapshot(paths):
    return {str(p): {'size': p.stat().st_size, 'mtime_ns': p.stat().st_mtime_ns} for p in paths}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bam-dir', type=Path, required=True)
    p.add_argument('--gtf', type=Path, required=True)
    p.add_argument('--config-dir', type=Path, required=True)
    p.add_argument('--metadata-dir', type=Path, required=True)
    p.add_argument('--verify-unchanged', action='store_true')
    a = p.parse_args()
    a.metadata_dir.mkdir(parents=True, exist_ok=True)
    manifest = a.metadata_dir / 'input_file_snapshot.json'
    if a.verify_unchanged:
        before = json.loads(manifest.read_text())
        after = snapshot([Path(x) for x in before])
        changed = [x for x in before if before[x] != after[x]]
        (a.metadata_dir / 'input_unchanged_verification.json').write_text(json.dumps({'unchanged': not changed, 'changed': changed, 'method': 'size and nanosecond modification time; not a whole-BAM checksum'}, indent=2) + '\n')
        if changed:
            raise SystemExit(f'Input metadata changed: {changed}')
        print('BAM, BAI and GTF sizes/modification times unchanged.')
        return
    with (a.config_dir / 'sample_metadata.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    errors = []
    expected_groups = ['ADHD'] * 6 + ['HDFn'] * 3
    if [r['Sample'] for r in rows] != SAMPLES:
        errors.append('Sample names/order differ from the prespecified nine samples.')
    if [r['Condition'] for r in rows] != expected_groups:
        errors.append('Group orientation/count/order is not ADHD n=6 then HDFn n=3.')
    if [r['Clone'] for r in rows] != ['A'] * 3 + ['B'] * 3 + ['HDFn'] * 3:
        errors.append('Clone metadata mismatch.')
    expected_files = {s + '.full.sorted.bam' for s in SAMPLES}
    actual_files = {x.name for x in a.bam_dir.glob('*.bam')}
    if actual_files != expected_files:
        errors.append(f'BAM filename mismatch: missing={sorted(expected_files-actual_files)}, unexpected={sorted(actual_files-expected_files)}')
    if not a.gtf.is_file() or a.gtf.stat().st_size == 0:
        errors.append(f'GTF missing/empty: {a.gtf}')
    bam_paths, input_paths, audit = [], [], []
    for r in rows:
        bam = (a.bam_dir / r['BAM_filename']).resolve()
        reasons = []
        if r['BAM_filename'] != r['Sample'] + '.full.sorted.bam':
            reasons.append('BAM_filename does not match exact sample name')
        exists = bam.is_file() and bam.stat().st_size > 0
        indices = [x for x in (Path(str(bam) + '.bai'), bam.with_suffix('.bai')) if x.is_file() and x.stat().st_size > 0]
        if not exists:
            reasons.append('BAM missing/empty')
        if not indices:
            reasons.append('BAI missing/empty')
        result = subprocess.run(['samtools', 'quickcheck', '-v', str(bam)], capture_output=True, text=True) if exists else None
        if result is None or result.returncode:
            reasons.append('samtools quickcheck failed')
        if bam in bam_paths:
            reasons.append('Duplicate BAM path')
        if exists and any(bam.samefile(x) for x in bam_paths if x.exists()):
            reasons.append('Duplicate underlying BAM file')
        bam_paths.append(bam)
        if exists:
            input_paths.append(bam)
            header = subprocess.run(['samtools', 'view', '-H', str(bam)], capture_output=True, text=True, check=True).stdout
            (a.metadata_dir / (r['Sample'] + '.bam_header.sam')).write_text(header)
        input_paths.extend(indices)
        audit.append({'Sample': r['Sample'], 'Condition': r['Condition'], 'BAM_path': str(bam), 'BAM_exists': exists, 'BAI_paths': ','.join(map(str, indices)), 'BAI_exists': bool(indices), 'quickcheck': 'PASS' if result and result.returncode == 0 else 'FAIL', 'quickcheck_message': ((result.stdout + result.stderr).strip() if result else '').replace('\n', ' | '), 'unique_path': bam_paths.count(bam) == 1, 'Status': 'FAIL' if reasons else 'PASS', 'Details': '; '.join(reasons)})
        errors.extend(f"{r['Sample']}: {reason}" for reason in reasons)
    g1 = [str(bam) for r, bam in zip(rows, bam_paths) if r['Condition'] == 'ADHD']
    g2 = [str(bam) for r, bam in zip(rows, bam_paths) if r['Condition'] == 'HDFn']
    if set(g1) & set(g2):
        errors.append('BAM present in both groups')
    for r in audit:
        r['Directory_BAM_count'] = len(actual_files)
        r['ADHD_n'] = len(g1)
        r['HDFn_n'] = len(g2)
        r['No_group_overlap'] = not bool(set(g1) & set(g2))
        r['Overall_status'] = 'FAIL' if errors else 'PASS'
    with (a.metadata_dir / 'rmats_input_validation.tsv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(audit[0]) if audit else ['Overall_status'], delimiter='\t')
        w.writeheader()
        w.writerows(audit)
    (a.metadata_dir / 'input_validation_errors.json').write_text(json.dumps(errors, indent=2) + '\n')
    if errors:
        raise SystemExit('\n'.join(errors))
    for group, bams in [('b1_ADHD', g1), ('b2_HDFn', g2)]:
        target = a.config_dir / (group + '.txt')
        text = ','.join(bams) + '\n'
        if target.exists() and target.read_text() != text:
            raise SystemExit(f'Existing list differs from metadata: {target}')
        target.write_text(text)
    input_paths.append(a.gtf.resolve())
    manifest.write_text(json.dumps(snapshot(input_paths), indent=2) + '\n')
    with a.gtf.open('rb') as f:
        digest = hashlib.file_digest(f, 'sha256').hexdigest()
    (a.metadata_dir / 'gtf_sha256.txt').write_text(f'{digest}  {a.gtf.resolve()}\n')
    print('PASS: exactly nine BAMs; ADHD b1 n=6; HDFn b2 n=3; all indexes present; all quickchecks passed; no duplicates or overlap.')


if __name__ == '__main__':
    main()
