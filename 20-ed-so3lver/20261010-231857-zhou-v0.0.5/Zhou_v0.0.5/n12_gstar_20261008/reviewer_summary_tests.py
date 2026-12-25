"""Independent actual-low-N replay and deliberately corrupted receipt rejection.

Corruption cases are synthetic, never production evidence. No producer files change.
"""
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import uuid
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CODE = ROOT / 'code'

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def replace_key(p, key, value):
    text, n = re.subn(r'^' + re.escape(key) + r' = .*$', key + ' = ' + value,
                      p.read_text(encoding='utf-8'), flags=re.M)
    assert n == 1, key
    p.write_text(text, encoding='utf-8')

def main():
    base = ROOT / 'reviewer_fixtures'
    base.mkdir(exist_ok=True)
    work = base / str(uuid.uuid4())
    work.mkdir()
    cases = []
    try:
        for n in (4, 6):
            names = ['valid_actual_low_N'] if n == 4 else [
                'valid_actual_low_N', 'old_g', 'old_producer', 'old_eigenstates',
                'wrong_runner', 'wrong_model', 'stale_norm_sha', 'reported_J',
                'wrong_denominator', 'signed_reverse', 'large_H_residual',
                'changed_payload', 'changed_CSV_bytes']
            for name in names:
                case = work / f'N{n}_{name}'
                half = case / 'half'
                shutil.copytree(CODE / f'half_tests/N{n}_measured_v2', half)
                receipt = half / 'paper_phi_phi_J.toml'
                csvpath = receipt.with_suffix('.csv')
                edits = {'old_g': ('g', '0.9437'), 'old_producer': ('package_sha256', '"old"'),
                    'old_eigenstates': ('old_eigenstates_imported', 'true'),
                    'wrong_runner': ('runner_sha256', '"wrong"'),
                    'wrong_model': ('model_sha256', '"wrong"'),
                    'stale_norm_sha': ('normalization_receipt_sha256', '"wrong"'),
                    'reported_J': ('f_phi_phi_J', '9.0')}
                if name in edits:
                    replace_key(receipt, *edits[name])
                if name in ('wrong_denominator', 'signed_reverse', 'large_H_residual'):
                    with csvpath.open(encoding='utf-8', newline='') as f:
                        reader = csv.DictReader(f)
                        fields, rows = reader.fieldnames, list(reader)
                    if name == 'wrong_denominator':
                        rows[0]['density_normalization_R2_N'] = '0.9'
                        replace_key(receipt, 'density_normalization', '0.9')
                    elif name == 'signed_reverse':
                        rows[0]['amp_J_to_phi_rank1_m0'] = rows[0]['amp_phi_to_J_rank1']
                    else:
                        rows[0]['maximum_H_residual'] = '0.1'
                    with csvpath.open('w', encoding='utf-8', newline='') as f:
                        w = csv.DictWriter(f, fieldnames=fields)
                        w.writeheader(); w.writerows(rows)
                    replace_key(receipt, 'csv_sha256', '"' + sha(csvpath) + '"')
                if name == 'changed_payload':
                    p = half / 'blocks/L1/eig.ckpt/payload.jls'
                    with p.open('ab') as f:
                        f.write(b'corruption-test')
                if name == 'changed_CSV_bytes':
                    with csvpath.open('a') as f:
                        f.write('\n')
                cmd = [sys.executable, str(CODE / 'tuned_final_summary.py'), str(case),
                    '--profile', str(CODE / f'post_tests/profile_n{n}_final.toml'),
                    '--post', str(CODE / f'post_tests/N{n}_final_v2_post'),
                    '--audit', str(ROOT / f'reviewer_N{n}_independent_audit.json'),
                    '--half', str(receipt)]
                result = subprocess.run(cmd, text=True, capture_output=True)
                wanted = name == 'valid_actual_low_N'
                assert (result.returncode == 0) == wanted, (n, name, result.stdout, result.stderr)
                item = dict(N=n, case=name, expected_accept=wanted, passed=True)
                if wanted:
                    summary = json.loads((case / 'results/final_summary.json').read_text())
                    item.update(OPE=summary['raw_OPE_magnitudes'],
                                T14_difference=summary['T14_independent_component_difference'])
                cases.append(item)
        out = dict(status='PASS', scope='actual N4/N6 .95 summaries plus synthetic rejection cases; no N12 result',
                   summary_sha256=sha(CODE / 'tuned_final_summary.py'),
                   verifier_sha256=sha(CODE / 'tuned_verify_postprocess.py'), cases=cases)
        (ROOT / 'reviewer_summary_tests.json').write_text(json.dumps(out, indent=2) + '\n', encoding='utf-8')
        print(json.dumps(out, indent=2))
    finally:
        assert work.resolve().parent == base.resolve() and not work.is_symlink()
        shutil.rmtree(work)

if __name__ == '__main__':
    main()
