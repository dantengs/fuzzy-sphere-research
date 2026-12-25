"""Test final_summary's schema/gates with explicitly synthetic half-sector data.

Real, pinned KK/normalization/raw-OPE reference bytes are copied read-only into
a temporary directory. ONLY half-sector values are synthetic. Temporary final
summaries are deleted; the retained receipt contains test outcomes, not N12
physics results. Run after freezing final_summary.py and its half CSV schema.
"""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tomllib
import uuid


ROOT = Path(__file__).resolve().parent.parent
REF = ROOT / 'receipts/reference_results'
SCRIPT = ROOT / 'code/final_summary.py'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_toml(path, fields):
    def value(x):
        if isinstance(x, bool):
            return str(x).lower()
        if isinstance(x, str):
            return json.dumps(x, ensure_ascii=False)
        return repr(x)
    path.write_text(''.join(f'{k} = {value(v)}\n' for k, v in sorted(fields.items())), encoding='utf-8')


def fixture(path, case):
    post = path / 'results/full_post'
    halfdir = path / 'checkpoints/half'
    post.mkdir(parents=True); halfdir.mkdir(parents=True); (path/'code').mkdir()
    (path/'FIXTURE_ONLY.txt').write_text('Synthetic half-sector schema test. NOT a physical N12 result.\n')
    for name in ('normalization.toml', 'ope_raw.csv'):
        shutil.copyfile(REF/name, post/name)
    shutil.copyfile(REF/'complete_independent_audit.json', path/'results/complete_independent_audit.json')
    # This copy exercises required audit schema in a fixture; it is not a new KK replay.
    shutil.copyfile(REF/'complete_independent_audit.json', path/'results/reused_KK_reaudit.json')
    shutil.copyfile(ROOT/'code/import_manifest.toml', path/'code/import_manifest.toml')
    m = tomllib.loads((path/'code/import_manifest.toml').read_text())
    norm = tomllib.loads((post/'normalization.toml').read_text())
    raw = list(csv.DictReader((post/'ope_raw.csv').open()))
    tensor = next(float(r['finite_N_estimate']) for r in raw if r['channel']=='phi_phi_T14')
    den = norm['density_normalization']; fj = 0.75  # Deliberately synthetic test value.
    ampj = fj*den/math.sqrt(3); ampt = tensor*den/math.sqrt(2)
    source = m['files']
    row = dict(N=12, g=m['g'], source_sector='half_half_weight11', phi_L0_index=1,
        phi_energy=norm['phi_energy'], phi_C2=2, current_L1_index=1,
        current_energy=norm['current_energy'], current_C2=3, tensor_L0_index=2,
        tensor_energy=norm['tensor_energy'], tensor_C2=5, dim_L0=28586486, dim_L1=85263014,
        amp_phi_to_J_rank1=ampj, amp_J_to_phi_rank1_m0=-ampj,
        amp_T_to_phi_rank0=ampt, density_normalization_R2_N=den,
        f_phi_phi_J=fj, f_phi_phi_T=tensor, conjugacy_error=0.,
        maximum_H_residual=1e-12, maximum_C2_residual=1e-12,
        L0_payload_sha256=source['blocks/L0/eig.ckpt/payload.jls'],
        L1_payload_sha256=hashlib.sha256(b'SYNTHETIC_HALF_L1_FIXTURE_NOT_PHYSICS').hexdigest(),
        status='validated_raw_finite_N_OPE_mixed_checkpoint_origins')
    report = dict(N=12,g=m['g'],radius_squared=12,status=row['status'],
        f_phi_phi_J=fj,f_phi_phi_T=tensor,Gamma2_rank1_phi_to_J=ampj,
        reverse_rank1_div_sqrt3=-ampj,Gamma2_rank0_T_to_phi=ampt,
        density_normalization=den,normalization_receipt_sha256=sha(post/'normalization.toml'),
        phi_energy=norm['phi_energy'],tensor_energy=norm['tensor_energy'],current_energy=norm['current_energy'],
        magnitude_conjugacy_error=0.,signed_conjugacy_error=0.,
        rank1_relation='reverse/sqrt(3) = -conj(forward)',
        legacy_package_sha256='5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b',
        optimized_package_sha256='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1',
        legacy_runner_sha256=m['legacy_runner_sha256'],new_runner_sha256=sha(ROOT/'code/half_resume.jl'),
        legacy_segment_payload_sha256=source['segment.ckpt/payload.jls'],
        legacy_L0_payload_sha256=source['blocks/L0/eig.ckpt/payload.jls'],
        legacy_L0_index_sha256=source['blocks/L0/eig.ckpt/index.jls'],
        new_L1_payload_sha256=row['L1_payload_sha256'],
        import_manifest_sha256=sha(path/'code/import_manifest.toml'),
        frozen_source_run_sha256=m['frozen_run_sha256'],legacy_metadata_unchanged=True,
        solver='ordinary GetEigensystem, default Lanczos; no LockedLanczos',
        interpretation='SYNTHETIC SCHEMA FIXTURE ONLY; NEVER PHYSICAL N12 OUTPUT')
    if case=='J_arithmetic': row['amp_phi_to_J_rank1'] *= 1.01
    if case=='T_cross_component':
        report['f_phi_phi_T'] += 1e-3
        row['f_phi_phi_T'] = report['f_phi_phi_T']
        row['amp_T_to_phi_rank0'] = report['f_phi_phi_T']*den/math.sqrt(2)
        report['Gamma2_rank0_T_to_phi'] = row['amp_T_to_phi_rank0']
    if case=='H_residual': row['maximum_H_residual']=1e-3
    if case=='C2_residual': row['maximum_C2_residual']=1e-3
    if case=='conjugacy': row['conjugacy_error']=1e-3
    if case=='signed_conjugacy': report['signed_conjugacy_error']=1e-3
    if case=='normalization': report['normalization_receipt_sha256']='0'*64
    if case=='legacy_package': report['legacy_package_sha256']=report['optimized_package_sha256']
    if case=='optimized_package': report['optimized_package_sha256']=report['legacy_package_sha256']
    if case=='origin_flag': report['legacy_metadata_unchanged']=False
    if case=='legacy_L0_identity': report['legacy_L0_payload_sha256']='0'*64
    buf=io.StringIO(newline=''); w=csv.DictWriter(buf,fieldnames=list(row)); w.writeheader(); w.writerow(row)
    csvpath=halfdir/'paper_phi_phi_J.csv'; csvpath.write_text(buf.getvalue(),encoding='utf-8',newline='')
    report['csv_sha256']=sha(csvpath)
    if case=='csv_digest': report['csv_sha256']='0'*64
    write_toml(halfdir/'paper_phi_phi_J.toml',report)


def main():
    cases=['valid','csv_digest','J_arithmetic','T_cross_component','H_residual','C2_residual',
           'conjugacy','signed_conjugacy','normalization','legacy_package','optimized_package','origin_flag','legacy_L0_identity']
    outcomes=[]
    for case in cases:
        # Windows Python 3.14's mode-0700 TemporaryDirectory can exclude the
        # sandbox's access SID. Use ordinary inherited workspace permissions.
        parent=(ROOT/'reviewer_fixtures').resolve(); parent.mkdir(exist_ok=True)
        path=parent/('summary_'+uuid.uuid4().hex); path.mkdir()
        try:
            fixture(path,case)
            p=subprocess.run([sys.executable,str(SCRIPT),str(path)],capture_output=True,text=True)
            expected=(case=='valid'); accepted=(p.returncode==0)
            if expected and accepted:
                result=json.loads((path/'results/final_summary.json').read_text())
                assert result['KK_original_source_count']==41 and not result['coupling_tuned']
                assert result['legacy_L0_recomputed'] is False
                assert set(result['raw_OPE_magnitudes'])=={'phi_phi_S','phi_phi_T14','phi_phi_stress','phi_phi_J'}
            outcomes.append(dict(case=case,expected_acceptance=expected,accepted=accepted,passed=accepted==expected))
            if expected and not accepted:
                outcomes[-1]['failure_stderr']=p.stderr[-1200:]
        finally:
            resolved=path.resolve()
            assert resolved.parent==parent and resolved.name.startswith('summary_') and not path.is_symlink()
            shutil.rmtree(resolved)
    report=dict(status='PASS' if all(r['passed'] for r in outcomes) else 'FAIL',
        scope='Synthetic half-sector summary-schema/gate tests only. No physical N12 result generated or retained.',
        summary_source_sha256=sha(SCRIPT),half_resume_source_sha256=sha(ROOT/'code/half_resume.jl'),
        reference_sha256={p.name:sha(p) for p in REF.iterdir() if p.is_file()},cases=outcomes,
        temporary_fixture_outputs_deleted=True)
    dest=ROOT/'receipts/reviewer_summary_fixture_test.json'; dest.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['status']=='PASS' else 1


if __name__=='__main__':
    raise SystemExit(main())
