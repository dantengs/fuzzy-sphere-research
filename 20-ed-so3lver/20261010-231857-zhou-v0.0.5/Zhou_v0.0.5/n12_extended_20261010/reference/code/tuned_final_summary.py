"""Join independently gated new-g KK and four raw OPE channels; no old-g defaults."""
import argparse,csv,hashlib,json,math
from pathlib import Path
import tomllib

CODE=Path(__file__).resolve().parent
PACKAGE='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1'
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as stream:
        for chunk in iter(lambda:stream.read(8*1024**2),b''):h.update(chunk)
    return h.hexdigest()
def near(a,b,label,atol=1e-12):
    assert math.isfinite(float(a)) and math.isfinite(float(b)) and math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=atol),label
def verify_half(halfpath,half,norm,N,g):
    assert half['N']==norm['N']==N and half['g']==norm['g']==g
    assert half['source_run_sha256']==norm['source_run_sha']
    assert half['package_sha256']==PACKAGE and half['old_eigenstates_imported'] is False
    assert half['runner_sha256']==sha(CODE/'half_tuned.jl') and half['model_sha256']==sha(CODE/'half_model.jl')
    assert half['radius_squared']==N and half['c2_density_phase']==.5
    csvpath=halfpath.with_suffix('.csv');assert half['csv_sha256']==sha(csvpath)
    with csvpath.open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
    assert len(rows)==1;row=rows[0]
    assert int(row['N'])==N and float(row['g'])==g and row['source_sector']=='half_half_weight11'
    assert row['status']=='validated_raw_finite_N_OPE_estimate'
    for label,c2 in (('phi',2),('tensor',5),('current',3)):
        near(float(row[label+'_C2']),c2,'Half state Casimir',1e-5)
        near(float(row[label+'_energy']),norm[label+'_energy'],'Half/integer anchor energy',1e-6)
    for k in ('maximum_H_residual','maximum_C2_residual'):
        assert math.isfinite(float(row[k])) and 0<=float(row[k])<=1e-6,k
    den=float(row['density_normalization_R2_N'])
    assert den==float(half['density_normalization'])==float(norm['density_normalization']) and den>1e-12
    j=float(row['amp_phi_to_J_rank1']);jb=float(row['amp_J_to_phi_rank1_m0']);t=float(row['amp_T_to_phi_rank0'])
    assert all(math.isfinite(v) for v in (j,jb,t))
    signed=abs(j+jb);assert signed<=1e-7
    assert 0<=float(half['signed_conjugacy_error'])<=1e-7 and signed<=float(half['signed_conjugacy_error'])+1e-12
    near(row['conjugacy_error'],half['conjugacy_error'],'Conjugacy receipt consistency')
    assert 0<=float(half['conjugacy_error'])<=1e-7 and abs(abs(j)-abs(jb))<=float(half['conjugacy_error'])+1e-12
    fj=math.sqrt(3)*abs(j)/den;ft=math.sqrt(2)*abs(t)/den
    near(j,half['Gamma2_rank1_phi_to_J'],'J amplitude receipt')
    for k,v in (('f_phi_phi_J',fj),('f_phi_phi_T',ft)):
        near(row[k],v,'CSV amplitude/factor normalization replay');near(half[k],v,'Half reported OPE replay')
    payloads={}
    for ell in (0,1):
        payload=halfpath.parent/'blocks'/f'L{ell}'/'eig.ckpt'/'payload.jls'
        digest=sha(payload);sidecar=(payload.parent/'sha256.txt').read_text(encoding='utf-8').strip()
        assert digest==sidecar==row[f'L{ell}_payload_sha256'],'New half eigensystem payload SHA mismatch'
        payloads[f'L{ell}']=digest
    return dict(f_phi_phi_J=fj,f_phi_phi_T=ft,signed_rank1_conjugacy_error=signed,
        scalar_reverse_independently_exported=False,scalar_conjugacy_scope='pinned measurement runner reports the rank0 reverse gate; independent T14 magnitude cross-check is required',
        csv_sha256=sha(csvpath),new_half_payload_sha256=payloads)
def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--profile',type=Path,required=True)
    p.add_argument('--post',type=Path);p.add_argument('--audit',type=Path);p.add_argument('--half',type=Path)
    a=p.parse_args();root=a.root.resolve();post=a.post or root/'results/full_post';auditfile=a.audit or root/'results/complete_independent_audit.json'
    halfpath=a.half or root/'checkpoints/half/paper_phi_phi_J.toml'
    profile=tomllib.loads(a.profile.read_text(encoding='utf-8'));N=profile['N'];g=profile['g']
    assert profile['schema']=='tuned-postprocess-v1' and g==(1.0092383457693275 if N==12 else .95)
    assert N in (4,6,8,12) and profile['source_minimum_count']==10
    audit=json.loads(auditfile.read_text(encoding='utf-8'))
    assert audit['status']=='numerical_pass_finite_window_not_CFT' and audit['all_selected_sources_covered']
    assert audit['N']==N and audit['g']==g and audit['profile_sha256']==sha(a.profile)
    assert audit['verifier_sha256']==sha(CODE/'tuned_verify_postprocess.py'),'Audit verifier source changed'
    for path,digest in audit['input_sha256'].items():assert sha(path)==digest,'Audited input changed after verification'
    assert audit['selected_source_count']==sum(c['source_count'] for c in audit['coverage'])
    normpath=post/'normalization.toml';norm=tomllib.loads(normpath.read_text(encoding='utf-8'))
    half=tomllib.loads(halfpath.read_text(encoding='utf-8'))
    assert half['N']==norm['N']==N and half['g']==norm['g']==g
    assert half['normalization_receipt_sha256']==sha(normpath)
    assert norm['source_run_sha']==audit['source_run_sha']
    assert half['source_run_sha256']==norm['source_run_sha']
    half_replay=verify_half(halfpath,half,norm,N,g)
    with (post/'ope_raw.csv').open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
    values={r['channel']:float(r['finite_N_estimate']) for r in rows}
    assert set(values)=={'phi_phi_S','phi_phi_T14','phi_phi_stress'} and len(rows)==3
    difference=abs(half_replay['f_phi_phi_T']-values['phi_phi_T14']);assert difference<1e-5
    values['phi_phi_J']=half_replay['f_phi_phi_J'];assert all(math.isfinite(v) and v>=0 for v in values.values())
    result=dict(status='tuned_g_finite_N_numerical_pipeline_complete_not_CFT_certification',N=N,g=g,
        coupling_selection='accepted finite-N stress/current-gap matching' if N==12 else 'explicit .95 low-N smoke',
        raw_OPE_magnitudes=values,T14_independent_component_difference=difference,
        KK_selected_source_count=audit['selected_source_count'],KK_coverage=audit['coverage'],
        source_run_sha=audit['source_run_sha'],profile_sha256=sha(a.profile),KK_audit_sha256=sha(auditfile),
        half_OPE_sha256=sha(halfpath),normalization_sha256=sha(normpath),half_independent_replay=half_replay,
        projected_OPE_files=sorted(f.name for f in post.glob('ope_projected*.csv')),
        limits=['selected prefix10 plus boundary-degeneracy completion; producer eigenstate metadata is unchanged',
            'finite N and finite saved energy windows','physical parity and repeated representation identities remain incomplete',
            'generator calibration and low K2 are candidate evidence, not exact CFT certification','no continuum extrapolation'])
    if N==12:
        assert profile['selection_receipt_sha256']==sha(root/'receipts/selected_g.json')=='f2ad2546709118e176b369ce6b6a36511a51a5ba19c39361211c3e972e37c390'
        result['coupling_selection_receipt_sha256']=profile['selection_receipt_sha256']
    target=root/'results/final_summary.json';target.parent.mkdir(parents=True,exist_ok=True)
    text=json.dumps(result,indent=2,allow_nan=False)+'\n'
    if target.exists():assert target.read_text(encoding='utf-8')==text,'Refusing changed final result'
    else:target.write_text(text,encoding='utf-8')
    output=root/'results/final_raw_ope.csv'
    with output.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(['N','g','channel','finite_N_magnitude','status'])
        for name,value in values.items():w.writerow([N,g,name,value,'raw_finite_N_estimate'])
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
