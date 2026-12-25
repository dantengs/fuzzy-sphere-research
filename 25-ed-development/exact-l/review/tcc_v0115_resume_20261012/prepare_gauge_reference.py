"""Export audited reference matrices without eigenvectors for gauge comparison."""
import pathlib, csv, json, numpy as np, hashlib
root=pathlib.Path(__file__).parent/'bundle/reference_3270/gauge';root.mkdir(parents=True,exist_ok=True)
base=pathlib.Path('n11_cpu_opt_20261010/receipts/final_3270')
export=base/'audit/full_export-3270.json';exportsha=hashlib.sha256(export.read_bytes()).hexdigest()
audit=base/'audit/full_results-3270/audit.json';ar=json.loads(audit.read_text())
assert ar['input_export_sha256']==exportsha
j=json.loads(export.read_text());gamma_hashes={}
for p in j['projections']:
    key=f"s{p['a']}_s{p['b']}_L{p['L']}";n=len(p['source_E'])
    for t,chs in p['threshold_channels']:
        K=np.zeros((n,n));P=np.zeros((n,n))
        for ch in chs:
            assert ch['K2'] is not None and not ch['excluded_ids'] and not ch['missing_L']
            ids=np.array(ch['source_ids'])-1
            K[np.ix_(ids,ids)]=ch['K2']
            Q=np.array(ch['Q'],dtype=float)
            if len(ch['energies']):P[np.ix_(ids,ids)]=Q@Q.T
        if t==0.05:np.savetxt(root/(key+'-K2.csv'),K,delimiter=',')
        np.savetxt(root/(key+f'-t{t}-P.csv'),P,delimiter=',')
    np.savetxt(root/(key+'-E.csv'),np.array(p['source_E']),delimiter=',')
for p in (base/'results/edges').glob('*.csv'):
    with p.open(newline='',encoding='utf-8-sig') as f:r=list(csv.DictReader(f))
    first=r[0];rank,li,lf=[int(first[x]) for x in ('rank','source_L','target_L')]
    if first['source_pair']!='s0_s0' or (rank,li,lf) not in ((0,0,0),(2,0,2)):continue
    assert p.with_suffix('.csv.sha256').read_text().split()[0]==hashlib.sha256(p.read_bytes()).hexdigest()
    gamma_hashes[p.name]=hashlib.sha256(p.read_bytes()).hexdigest()
    m=np.full((max(int(x['target_index']) for x in r),max(int(x['source_index']) for x in r)),np.nan)
    for x in r:m[int(x['target_index'])-1,int(x['source_index'])-1]=float(x['reduced_matrix_element'])
    assert np.isfinite(m).all();np.savetxt(root/f'g2_r{rank}_L{li}_to_L{lf}.csv',m,delimiter=',')
assert len(list(root.glob('g2*.csv')))==2
manifest={'reference_job':3270,'source_export_sha256':exportsha,'source_audit_sha256':hashlib.sha256(audit.read_bytes()).hexdigest(),
    'raw_Gamma_CSV_sha256':gamma_hashes,'matrix_output_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.glob('*.csv'))}}
(root.parent/'reference_manifest.json').write_text(json.dumps(manifest,indent=2))
print('Reference matrices exported:',len(list(root.glob('*.csv'))))
