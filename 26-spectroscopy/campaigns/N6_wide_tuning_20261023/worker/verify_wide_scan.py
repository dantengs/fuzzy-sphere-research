"""Independent NumPy replay of matrix identities and all saved interval tests.

Does not import or execute the scanner. Writes only its own verification JSON.
"""
from pathlib import Path
from collections import Counter
from functools import lru_cache
import hashlib,json,tomllib,time
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
T=time.time()
R=json.loads((ROOT/'results/wide_scan.json').read_text(encoding='utf-8'))
M=tomllib.loads((ROOT/'export/meta.toml').read_text(encoding='utf-8'))
ID=json.loads((ROOT/'input_identity.json').read_text(encoding='utf-8'))
assert hashlib.sha256((ROOT/'export/meta.toml').read_bytes()).hexdigest()==R['export_meta_sha256']
assert M['source_src_tree_sha256_canonical']==ID['src_tree_sha256_canonical']
assert M['export_script_sha256']==ID['export_script_sha256']
full={};sector={};matrix_count=0
for name,info in M['blocks'].items():
    full[name]={}
    for k in ('A','B','C2'):
        e=info[k];raw=(ROOT/'export'/e['file']).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==e['sha256'] and len(raw)==8*e['rows']*e['columns']
        X=np.frombuffer(raw,dtype='<f8').reshape((e['rows'],e['columns']),order='F').copy()
        full[name][k]=(X+X.T)/2;matrix_count+=1
for name,c2 in [('ground',0),('current',3),('stress',0)]:
    mat=full[name];w,U=np.linalg.eigh(mat['C2']);Q=U[:,abs(w-c2)<1e-7]
    A=Q.T@mat['A']@Q;B=Q.T@mat['B']@Q;A=(A+A.T)/2;B=(B+B.T)/2
    sector[name]=dict(A=A,B=B,Q=Q,c2=c2,leak_A=float(np.linalg.norm(mat['A']@Q-Q@A)),leak_B=float(np.linalg.norm(mat['B']@Q-Q@B)))
    assert len(A)==R['sector_dimensions'][name]
c=R['common_B_scalar_shift']
# Pad operator norms to avoid relying on exactly rounded endpoint eigenvalues.
norms={k:max(abs(np.linalg.eigvalsh(s['B'])-c))+1e-10 for k,s in sector.items()}
LG=norms['ground']+3*norms['current']+2*norms['stress'];LD=norms['ground']+norms['current']
margin=R['numerical_margins']['G_margin'];gapmargin=R['numerical_margins']['current_gap_margin']
maxres=0.;maxhferror=0.
@lru_cache(None)
def point(g):
    global maxres,maxhferror
    out={}
    for name,s in sector.items():
        H=s['A']-g*s['B'];e,V=np.linalg.eigh(H);v=V[:,0]
        res=float(np.linalg.norm(H@v-e[0]*v));maxres=max(maxres,res)
        gap=float(e[1]-e[0]);deriv=-float(v@s['B']@v)
        if gap>4*res:maxhferror=max(maxhferror,2*norms[name]*res/(gap-2*res))
        out[name]=dict(e=float(e[0]),d=deriv,gap=gap,res=res,eigenvalues=e)
    G=2*out['stress']['e']-3*out['current']['e']+out['ground']['e']
    D=out['current']['e']-out['ground']['e'];dG=2*out['stress']['d']-3*out['current']['d']+out['ground']['d']
    return dict(states=out,G=G,D=D,dG=dG,F=G/D if D>0 else None)

cert=R['adaptive_interval_certificates'];unresolved=R['unresolved_intervals']
cover=sorted((r['a'],r['b']) for r in cert+unresolved)
assert cover[0][0]==0 and cover[-1][1]==10
assert all(a<b for a,b in cover)
max_coverage_discrepancy=max(abs(x[1]-y[0]) for x,y in zip(cover,cover[1:]))
assert max_coverage_discrepancy<=2e-12
mathsum=sum(b-a for a,b in cover)
assert abs(mathsum-10)<1e-12
counts=Counter(r['method'] for r in cert);assert dict(counts)==R['interval_method_counts']
slacks=[];monotonic=[];rootcert=[]
for z in cert:
    a,b=z['a'],z['b'];m=(a+b)/2;h=(b-a)/2;p=point(m)
    if z['method']=='G_Lipschitz_exclusion':
        slack=abs(p['G'])-LG*h-margin
        assert slack>0,(a,b,slack)
        slacks.append(slack);continue
    curvature=0.;gaps={}
    for name,weight in [('stress',2),('current',3),('ground',1)]:
        gap=p['states'][name]['gap']-2*norms[name]*h-gapmargin
        assert gap>0
        gaps[name]=gap;curvature+=weight*2*norms[name]**2/gap
    dlo=p['dG']-curvature*h-margin;dhi=p['dG']+curvature*h+margin
    assert dhi<0 or dlo>0
    pa,pb=point(a),point(b)
    assert min(abs(pa['G']),abs(pb['G']))>margin
    monotonic.append(dict(a=a,b=b,derivative_lower=dlo,derivative_upper=dhi,gap_lowers=gaps))
    if z['method']=='G_monotone_same_sign_exclusion':assert pa['G']*pb['G']>0
    elif z['method']=='one_simple_F_root':
        assert pa['G']*pb['G']<0
        Dlower=p['D']-LD*h-gapmargin;assert Dlower>0
        # Independent pure bisection, no SciPy Brent solver.
        l,r=a,b;fl=pa['G']
        for _ in range(55):
            mid=(l+r)/2;fm=point(mid)['G']
            if fm==0:l=r=mid;break
            if (fm>0)==(fl>0):l=mid;fl=fm
            else:r=mid
            if r-l<2e-14:break
        root=(l+r)/2
        assert abs(root-z['g'])<2e-12
        rootcert.append(dict(a=a,b=b,g=root,F=point(root)['F'],root_difference=root-z['g'],Dlower=Dlower,
            derivative_lower=dlo,derivative_upper=dhi,midpoint_dG=p['dG'],variation_bound=curvature*h))
    else:raise AssertionError(z['method'])
assert len(rootcert)==len(R['roots'])==1 and len(unresolved)==0

# Reverse joint diagonalization order: diagonalize FULL H first, then diagonalize
# C2 inside each degenerate H eigenspace. This is independent of C2-first Q.
joint=[]
points=[0.,.5,R['old_g'],rootcert[0]['g'],1.,2.008890747956242,5.,10.]
maxjoint=0.;maxjointres=0.
for g in points:
    for name,s in sector.items():
        mat=full[name];H=mat['A']-g*mat['B'];e,V=np.linalg.eigh(H);resolved=[];i=0
        while i<len(e):
            j=i+1
            while j<len(e) and abs(e[j]-e[i])<1e-9*max(1.,abs(e[i])):j+=1
            W=V[:,i:j];ce,Z=np.linalg.eigh(W.T@mat['C2']@W);U=W@Z
            for k,label in enumerate(ce):
                if abs(label-s['c2'])<1e-7:
                    v=U[:,k];en=float(v@H@v);res=float(np.linalg.norm(H@v-en*v));maxjointres=max(maxjointres,res)
                    assert res<1e-8;resolved.append(en)
            i=j
        resolved.sort();assert len(resolved)==len(s['A'])
        target=point(g)['states'][name]['eigenvalues']
        error=max(abs(np.array(resolved)-target));maxjoint=max(maxjoint,float(error))
        assert error<2e-10
        joint.append(dict(g=g,block=name,target_levels=len(resolved),max_all_target_eigenvalue_error=float(error),lowest_three=resolved[:3]))
assert 6*maxhferror<margin
projection_budget=max(v['leak_A']+10*v['leak_B'] for v in sector.values())
assert 6*projection_budget<margin
out=dict(verdict='PASS_numerical_certificate_for_exported_double_precision_target_model',matrix_hashes_verified=matrix_count,
    full_source_tree_digest_matches_identity=True,projected_dimensions={k:len(v['A']) for k,v in sector.items()},
    full_interval_coverage=[0,10],certificate_count=len(cert),certificate_method_counts=dict(counts),unresolved_count=0,
    maximum_coverage_gap_or_overlap=max_coverage_discrepancy,minimum_independent_Lipschitz_exclusion_slack=min(slacks),
    independent_norm_padding=1e-10,independent_roots=rootcert,
    joint_diagonalization_method='full H first, then C2 within every energy-degenerate cluster; all target-sector eigenvalues compared',
    joint_diagonalization_checks=joint,maximum_joint_spectrum_difference=maxjoint,maximum_joint_H_residual=maxjointres,
    maximum_projected_anchor_residual=maxres,maximum_single_HF_eigenvector_error_estimate=maxhferror,
    projection_leakage_budget_independent=projection_budget,
    qualification='Numerical norm-bound verification with margins, not formal directed-rounding interval arithmetic; target anchors do not certify global vacuum or thermodynamic criticality.',
    elapsed_seconds=time.time()-T)
(ROOT/'worker/verify_wide_scan.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in out.items() if k!='joint_diagonalization_checks'},ensure_ascii=False,indent=2))
