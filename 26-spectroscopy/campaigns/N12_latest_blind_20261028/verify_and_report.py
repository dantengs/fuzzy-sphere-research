"""Independent N12 audit from saved raw arrays; no previous answers imported."""
from pathlib import Path
import json,hashlib,math,re,datetime,os,sys
ROOT=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
import numpy as np
import pandas as pd
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def independent_sources(meta,ope_meta):
    """Rebuild scalar-source K2 directly from exported generator overlaps."""
    E0=meta['calibration']['E0'];alpha=meta['calibration']['alpha'];coeff=meta['calibration']['coefficients']
    sources={};maxorth=0.
    for sec in sorted({e['identity']['sector'] for e in ope_meta['edges']}):
        a,b=int(sec[1]),int(sec[4]);blk=meta['blocks'][sec+'_L0'];E=np.array(blk['energy']);C=np.array(blk['c2'])
        edge=next(e for e in meta['edges'] if e['a']==a and e['b']==b and e['li']==0 and e['lf']==1)
        nt,ns=edge['nt'],edge['ns'];v=np.fromfile(ROOT/'inputs/kk/N12'/edge['bin'],dtype='<f8')
        o1=v[:nt*ns].reshape((nt,ns),order='F');o2=v[nt*ns:2*nt*ns].reshape((nt,ns),order='F')
        M=coeff[0]*o1+coeff[1]*o2;tE=np.array(edge['target_E']);tC=np.array(edge['target_C2'])
        fr=float('inf') if edge['target_frontier'] is None else edge['target_frontier'];atol=edge['energy_atol']
        for c in sorted(set(np.round(C).astype(int))):
            ids=np.where((abs(C-c)<1e-5)&(E<fr-atol))[0]
            if not len(ids):continue
            A=M[:,ids]*((tE[:,None]<E[ids][None,:]-atol)&(abs(tC[:,None]-c)<1e-5))
            K2=3*(A.T@A);w,u=np.linalg.eigh((K2+K2.T)/2);Q=u[:,w<=.25]
            if Q.shape[1]==0:continue
            ew,V=np.linalg.eigh(Q.T@np.diag(E[ids])@Q);F=np.zeros((len(E),len(ew)));F[ids]=Q@V
            maxorth=max(maxorth,float(np.max(abs(F.T@F-np.eye(F.shape[1])))))
            for j in range(len(ew)):
                sources[(sec,f'kk_C2_{c}_m{j+1}')]=dict(vec=F[:,j],Delta=float(alpha*(ew[j]-E0)))
    return sources,maxorth

def main():
    freeze=load(ROOT/'ANALYSIS_FREEZE.json');fail=[]
    for p,d in freeze['inputs'].items():
        if sha(p)!=d:fail.append('input mutated '+p)
    for p,d in freeze['sources'].items():
        if sha(ROOT/p)!=d:fail.append('core mutated '+p)
    # Exact hashes and same-run manifests, never historical manifests.
    checked_outputs=0
    for m in (ROOT/'results').rglob('MANIFEST.json'):
        data=load(m)
        for p,d in data.get('outputs',{}).items():
            checked_outputs+=1
            if sha(m.parent/p)!=d:fail.append('output mutated '+str(m.parent/p))
    meta=load(ROOT/'inputs/kk/N12/meta.json');om=load(ROOT/'inputs/ope/N12/ope_meta.json')
    sources,maxorth=independent_sources(meta,om)
    gram_min=0.;gram_scale=1.;gram_payloads=0
    for e in meta['edges']:
        raw=np.fromfile(ROOT/'inputs/kk/N12'/e['bin'],dtype='<f8')
        G=raw[2*e['nt']*e['ns']:].reshape((2,2,e['ns']),order='F')
        eig=np.linalg.eigvalsh(np.moveaxis((G+G.swapaxes(0,1))/2,2,0))
        gram_min=min(gram_min,float(eig.min()));gram_scale=max(gram_scale,float(abs(eig).max()));gram_payloads+=1
    assert gram_min>=-1e-10*gram_scale
    t=(ROOT/'inputs/physics/N12/ope3.toml').read_text()
    scalar=lambda k:float(re.search('^'+k+r' = (\S+)',t,re.M).group(1))
    beta=[float(x) for x in re.search(r'^beta = \[([^\]]+)\]',t,re.M).group(1).split(',')];vac=scalar('vacuum_expectation_Os')
    parts={}
    for e in om['edges']:
        assert sha(ROOT/'inputs/ope/N12'/e['bin'])==e['bin_sha256']
        raw=np.fromfile(ROOT/'inputs/ope/N12'/e['bin'],dtype='<f8')
        mats=[raw[j*e['nt']*e['ns']:(j+1)*e['nt']*e['ns']].reshape((e['nt'],e['ns']),order='F') for j in range(e['parts'])]
        parts[(e['identity']['sector'],e['identity']['insertion'],int(e['identity']['rank']))]=(e,mats)
    # Independently fix source sign from its positive extensive scalar diagonal.
    for (sec,lab),src in sources.items():
        e,mats=parts[(sec,'singlet',0)]
        if lab not in e['identity']['source_labels']:continue
        j=e['scols'][e['identity']['source_labels'].index(lab)]-1;x=src['vec']
        diag=math.fsum(float(x[i])*(beta[0]*float(mats[0][i,j])+beta[1]*float(mats[1][i,j])) for i in range(len(x)))
        assert abs(diag)>.5*vac
        src['vec']=x*np.sign(diag)
    hermiticity=[]
    for sec in sorted({e['identity']['sector'] for e in om['edges']}):
        for ins in ['gamma2','singlet','tensorG']:
            if (sec,ins,0) not in parts:continue
            e,mats=parts[(sec,ins,0)]
            F=np.column_stack([sources[(sec,lab)]['vec'] for lab in e['identity']['source_labels']])
            M=mats[0] if ins=='gamma2' else beta[0]*mats[0]+beta[1]*mats[1] if ins=='singlet' else mats[0]+mats[1]
            A=F.T@M[:,np.array(e['scols'])-1]
            err=float(np.max(abs(A-A.T)));rel=err/max(1.,float(np.max(abs(A))))
            assert rel<1e-9
            hermiticity.append(dict(sector=sec,insertion=ins,relative_error=rel,absolute_error=err))
    audits=[];totals={};details=[]
    for gate in ['090','085','095']:
        root=ROOT/'results'/('gate'+gate)
        pr=pd.read_csv(root/'run/primary_modes_all_copies.csv')
        vv=np.load(root/'run/primary_vectors.npz',allow_pickle=False)
        out=pd.read_csv(root/'resolve/S4_ope_rows_identity.csv')
        hard=pd.read_csv(root/'harden/T7_ope_rows_identity_status.csv')
        # Both tables retain the same row order; assert all state keys first.
        keys=['sector','insertion','rank','X_label','Z_phys_id']
        assert out[keys].equals(hard[keys])
        out['internal_diagnostic_status']=hard.ope_identity_status
        out['eligible_strict']=out.publishable_ds & hard.ope_identity_status.eq('ok')
        maxpart=maxme=maxlambda=0.;n=0
        for r in out.itertuples():
            e,mats=parts[(r.sector,r.insertion,int(r.rank))]
            j=e['scols'][e['identity']['source_labels'].index(r.X_label)]-1
            mm=pr[(pr.phys_id==r.Z_phys_id)&(pr.block==r.sector)&(pr.L==r.rank)]
            assert len(mm)==1
            z=vv['pid_'+str(int(mm.pid.iloc[0]))].copy();x=sources[(r.sector,r.X_label)]['vec']
            if r.diagonal_same_state and int(r.rank)==0:z*=np.sign(float(z@x))
            vals=[math.fsum(float(z[i])*float(M[i,j]) for i in range(len(z))) for M in mats]
            if len(vals)==1:vals.append(0.)
            maxpart=max(maxpart,abs(vals[0]-r.me_1),abs(vals[1]-r.me_2))
            ov=math.fsum(float(a)*float(b) for a,b in zip(z,x)) if int(r.rank)==0 else 0.
            me=(vals[0] if r.insertion=='gamma2' else vals[0]+(-1)**int(r.rank)*vals[1] if r.insertion=='tensorG' else beta[0]*vals[0]+beta[1]*vals[1]-vac*ov)
            if r.insertion=='singlet' and not r.parity_allowed:me=0.
            maxme=max(maxme,abs(me-r.me))
            if r.cg_status=='supported':
                spin=math.sqrt(math.prod(range(1,2*int(r.rank)+2,2))/math.factorial(int(r.rank)))
                val=spin*me/r.normalization_Z_used/r.cg_iso
                value=val if r.diagonal_same_state else abs(val)
                maxlambda=max(maxlambda,abs(value-r.lambda_blind))
            n+=1
        assert maxpart<1e-9 and maxme<1e-8 and maxlambda<1e-8
        audit=dict(gate=gate,rows_independently_recontracted=n,max_part_abs_diff=maxpart,max_connected_me_abs_diff=maxme,max_lambda_abs_diff=maxlambda)
        audits.append(audit)
        out.to_csv(root/'ope_rows_reviewed.csv',index=False)
        lv=pd.read_csv(root/'resolve/S4_levels_final.csv');hr=pd.read_csv(root/'harden/T7_levels_revised.csv')
        lv=lv.merge(hr[['phys_level_key','revised_class','window_status']],on='phys_level_key',validate='one_to_one')
        lv['reviewed_class']=np.where(lv.cls_final_phys.isin(['primary_resolved','descendant_resolved']),lv.cls_final_phys,lv.revised_class)
        lv.to_csv(root/'levels_reviewed.csv',index=False)
        totals[gate]=dict(levels=len(lv),classes=lv.reviewed_class.value_counts().to_dict(),modes=int(len(pr)),
                         modes_in_Delta_window=int((pr.Delta<=6.25).sum()),ope_rows=len(out),selection_allowed_rows=int(out.publishable_ds.sum()),strict_rows=int(out.eligible_strict.sum()))
        if gate=='090':
            # Blind names are chosen by quantum numbers + lowest non-vacuum Delta.
            reps=pd.read_csv(root/'run/primaries_per_N.csv')
            anchors={}
            for name,c,L,P in [('phi',2,0,-1),('S',0,0,1),('T14',5,0,1),('stress',0,2,1),('J',3,1,1)]:
                g=reps[(reps.C2==c)&(reps.L==L)&(reps.P==P)&(reps.Delta>1e-6)].sort_values('Delta')
                if len(g):anchors[name]=g.iloc[0].to_dict()
            for name in ['S','T14','stress','J']:
                g=out[out.X_phys_id.eq(anchors['phi']['phys_id'])&out.insertion.eq('gamma2')&out.Z_phys_id.eq(anchors[name]['phys_id'])] if name in anchors else out.iloc[:0]
                details.append(dict(channel='phi_phi_'+name,route='phi insertion; isometric CG; canonical c_L',
                                    value_iso=float(g.lambda_blind.iloc[0]) if len(g) else None,
                                    eligible_strict=bool(g.eligible_strict.iloc[0]) if len(g) else False,
                                    value_3j=float(g.lambda_3j_blind.iloc[0]) if len(g) else None,
                                    status='finite_N_local_proxy' if len(g) else 'missing_contraction_edge',
                                    target_Delta=float(anchors[name]['Delta']) if name in anchors else None))
            for name,ins,c in [('phi_phi_S','singlet',2),('phi_phi_T14','tensorG',2),('SSS','singlet',0),('STT','singlet',5),('TTT','tensorG',5)]:
                g=out[out.diagonal_same_state & out.insertion.eq(ins)&out.X_C2.eq(c)&(out.X_Delta>1e-6)].sort_values('X_Delta')
                if len(g):details.append(dict(channel=name,route=ins+' insertion; isometric CG; signed diagonal',value_iso=float(g.lambda_blind.iloc[0]),value_3j=float(g.lambda_3j_blind.iloc[0]),
                                             eligible_strict=bool(g.eligible_strict.iloc[0]),status='finite_N_local_proxy',target_Delta=float(g.Z_Delta.iloc[0])))
            pd.DataFrame(details).to_csv(ROOT/'core_channels_N12.csv',index=False)
    # Gate sensitivity compares only newly computed outputs in this directory.
    base=pd.read_csv(ROOT/'results/gate090/levels_reviewed.csv')[['phys_level_key','reviewed_class']]
    sensitivity=[]
    for gate in ['085','095']:
        alt=pd.read_csv(ROOT/f'results/gate{gate}/levels_reviewed.csv')[['phys_level_key','reviewed_class']]
        m=base.merge(alt,on='phys_level_key',suffixes=('_090','_'+gate),validate='one_to_one')
        m=m[m.reviewed_class_090!=m['reviewed_class_'+gate]].copy();m['gate_variant']=gate;sensitivity.append(m)
    pd.concat(sensitivity,ignore_index=True).to_csv(ROOT/'gate_sensitivity_new_runs_only.csv',index=False)
    verification=dict(status='PASS_WITH_FINITE_WINDOW_LIMITATIONS',checked_same_run_output_hashes=checked_outputs,
        input_and_frozen_core_unchanged=not fail,failures=fail,independent_source_basis_orthogonality_error=maxorth,
        independent_contractions=audits,Gram=dict(payloads=gram_payloads,min_eigenvalue=gram_min,scale=gram_scale),
        scalar_source_hermiticity=hermiticity,old_result_comparisons=0,published_table_reads=0,
        scope='Integer N12 only; no N12 half KK or phi-phi-J contraction; no continuum fit',
        read_logs=[str(p.relative_to(ROOT)) for p in (ROOT/'logs').glob('read_audit_*.json')])
    assert not fail
    dump(ROOT/'VERIFICATION.json',verification);dump(ROOT/'SUMMARY.json',dict(runs=totals,core_channels=details))
    print(json.dumps(dict(verification=verification,totals=totals,core_channels=details),ensure_ascii=False,indent=2))

if __name__=='__main__':main()
