"""N12 only, no reference answers. Frozen numerical core + isolated data adapter.

Historical result readers run.main/formal.main are never called. Harden/resolve read
only files produced by this invocation. N6-10 are raw threshold-calibration inputs.
"""
from pathlib import Path
import os, sys, json, hashlib, re, math, datetime, argparse
ROOT=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
sys.path.insert(0,str(ROOT/'source_snapshot'))
import numpy as np
import pandas as pd
from blindpd.io import SizeData,tree_hashes,sha256_file,READ_LOG
from blindpd.kk import block_kk
from blindpd.thresholds import valley_threshold
from blindpd.spectrum import analyse_size
from blindpd.tracking import hungarian
from blindpd.so5 import rep_name,types
from blindpd import ope_exact as ox,harden,resolve_s3

READ_AUDIT=[]
def audit(event,args):
    if event!='open' or not isinstance(args[0],(str,bytes,os.PathLike)):return
    p=Path(os.fsdecode(args[0])).absolute()
    # Every E: file read must belong to this isolated folder or the Python runtime.
    # This makes accidental reads of previous project results fatal.
    mode=args[1]
    if str(p).lower().startswith('e:'):
        allowed=[ROOT,Path(sys.prefix),Path(sys.base_prefix)]
        if not any(p.is_relative_to(a) for a in allowed):
            raise PermissionError('Answer-free boundary: '+str(p))
    if p.is_relative_to(ROOT) and (not isinstance(mode,str) or 'r' in mode):READ_AUDIT.append(str(p))
sys.addaudithook(audit)

def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.ndarray):return clean(x.tolist())
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not math.isfinite(x):return None
    return x
def dump(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(clean(x),ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def write(df,out,name,columns=None):
    if not isinstance(df,pd.DataFrame):df=pd.DataFrame(df)
    if df.empty and len(df.columns)==0 and columns:df=pd.DataFrame(columns=columns)
    df.to_csv(out/name,index=False)

def threshold():
    pool=[]
    for n in range(6,11):
        sd=SizeData(str(ROOT/f'inputs/kappa_pool/kk/N{n}'),str(ROOT/f'inputs/kappa_pool/physics/N{n}'),n)
        for key in sd.blocks:
            a,b,L=int(key[1]),int(key[4]),int(key.split('L')[1])
            for ch in block_kk(sd,a,b,L)['channels']:
                for sec in ch['sectors']:pool.extend(sec['kappa'][sec['Delta_bar']<=6.25])
    value,info=valley_threshold(pool)
    return value,dict(info,pool_sizes=list(range(6,11)),pool_modes=len(pool),source='raw KK only')

def theory_tables(sd,od):
    cg=json.loads((ROOT/'inputs/theory/cg_factors.json').read_text(encoding='utf-8'))
    cert=json.loads((ROOT/'inputs/theory/signed_cg_certificates.json').read_text(encoding='utf-8'))
    assert cert['all_geometry_checks_passed'] is True
    assert cert['magnitude_cg_sha256']==sha256_file(ROOT/'inputs/theory/cg_factors.json')
    cgt={'__signed__':{}}
    c2s=sorted({int(round(c)) for b in sd.blocks.values() for c in b['c2']})
    for ins,ir in [('gamma2','5'),('singlet','1'),('tensorG','14')]:
        for sec in ['s0_s0','s0_s1','s0_s2']:
            for r in range(4):
                for x in c2s:
                    for z in c2s:
                        k=(ins,sec,r,x,z);key=f'{rep_name(x)}|{ir}|{rep_name(z)}|{sec}'
                        item=cg['factors'].get(key)
                        if not item:continue
                        st=item['status'];v=item.get('factor')
                        cgt[k]=[float(v)] if st in ['supported','validated','ok'] and v is not None and abs(v)>1e-12 else 'CG_'+st
                        sc=cert['entries'].get(key,{})
                        if ins=='tensorG' and x==z and sc.get('status')=='certified_unique_invariant':
                            cgt['__signed__'][k]=float(sc['signed_factor'])
    spin={(ins,l):math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l)) for ins in ['gamma2','singlet','tensorG'] for l in range(4)}
    t=(ROOT/'inputs/physics/N12/ope3.toml').read_text()
    get=lambda k:float(re.search(r'^'+k+r' = (\S+)',t,re.M).group(1))
    Z={(12,'gamma2'):get('phi_normalization'),(12,'tensorG'):get('Z_T'),(12,'singlet'):get('Z_S_raw')}
    return cgt,spin,Z

def raw_checks(sd,od):
    records=[];parsha=sha256_file(ROOT/'inputs/physics/N12/parity_kk.csv')
    runsha=sha256_file(ROOT/'inputs/physics/N12/coverage_run.toml')
    for e in od.meta['edges']:
        i=e['identity'];sec=i['sector'];r=int(i['rank'])
        sb=sd.blocks[f'{sec}_L0'];tb=sd.blocks[f'{sec}_L{r}']
        assert i['source_raw_window_sha']==sb['eig_ckpt_sha']
        assert i['target_sha']==tb['eig_ckpt_sha']
        assert i['parity_sha']==parsha and i['config_sha']==runsha
        Ms=od.parts(e);assert all(np.isfinite(m).all() for m in Ms)
        assert all(m.shape==(e['nt'],e['ns']) for m in Ms)
        records.append(dict(edge=e['name'],nt=e['nt'],ns=e['ns'],parts=e['parts'],raw_binding='PASS',finite=True))
    assert len(records)==16
    return records

def aggregate(pr,raw,cfg):
    pr=pr.sort_values(['N','C2','L','P','Delta']).reset_index(drop=True)
    phys=[None]*len(pr)
    for _,g in pr.groupby(['N','C2','L','P']):
        clusters=[]
        for blk,h in sorted(g.groupby('block'),key=lambda x:-len(x[1])):
            ids=list(h.index);used=set()
            if clusters:
                C=np.array([[abs(d-c[0]) for c in clusters] for d in h.Delta])
                for i,j in hungarian(C):
                    if C[i,j]<=cfg['copy_match_tol']:phys[ids[i]]=clusters[j][1];used.add(i)
            for i in range(len(ids)):
                if i in used:continue
                r=pr.loc[ids[i]];pid=f'N12:C{r.C2}:L{r.L}:P{r.P:+d}:{r.Delta:.6f}'
                clusters.append((r.Delta,pid));phys[ids[i]]=pid
    pr['phys_id']=phys
    rep=pr.sort_values('sigma_Delta',kind='stable').drop_duplicates('phys_id').copy()
    rep['n_copies']=rep.phys_id.map(pr.groupby('phys_id').size())
    rep['copy_Delta_spread']=rep.phys_id.map(pr.groupby('phys_id').Delta.agg(lambda s:s.max()-s.min()))
    # Single-size identifiers; these are explicitly not cross-size tracks.
    rep['track_id']=[f'N12_mode_{j:03d}' for j in range(len(rep))]
    rep['blind_name']=rep.track_id
    pmap=dict(zip(rep.phys_id,rep.track_id));pr['track_id']=pr.phys_id.map(pmap);pr['blind_name']=pr.track_id
    pid2phys=dict(zip(pr.pid,pr.phys_id))
    raw['phys_level_key']=[harden.level_key(n,c,l,p,e) for n,c,l,p,e in zip(raw.N,raw.C2,raw.L,raw.P,raw.energy)]
    raw['parent_phys_id']=raw.parent_pid.map(pid2phys)
    raw.loc[~raw.cls.eq('descendant'),'parent_phys_id']=None
    raw['parent_track']=raw.parent_phys_id.map(pmap);raw['parent_blind_name']=raw.parent_track
    dom={(r.block,r.L,r.dominant_index):r.phys_id for r in pr.itertuples()}
    raw['primary_mode_phys_id']=[dom.get((b,l,i)) for b,l,i in zip(raw.block,raw.L,raw.block_index)]
    raw['primary_track']=raw.primary_mode_phys_id.map(pmap);raw['primary_blind_name']=raw.primary_track
    order={'primary':0,'descendant':1,'ambiguous_primary_descendant_overlap':1.5,'ambiguous_primary_descendant_conflict':1.6,
           'nonprimary_partial_family_coverage':2,'nonprimary_no_family_coverage':3,'mixed_primary_descendant':4,
           'unclassifiable_unguarded':5,'unclassifiable_not_KK_source':6}
    raw['_r']=raw.cls.map(order)
    rp=raw.sort_values(['_r','w_primary'],ascending=[True,False]).drop_duplicates('phys_level_key').drop(columns='_r').copy()
    raw=raw.drop(columns='_r')
    rp['classes']=rp.phys_level_key.map(raw.groupby('phys_level_key').cls.agg(lambda s:'|'.join(sorted(set(s)))))
    rp['n_copies']=rp.phys_level_key.map(raw.groupby('phys_level_key').size())
    rp['copy_class_consistent']=~rp.classes.str.contains(r'\|')
    tracks=[dict(track_id=r.track_id,blind_name=r.blind_name,nN=1,Ns='12',any_ambiguous=False,C2=r.C2,L=r.L,P=r.P,Delta_N12=r.Delta) for r in rep.itertuples()]
    return pr,rep,raw,rp,pid2phys,pmap,pd.DataFrame(tracks)

def run(gate,thr,tinfo):
    tag=f'gate{int(round(gate*100)):03d}';out=ROOT/'results'/tag/'run';out.mkdir(parents=True)
    cfg=json.loads((ROOT/'config/blind_N12.json').read_text(encoding='utf-8'))
    cfg['run_id']+='_'+tag;cfg['raw_class_weight']=gate;cfg['raw_class_rule']['gate']=gate
    cfgpath=ROOT/'config'/f'{tag}.json';dump(cfgpath,cfg)
    before=tree_hashes([ROOT/'inputs'])
    sd=SizeData(str(ROOT/'inputs/kk/N12'),str(ROOT/'inputs/physics/N12'),12)
    par=pd.read_csv(ROOT/'inputs/physics/N12/parity.csv')
    pp,rr,ff,gg,mv=analyse_size(sd,cfg,thr,par)
    pr,rep,raw,rp,pid2phys,pmap,tracks=aggregate(pd.DataFrame(pp),pd.DataFrame(rr),cfg)
    od=ox.OpeData(str(ROOT/'inputs/ope/N12'),str(ROOT/'inputs/physics/N12'),None)
    checks=raw_checks(sd,od);cgt,spin,Z=theory_tables(sd,od)
    vectors=[dict(m,phys_id=pid2phys[m['pid']]) for m in mv if m is not None]
    er,_=ox.recontract(12,sd,od,vectors,cgt,spin,Z,cfg['Delta_max'])
    ex=pd.DataFrame(er)
    ex['namespace']='integer_exact_blind_vectors';ex['route']=ex.insertion.map({'gamma2':'phi','singlet':'S','tensorG':'T'})
    ex['X_track']=ex.X_phys_id.map(pmap);ex['Z_track']=ex.Z_phys_id.map(pmap)
    ex['X_blind_name']=ex.X_track;ex['Z_blind_name']=ex.Z_track;ex['Z_rep']=ex.Z_C2.map(rep_name)
    ex['lambda_3j_blind']=ex.lambda_blind*np.sqrt(ex.Z_C2.map(lambda c:types(c)[0][2] if len(types(c))==1 else np.nan))
    # Operators defined by quantum numbers and lowest energy, never by a historical label.
    insid={}
    for name,c,p in [('phi',2,-1),('T',5,1),('S',0,1)]:
        g=rep[(rep.C2==c)&(rep.L==0)&(rep.P==p)&(rep.Delta>1e-6)].sort_values('Delta')
        insid[name]=g.track_id.iloc[0]
    antisym={'phi':{'10'},'S':set(),'T':{'10','81'}}
    ex['Bose_forbidden']=[xt==insid[rt] and ((int(rk)%2==0)==(zr in antisym[rt])) for xt,rt,rk,zr in zip(ex.X_track,ex.route,ex['rank'],ex.Z_rep)]
    ex['odd_tensor_unverified']=ex.insertion.eq('tensorG')&(ex['rank']%2==1)
    ex['publishable']=ex.cg_status.eq('supported')&ex.parity_allowed&~ex.Bose_forbidden&~ex.odd_tensor_unverified&ex.X_track.notna()&ex.Z_track.notna()
    for frame,name in [(pr,'primary_modes_all_copies.csv'),(rep,'primaries_per_N.csv'),(raw,'raw_levels_all_copies.csv'),
                       (rp,'raw_levels_classified.csv'),(pd.DataFrame(ff),'family_spans.csv'),(tracks,'primary_tracks.csv'),(ex,'ope_rows_integer_exact.csv')]:write(frame,out,name)
    write(pd.DataFrame(columns=['cls_stageB','cls_integer','N','L','rep','P','Delta']),out,'cross_sector_classification.csv')
    write(gg.get('ds_conflicts',[]),out,'descendant_span_conflicts.csv',['conflict_id','evidence_b'])
    write(gg.get('ds_dropped',[]),out,'descendant_span_dropped.csv',['block','L'])
    dump(out/'gates.json',dict(kappa_threshold=thr,kappa_rule=tinfo,raw_binding=checks,scope='N12-only; no fitted tracks',classification=gg,
                             references_read=False,old_results_compared=False))
    # Retain actual coefficient vectors so future consumers can reproduce Q^dagger M Q.
    np.savez_compressed(out/'primary_vectors.npz',**{f'pid_{m["pid"]}':m['vec'] for m in vectors})
    after=tree_hashes([ROOT/'inputs']);assert before==after
    man=dict(config=cfg,config_sha256=sha256_file(cfgpath),pipeline_version='0.5.5 isolated N12 adapter',
             input_files_sha256={os.path.relpath(p,ROOT).replace(os.sep,'/'):h for p,h in before.items()},
             answer_free=True,no_previous_result_comparison=True,created=datetime.datetime.now(datetime.timezone.utc).isoformat())
    man['outputs']={p.name:sha256_file(p) for p in out.iterdir() if p.is_file()}
    dump(out/'MANIFEST.json',man)
    print(tag,'raw',len(raw),'modes',len(pr),'OPE rows',len(ex),flush=True)
    return cfgpath,out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--gate',type=float,default=.9);ap.add_argument('--harden',action='store_true');args=ap.parse_args()
    # Freeze every driver and input digest before computing the first classification.
    frozen=ROOT/'ANALYSIS_FREEZE.json'
    if not frozen.exists():dump(frozen,dict(created=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        sources={str(p.relative_to(ROOT)):sha256_file(p) for p in ROOT.rglob('*.py')},inputs=tree_hashes([ROOT/'inputs']),
        rules_sha256=sha256_file(ROOT/'config/blind_N12.json'),forbidden_references='all historical result tables and published answers'))
    thr,info=threshold();dump(ROOT/'threshold_from_raw.json',dict(threshold=thr,rule=info))
    cfg,out=run(args.gate,thr,info)
    if args.harden:
        hc=json.loads((ROOT/'config/hardening_template.json').read_text(encoding='utf-8'))
        hc['baseline']=dict(config=str(cfg),run=str(out),code_manifest='local frozen source',note='same-invocation result only; no historical baseline')
        # N12-only histogram variants are diagnostics, never used to choose the frozen pooled threshold.
        hc['T4_kappa']['pools']=[[12]]
        hc['run_id']='N12_same_run_internal_checks';hcpath=ROOT/'config/hardening_N12.json';dump(hcpath,hc)
        hard=out.parent/'harden';res=out.parent/'resolve'
        harden.main(str(hcpath),str(hard));resolve_s3.main(str(out),str(hard),str(res))
    dump(ROOT/'logs'/f'read_audit_gate{int(args.gate*100):03d}.json',sorted(set(READ_AUDIT)))
    print('COMPLETE',str(out.parent),flush=True)

if __name__=='__main__':main()
