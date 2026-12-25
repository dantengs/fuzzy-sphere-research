"""Independent closed-form fit and release-integrity checks (no producer OLS)."""
from pathlib import Path
import json,math,sys
import pandas as pd

def centered(ns,ys):
    x=[1/n for n in ns];n=len(x);xb=sum(x)/n;yb=sum(ys)/n
    sxx=sum((v-xb)**2 for v in x);b=sum((v-xb)*(y-yb) for v,y in zip(x,ys))/sxx;a=yb-b*xb
    sse=sum((y-a-b*v)**2 for v,y in zip(x,ys));se=math.sqrt(max(0,sse/(n-2)*(1/n+xb*xb/sxx)))
    return a,se
def close(a,b):return math.isfinite(float(a)) and abs(float(a)-float(b))<=1e-10*max(1,abs(float(b)))
def read(p):
    try:return pd.read_csv(p,low_memory=False)
    except pd.errors.EmptyDataError:return pd.DataFrame()

def verify(out):
    out=Path(out);summary=json.loads((out/'summary.json').read_text(encoding='utf-8'));cfg=summary['config'];main=cfg['main_sizes'];windows=cfg['window_sizes']
    checked=0;maxdiff=0.;not_reported=0
    for p,value_prefix,result_key in [(out/'spectrum/catalog.csv','Delta_N','Delta_infinity'),(out/'ope/routes.csv','lambda_3j_N','lambda_3j_inf'),
                                      (out/'descendant_responses/response_fits.csv','response_N','response_intercept'),
                                      (out/'family_diagnostics/conditional_family_spacing.csv','residual_N','residual_infinity'),
                                      (out/'kk_candidates/projected_fits/projected_candidate_fits.csv','Delta_KK_N','Delta_KK_infinity')]:
        if not p.exists():continue
        frame=read(p)
        for r in frame.to_dict('records'):
            if pd.isna(r.get(result_key)):
                not_reported+=1;continue
            vals={n:float(r[value_prefix+str(n)]) for n in cfg['sizes'] if pd.notna(r.get(value_prefix+str(n)))}
            if value_prefix=='Delta_N':vals={n:v for n,v in vals.items() if v<=cfg['spectrum_delta_max']}
            ns=[n for n in main if n in vals]
            if len(ns)<4:continue
            a,se=centered(ns,[vals[n] for n in ns]);ref=[]
            for w in windows:
                wn=[n for n in w if n in vals]
                if len(wn)>=4:ref.append(centered(wn,[vals[n] for n in wn])[0])
            assert close(a,r[result_key]),(str(p),result_key,a,r[result_key])
            if ref:
                err=math.hypot(se,max(abs(v-a) for v in ref));assert close(err,r['err_main']),(str(p),'err_main',err,r['err_main'])
            maxdiff=max(maxdiff,abs(a-float(r[result_key])));checked+=1
    rows=read(out/'ope/per_N_rows.csv');norms=0
    route_table=read(out/'ope/routes.csv')
    for r in route_table.to_dict('records'):
        assert r['channel']==f'{r["A"]} x {r["B"]} -> {r["C"]}'+(f' (L={int(r["spin"])})' if int(r['spin']) else '')
    for r in rows[rows.normalization_status=='ok'].to_dict('records'):
        if pd.isna(r.get('lambda_3j')):continue
        l=int(r['rank']);spin=math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l));m=float(r['me']);z=float(r['normalization_Z']);f=float(r['cg_iso'])
        signed=str(r.get('signed')).lower()=='true'
        dims={'1':1,'5':5,'10':10,'14':14,'30':30,'35':35,'35p':35,'55':55,'81':81}
        target=str(r.get('Z_rep'));v=spin*(m if signed else abs(m))/(z if signed and r['route']=='S' else abs(z))/f*math.sqrt(dims[target])
        assert close(v,r['lambda_3j']),('normalization',v,r['lambda_3j']);norms+=1
    stable=read(out/'spectrum/stable.csv');assert stable.common_N5_10.all() and stable.identity_supported.all() and stable.numerically_stable.all()
    kk=read(out/'spectrum/kk_to_spectrum.csv');linked=kk[kk.raw_track_id.notna()]
    assert (linked.sigmaE<=1e-8).all() and (linked.energy_link_difference.abs()<=1e-7).all()
    raw=read(out/'spectrum/raw_state_catalog.csv');assert not raw.duplicated(['N','sector','L','index']).any()
    assert set(rows.N)==set(cfg['sizes']) and set(raw.N)==set(cfg['sizes'])
    if 'kk_candidates' in summary:
        k=summary['kk_candidates'];assert k['unmatched_export_rows']==0 and k['exact_joined_rows']==k['diagnostic_rows']
        q=read(out/'kk_candidates/finite_N_primary_candidates.csv') if (out/'kk_candidates/finite_N_primary_candidates.csv').exists() else read(out/'kk_candidates/finite_N_primary_support.csv')
        if len(q):assert (q.lowK_weight>=.9-1e-12).all() and (q.best_mode_weight>=.9-1e-12).all()
    result=dict(status='ALL_PASS',independent_centered_linear_fits=checked,max_intercept_difference=maxdiff,
                rows_without_reported_fit=not_reported,
                independent_OPE_normalizations=norms,exact_pure_KK_links=len(linked),raw_rows=len(raw),strict_stable_rows=len(stable),
                interpretation='Arithmetic and stated data/identity rules verified; no new conformal-family proof asserted.')
    (out/'verification.json').write_text(json.dumps(result,indent=2)+'\n');return result
if __name__=='__main__':print(json.dumps(verify(sys.argv[1]),indent=2))
