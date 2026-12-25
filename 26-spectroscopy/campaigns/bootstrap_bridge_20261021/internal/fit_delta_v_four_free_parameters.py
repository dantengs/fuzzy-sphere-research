"""Source-grounded free-four-parameter fits of the lowest SO(5) vector scalar."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
from scipy.optimize import minimize_scalar

OUT=Path(__file__).resolve().parent
BASE=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/analysis')
paths=[BASE/'blind_pd_pipeline/results/blind_v0.3.0_20261021_tables/T1_primary_spectrum.csv',
       BASE/'xy_ope_final_20261017/inputs/N11/kk_projected_states.csv',
       BASE/'so5_spectrum_N12_extrapolation_20261012/inputs/n12_tables/KK_projected_states.csv']
tables=[list(csv.DictReader(p.open(encoding='utf-8-sig'))) for p in paths]
v=next(r for r in tables[0] if r['blind_name']=='5|L0|P-1|b1')
v11=[r for r in tables[1] if r['pair']=='s0_s0' and r['L']=='0' and r['C2']=='2' and r['mode']=='1']
assert v11 and np.ptp([float(r['delta']) for r in v11])<1e-12
v12=[r for r in tables[2] if r['L']=='0' and r['C2']=='2' and r['projected_mode']=='1']
assert v12 and np.ptp([float(r['Delta']) for r in v12])<1e-12
assert all(float(r['dominant_weight'])>.999999 for r in v12)
N=np.arange(5.,13.)
Y=np.array([float(v[f'Delta_N{n}']) for n in range(5,11)]+[float(v11[0]['delta']),float(v12[0]['Delta'])])

def X(n,p):
    x=8/n;l=np.log(x)
    if abs(p)<1e-7:h=x-1-l
    elif abs(p-1)<1e-7:h=x*l-x+1
    else:h=(np.expm1(p*l)-p*(x-1))/(p*(p-1))
    return np.column_stack([np.ones(len(n)),x,h])

def profile(n,y,p):
    A=X(n,p);scales=np.linalg.norm(A,axis=0)
    b=np.linalg.lstsq(A/scales,y,rcond=None)[0]/scales
    return float(np.sum((A@b-y)**2)),b

def solve(n,y):
    grid=np.linspace(-20,20,8001)
    scores=np.array([profile(n,y,p)[0] for p in grid]);j=int(np.argmin(scores))
    opt=minimize_scalar(lambda p:profile(n,y,p)[0],bounds=(grid[max(0,j-2)],grid[min(len(grid)-1,j+2)]),method='bounded',options={'xatol':1e-12})
    p=float(opt.x);ss,d=profile(n,y,p)
    a=float(d[0]+d[2]/p);b=float(8*(d[1]-d[2]/(p-1)));c=float(8**p*d[2]/(p*(p-1)))
    pred=a+b/n+c/n**p
    assert np.max(np.abs(pred-X(n,p)@d))<1e-12
    return dict(a=a,b=b,c=c,p=p,RMSE=float(np.sqrt(ss/len(n))),
                max_residual=float(np.max(np.abs(y-pred))),fitted_values=pred.tolist(),
                residuals=(y-pred).tolist(),prediction_N13=float(a+b/13+c/13**p),
                residual_dof=len(n)-4,search_domain=[-20,20],
                far_domain_RMSE={str(q):float(np.sqrt(profile(n,y,q)[0]/len(n))) for q in [-50,-30,30,50]})

fits=[];rounded=[]
for first in [5,6,7,8,9]:
    mask=N>=first
    fits.append(dict(start_N=first,end_N=12,**solve(N[mask],Y[mask])))
    rounded.append(dict(start_N=first,end_N=12,**solve(N[mask],np.round(Y[mask],4))))
report=dict(operator='lowest scalar SO5 vector v=phi, dimension5 irrep, L0, C2=2',
            data=[dict(N=int(n),Delta_v=float(y)) for n,y in zip(N,Y)],
            model='Delta_v(N)=a+b/N+c/N^p; all four parameters free; no sign restriction on p',
            weights='equal; no pointwise statistical errors provided',fits=fits,
            sensitivity_if_input_rounded_to_four_decimals=rounded,
            sources=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in paths],
            source_notes=['N5-N10 corrected frozen v0.3.0 lowest vector primary track',
                          'N11 production scalar low-K mode; all stored thresholds agree',
                          'N12 existing projected mode equals raw energy, dominant weight1; not part of v0.3.0 blind classification; parity unresolved in this export'],
            conclusion='No stable parameter plateau; p crosses zero, making constant a and c nearly degenerate; small residuals do not establish an infinite-size limit.')
(OUT/'fit_delta_v_four_free_parameters.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'data':report['data'],'fits':[{k:r[k] for k in ['start_N','a','b','c','p','RMSE','residual_dof']} for r in fits],
                  'rounded_to_4dp':[dict(start_N=r['start_N'],a=r['a'],p=r['p']) for r in rounded]},ensure_ascii=False,indent=2))
