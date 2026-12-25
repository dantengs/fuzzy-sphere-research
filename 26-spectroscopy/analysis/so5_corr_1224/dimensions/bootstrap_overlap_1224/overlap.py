from pathlib import Path
import numpy as np, re, csv, json
p=Path(r'E:\CodeXFiles\DQCP_vstmixing\dqcp-vst-mixing-data')
d=Path.cwd()
l=Path(r'E:\CodeXFiles\simBootstrap\outputs\so5_gap44_edgealigned_20261029')
m=Path(r'E:\CodeXFiles\simBootstrap\outputs\so5_nogap_primal_nested_20261021')
w=Path(r'D:\WorkSpace\mathematica\cftboot_cluster\SO5_DQCP\v_singlet\Gst')/'3d'
def read(f):
 with f.open(encoding='utf-8-sig') as file:return list(csv.DictReader(file))

import pandas as pd, hashlib, sys
from scipy.spatial import cKDTree
from scipy.interpolate import PchipInterpolator,CubicSpline
from scipy.optimize import brentq
from fractions import Fraction
assert d==Path(__file__).resolve().parent
sys.path.insert(0,str(d.parent))
src=d.parents[2]/'cpt_1224'
ed=d.parent/'gc_band_09_12'
r1=p.parent/'manuscript_review_20261204/source/data/fuzzy_R1'
pairs=Path(r'E:\CodeXFiles\SO5DQCP\rho_gap_response\paired-inputs.csv')
hashes={}
def add(f):
 hashes[str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
 return f
def frame(f):return pd.read_csv(add(f))
def save(a,name):
 if not isinstance(a,pd.DataFrame):a=pd.DataFrame(a)
 a.to_csv(name,index=False,encoding='utf-8-sig')
o=frame(ed/'observations.csv')
c=frame(ed/'conditional.csv').query("group=='all'").rename(columns={'ds':'s'}).copy()
assert len(c)==124 and c[['window','model','gc']].drop_duplicates().shape[0]==124
assert len(o)==32
for k in ('t','s'):
 np.testing.assert_allclose((o['energy'+k]-o.energy0)/(o.energyphi-o.energy0),o[k+'_over_phi'],rtol=0,atol=1.e-12)
 np.testing.assert_allclose(o[k+'_J']/o.phi_J,o[k+'_Pphi']/o.phi_Pphi,rtol=0,atol=1.e-12)
a,b=o.query('N>=10').t_over_phi.agg(['min','max'])
bands={'observed':(a,b),'N5_12':tuple(o.t_over_phi.agg(['min','max'])),**{'pm'+str(x):(2.49-x,2.49+x) for x in (.01,.025,.05,.10)}}
def annotate(x):
 x['rt']=x.t/x.phi
 x['rs']=x.s/x.phi
 x['broad']=x.phi.between(.51,.60)&x.s.between(2.50,2.72)&x.t.between(1.27,1.47)
 x['narrow']=x.phi.between(.54,.57)&x.s.between(2.54,2.68)&x.t.between(1.35,1.42)
 x['band']=x.rt.between(a,b)
 return x
annotate(c)

cuts=[]
for (win,mod),x in c.groupby(['window','model']):
 for box in ('unrestricted','broad','narrow'):
  y=x if box=='unrestricted' else x[x[box]]
  for tag,(lo,hi) in bands.items():
   z=y[y.rt.between(lo,hi)]
   cuts.append(dict(window=win,model=mod,box=box,tag=tag,low=lo,high=hi,pre=len(y),min_ratio=y.rt.min(),max_ratio=y.rt.max(),hits=len(z),gc_list=' '.join('%.2f'%g for g in z.gc),**{k+'_'+end:getattr(z[k],end)() for k in ('phi','s','t','gc') for end in ('min','max')}))
save(cuts,'sensitivity.csv')
def number(v):
 v=v.strip().split(chr(96))[0].replace(' ','')
 return float(Fraction(v)) if '/' in v else float(v)
pr='Proj_SO5_3d_L'
paths={tag:w/(pr+'27_Ev_Sst_GSstDsDt'+ext) for tag,ext in zip(['base','33','44'],['_sSlice_ver2','_Gst33_sSlice_ver2','_Gst44_sSlice_ver3'])}
paths.update({str(h)+'G':w/(pr+str(h)+'_Ev_Sst_GstDsDt') for h in (27,43)})
paths.update({'s2':w.parent.parent/'Gs'/(pr+'27_Ev_Ss_DSsDs'),'t2':w.parent.parent/'Gt'/(pr+'27_Ev_St_GStDt')})
frames={};counts=[];witness=[];bounds=[];recheck=[]
for tag,f in paths.items():
 s=add(f/'project_status.txt').read_text(encoding='utf-8-sig').replace(chr(92)+'\n','')
 r=re.findall(r'"TerminateReason"\s*->\s*"([^"]+)"',s)
 ds=re.findall(r'"DeltaList"\s*->\s*\{([^}]+)\}',s)
 assert len(ds)*2==len(r) and r[::2]==r[1::2] and set(r)=={'primal','dual'},(tag,len(r),len(ds),set(r))
 cols=['phi',tag[0]] if tag.endswith('2') else ['phi','s','t']
 x=pd.DataFrame([[number(v) for v in q.split(',')] for q in ds],columns=cols)
 x['tag']=tag;x['id']=np.arange(len(ds))+1;x['status']=r[::2]
 if len(cols)==3:annotate(x)
 else:
  if tag=='t2': x['rt']=x.t/x.phi
  if tag=='s2': x['rs']=x.s/x.phi
 frames[tag]=x
 for status,y in x.groupby('status'):
  z=y[y.phi.between(.51,.6)]
  val=dict(tag=tag,status=status,total=len(y),phi_ED=len(z))
  if len(cols)==3:
   val.update(max_s=y.s.max(),min_phi_s_ge_250=y[y.s>=2.5].phi.min(),n_s_gt_250=(y.s>2.5).sum(),broad=y.broad.sum(),narrow=y.narrow.sum(),phi_t_ED=z.t.between(1.27,1.47).sum(),phi_t_ED_band=(z.t.between(1.27,1.47)&z.band).sum(),phi_ED_band=z.band.sum(),max_rt_EDphi=z.rt.max(),max_s_EDphi=z.s.max(),min_phi_band=y[y.band].phi.min(),min_phi_249=y[y.rt>=2.49].phi.min())
   if tag in ['base','33','44']:
    cf=l/(status+'_all.csv') if tag=='44' else m/(('native' if tag=='base' else 'gap33')+'_'+status+'.csv')
    xy=frame(cf)[['Delta_v','Delta_s','Delta_t']].values
    err=cKDTree(y[cols].values).query(xy)[0]
    miss=cKDTree(xy).query(y[cols].values)[0]
    recheck.append(dict(tag=tag,status=status,N_old=len(xy),N_now=len(y),maxdist=err.max(),unmatched_old=(err>1e-11).sum(),unmatched_now=(miss>1e-11).sum()))
  else:val.update(max_gap_EDphi=z[tag[0]].max(),max_ratio_EDphi=(z[tag[0]]/z.phi).max())
  counts.append(val)
  if status!='dual' or tag in ('33','44'):continue
  for name,s0,t0 in [('band',2.50,a),('ratio249',2.50,2.49),('broad',2.50,None),('all_models',c.s.min(),c.rt.min()),('narrow',2.54,a)]:
   left,right=(.54,.57) if name=='narrow' else (.51,.60)
   zz=z[z.phi.between(left,right)].copy()
   if 's' in cols:zz=zz[zz.s<s0-1.e-12]
   if 't' in cols:zz=zz[zz.t<(zz.phi*t0 if t0 else 1.27)-1.e-12]
   v=np.unique(zz.phi)
   bounds.append(dict(tag=tag,criterion=name,count=len(zz),n_phi=len(v),min_phi=min(v,default=None),max_phi=max(v,default=None),max_hole=max(np.diff(np.r_[left,v,right]))))
   if name=='band':
    # Line number in the DeltaList sequence retains the original precision in the source.
    zz['phi_text']=[ds[i-1].split(',')[0].strip() for i in zz.id]
    witness.append(zz)
del s
cloud=pd.concat(frames.values(),ignore_index=True)
save(cloud,'classified.csv.gz');save(counts,'coverage.csv');save(bounds,'fixed_phi.csv')
save(pd.concat(witness),'dual_evidence.csv')
save(recheck,'archive_check.csv')

assert sum(z['unmatched_old'] for z in recheck)==0
print('coverage',len(cloud),cloud.status.value_counts().to_dict())
for f in (w.parent.parent/'Gs/SO5_v_Ss_DSsDs.m',w.parent.parent/'Gt/SO5_v_St_GtDt.m',Path(r'D:\github\images\simpleboot\Packages\ThetaSampler.m')):add(f)
# Conditional nondecreasing gap upper limits, no assertion of smoothness or interpolation in v.
stairs=[];check=[]
for k in ('s','t'):
 y=frames[k+'2'].sort_values('phi')
 du=y[y.status=='dual'];prm=y[(y.status=='primal')&(y.phi>=.5)]
 def upper(v):return du.loc[du[du.phi>=v][k].idxmin()]
 def lower(v):return prm.loc[prm[prm.phi<=v][k].idxmax()]
 knots=np.unique(np.r_[.51,y[y.phi.between(.51,.60)].phi,.60])
 # Bound on a closed interval using only dual points at the right or beyond.
 for u,v in zip(knots[:-1],knots[1:]):
  h=upper(v);lo=lower(u)
  stairs.append(dict(channel=k,left=u,right=v,upper=h[k],upper_phi=h.phi,upper_id=h.id,max_ratio=h[k]/u,lower=lo[k],lower_phi=lo.phi,lower_id=lo.id))
 sub=du[du.phi.between(.51,.60)&(du[k]<(2.50 if k=='s' else a*du.phi))]
 radius=max(sub.phi.min()-.51,.60-sub.phi.max(),np.diff(sub.phi).max()/2)
 target=2.50 if k=='s' else a
 peak=(sub.s if k=='s' else sub.rt).max()
 rm=prm[prm.phi.between(.51,.60)]
 violations=sum(upper(r.phi)[k]<=r[k] for _,r in rm.iterrows())
 check.append(dict(channel=k,n_primal=len(rm),order_conflicts=violations,n_dual=len(sub),peak=peak,radius=radius,min_L=(target-peak)/radius))
 for tab in (c,):
  h=[upper(q) for q in tab.phi];tab[k+'_max_mono']=[r[k] for r in h];tab[k+'_upper_id']=[r.id for r in h]
st=pd.DataFrame(stairs)
print('conditional upper',st.groupby('channel')[['upper','max_ratio','upper_phi']].max(),check)
print('excesses',[(k,(c[k]-c[k+'_max_mono']).min(),(c[c.band][k]-c[c.band][k+'_max_mono']).min()) for k in ('s','t')])
save(st,'conditional_bounds.csv');save(check,'regularity.csv')
save(c[['window','model','gc','phi','s','t','rt','broad','narrow','band','train','p','bound','s_max_mono','s_upper_id','t_max_mono','t_upper_id']],'ed_joint.csv')
# Table III OPE comparison and energy-scale invariant tangent.
import shared as sh, multi as mt
for f in (d.parent/'analyze.py',d.parent/'shared.py',d.parent/'multi.py',ed/'ranges.py'):add(f)
grid,spec,matched,inputs,_=sh.load()
hashes.update(sh.HASH)
z=(25/14)**.25
cols=['phiphis','ttt','stt','sss']
def cand(tag,cut,delta,rat):
 v,s,t=map(float,delta)
 fp,fttt,ft,fs=np.array(rat,dtype=float)*[1/z,14**.25/z,1/z,1/z]
 return dict(tag=tag,cutoff=cut,phi=v,s=s,t=t,rt=t/v,rs=s/v,phiphis=fp,ttt=fttt,stt=ft,sss=fs,Q=ft/fp,H=fs/fp,D=(ft/fp-t/v)/(fs/fp-s/v))
mix=[]
for r in frame(p/'comparison/bootstrap_cutoff_candidates.csv').itertuples():
 mix.append(cand('paper_%d_%.2f'%(r.Lambda,r.next_tensor_gap),r.Lambda,(r.Delta_phi,r.Delta_s,r.Delta_t),(r.phi_phi_s_ratio,r.t_t_t_ratio,r.s_t_t_ratio,r.s_s_s_ratio)))
for r in frame(pairs).itertuples():
 mix.append(cand(r.tag,r.cutoff,(r.deltaV,r.deltaS,r.deltaT),(r.svv,r.ttt,r.stt,r.sss)))
mix=annotate(pd.DataFrame(mix))
save(mix,'mixed_candidates.csv')
print(mix[['tag','phi','s','t','rt','Q','H','D']].to_string(index=False))
table=frame(p/'comparison/table3_ope_lambda.csv').iloc[:4]
np.testing.assert_allclose(mix.loc[3,cols].to_numpy(float),table.bootstrap,atol=2e-11,rtol=0)
routes=frame(p/'fuzzy_sphere/ope/manuscript/scalar_insertion_routes.csv').set_index('N')
direct=frame(r1/'finite_size_summary.csv').set_index('N')
contract=frame(r1/'table_III_contractions.csv')
contract['raw']=contract.me*contract.spin_factor*contract.lambda_over_isometric/(contract.cg_iso*contract.normalization_Z_used)
ab=contract.quantity.isin(['abs_J','abs_T'])
contract.loc[ab,'raw']=contract.loc[ab,'raw'].abs()
assert len(contract)==56 and contract[['N','quantity']].drop_duplicates().shape[0]==56
err=(contract.raw-contract.manuscript_lambda).abs().max()
assert err<1e-11
save(contract[['N','quantity','me','spin_factor','cg_iso','normalization_Z_used','lambda_over_isometric','raw','manuscript_lambda']],'ope_check.csv')
oe=[];roots=[];sec=[];K={};qd=[]
panel=frame(p/'comparison/fixed_coupling_singlet.csv').query("panel=='a'").set_index(['N','g'])
for i,n in enumerate(sh.NS):
 f=direct.loc[n]
 for r in contract[contract.N==n].itertuples(): assert abs(f[r.quantity]-r.raw)<1e-11
 coef={k:f[k]/f.phiphit for k in cols}
 if n>=10:np.testing.assert_allclose(list(coef.values()),table['N%d'%n],atol=1e-11,rtol=0)
 g=f.g_star;u=inputs[i];m0=matched[i];ph=float(m0['phi'])
 rt,rs=float(m0['t'])/ph,float(m0['S'])/ph
 Q,H=f.stt/f.phiphis,f.sss/f.phiphis
 D=(Q-rt)/(H-rs)
 slope=u['HF_scale']*f.phiphis/ph*(Q-rt)
 sep=o[o.N==n].sort_values('g')
 for h in sep.itertuples():
  assert abs(panel.loc[n,h.g]['value']-h.s_J)<1e-10
 for j in range(3):
  row,other=sep.iloc[j],sep.iloc[j+1]
  sec.append(dict(N=n,g1=row.g,g2=other.g,flag1=panel.loc[n,row.g]['evidence'],flag2=panel.loc[n,other.g]['evidence'],delta_rt=other.t_over_phi-row.t_over_phi,delta_rs=other.s_over_phi-row.s_over_phi,D=(other.t_over_phi-row.t_over_phi)/(other.s_over_phi-row.s_over_phi)))
 x=sh.GRID;y=spec[i]
 near=np.sort(np.argsort(abs(x-g))[:8])
 diff=np.polynomial.polynomial.polyfit(x[near]-g,y[near],7)[1]
 der=(diff[2]-rt*diff[1])/ph
 Dpoly=(diff[2]-rt*diff[1])/(diff[0]-rs*diff[1])
 oe.append(dict(N=n,gstar=g,**coef,alt_phiphis=routes.loc[n].vvs_alt/z,alt_stt=routes.loc[n].stt_alt/z,Q=Q,H=H,rt=rt,rs=rs,D=D,Dpoly=Dpoly,slope=slope,slope_poly=der,K=u['K_t']/u['K_phi']))
 roots.append(dict(N=n,min_ratio=sep.t_over_phi.min(),max_ratio=sep.t_over_phi.max(),g_linear=np.interp(2.49,sep.t_over_phi,sep.g,left=np.nan,right=np.nan),g_cubic=brentq(lambda h:CubicSpline(x,y[:,2]/y[:,1])(h)-2.49,.9,1.2) if sep.t_over_phi.min()<=2.49<=sep.t_over_phi.max() else np.nan))
 for scale,den in [('J',np.ones(len(x))),('Pphi',np.array([float(grid[n,h]['dphi']) for h in x])-y[:,1]),('T',y[:,3]/3),('ratio',y[:,1])]:
  mat=y/den[:,None]
  for method,func in [('spline',CubicSpline),('pchip',PchipInterpolator)]:
   K[n,scale,method]=func(x,mat,axis=0).derivative()
oe=pd.DataFrame(oe);sec=pd.DataFrame(sec)
assert (sec.D<0).all() and len(sec)==24
save(oe,'ope.csv');save(roots,'ratio_roots.csv');save(sec,'secants.csv')
print(oe.round(7).to_string(index=False));print(pd.DataFrame(roots).round(6).to_string(index=False))
print('secants',sec.groupby(['flag1','flag2']).D.agg(['min','max','size']),'errors',err,(oe.D-oe.Dpoly).abs().max(),(oe.slope-oe.slope_poly).abs().max())
def findroots(fn,gpoints=np.linspace(.8,1.2,401)):
 h=fn(gpoints);res=[]
 assert np.isfinite(h).all()
 for j in np.where(h[:-1]*h[1:]<0)[0]:
  u=brentq(fn,gpoints[j],gpoints[j+1])
  if abs(fn(u))<1e-7:res.append(u)
 return sorted(res+gpoints[h==0].tolist())
cross=[]
for scale in ['J','Pphi','T','ratio']:
 for method in ['spline','pchip']:
  def response(n,g):
   h=K[n,scale,method](g)
   return h[...,2]/h[...,int(scale!='ratio')]
  for n,m2 in [(i,i+1) for i in range(5,12)]+[(10,12)]:
   vals=findroots(lambda v:response(n,v)-response(m2,v))
   cross.append(dict(scale=scale,method=method,N=n,M=m2,nroot=len(vals),roots=' '.join('%.9f'%v for v in vals)))
for g in [.9,1.,1.1,1.2]:
 tr=mt.recenter(g)
 for i,n in enumerate(sh.NS):
  y=spec[i,list(sh.GRID).index(g)]
  Q,H=tr[i,2]/tr[i,1],tr[i,0]/tr[i,1]
  qd.append(dict(N=n,g=g,Q_frozen=Q,H_frozen=H,D_frozen=(Q-y[2]/y[1])/(H-y[0]/y[1]),K_J=K[n,'J','spline'](g)[2]/K[n,'J','spline'](g)[1]))
save(qd,'transport.csv');save(cross,'crossings.csv')
print(pd.DataFrame(qd).groupby('g').agg({'Q_frozen':['min','max'],'D_frozen':['min','max']}))
print(pd.DataFrame(cross).query('N>=8').pivot(index=['N','M'],columns=['scale','method'],values='roots').to_string())
print('N12 vs paper',oe.iloc[-1][cols].to_numpy()/mix.loc[3,cols].to_numpy(float)-1)
print('N10-12',oe.iloc[-1][cols].to_numpy()/oe.iloc[-3][cols].to_numpy()-1)
print('OPE g* check',max(abs((mt.TRANSPORT['star'][:,:3]-mt.OPE[:,0]).ravel())))


# Prior alternatives have heterogeneous assumptions and include failed validation cases.
legacy=[]
for family,fix in [('ising_transfer','fixgc'),('multi','gc_fixed'),('shared','fixed_gc')]:
 v=frame(d.parent/family/'fits.csv').rename(columns={'label':'case','D_s':'s','D_phi':'phi','D_t':'t'})
 print(family,v[fix].unique()[:8])
 for idx,row in v.iterrows():
  legacy.append(dict(family=family,record=idx+1,case=row['case'],fix_input=row[fix],gc=row.gc,phi=row.phi,t=row.t,s=row.s))
legacy=annotate(pd.DataFrame(legacy))
legacy['range_g_phi']=legacy.gc.between(.9,1.2)&legacy.phi.between(.51,.6)
for k in ('s','t'):
 q=frames[k+'2'].query("status=='dual'")
 legacy[k+'_max_mono']=[q[q.phi>=v][k].min() if .51<=v<=.60 else np.nan for v in legacy.phi]
legacy['passes_conditional']=legacy.range_g_phi&(legacy.s<=legacy.s_max_mono)&(legacy.t<=legacy.t_max_mono)
save(legacy,'previous_models.csv')
print('older sensitivity',legacy.groupby('family').range_g_phi.sum())
print(legacy[legacy.range_g_phi&(legacy.passes_conditional|(legacy.broad&legacy.band))].to_string(index=False))
print('exact fixed coordinates?',[(k,sum(c.phi.isin(frames[k+'2'].phi))) for k in ['s','t']])

# Casimir-ratio control, evaluated on the matching path only.
tracks=['T0041','T0085','T0154','T0035']
levels=frame(r1/'T7_levels_revised.csv')
t=levels[(levels.L==0)&levels.primary_track.isin(tracks)]
assert len(t)==32 and (t.revised_class=='primary').all()
tower=t.pivot(index='N',columns='primary_track',values='Delta')
for track,rep,c2 in zip(tracks,[5,14,30,55],[2,5,9,14]):
 block=t[t.primary_track==track]
 assert set(block.rep.astype(str))=={str(rep)} and (block.C2==c2).all()
 tower['gap_ratio_'+str(rep)]=tower[track]/tower.T0041
 tower['rotor_'+str(rep)]=c2/2
np.testing.assert_allclose(tower.gap_ratio_14,oe.rt,atol=1e-10,rtol=0)
save(tower.reset_index(),'rotor_control.csv')
# All finite-size rows from the preceding window and the two independent 2D gap scans.
rows=[]
for mode in ('J','Pphi','W'):
 for row in o.itertuples():
  v,s,t=[getattr(row,k+'_'+mode) for k in ('phi','s','t')]
  if np.isfinite(t):rows.append(dict(N=row.N,g=row.g,mode=mode,phi=v,s=s,t=t))
u=annotate(pd.DataFrame(rows));save(u,'finite.csv')
print(u.groupby('mode')[['broad','narrow','band']].sum())
print('frozen Q sorted',pd.DataFrame(qd).groupby('g').Q_frozen.apply(lambda x:x.is_monotonic_decreasing))
# Finite-size and hypothetical fixed-point candidates are separate populations.
for file in ['DATA_GUIDE.md','comparison/ope_convention_by_channel.csv']: add(p/file)
for file in ['01_ope_normalization_and_conversion.tex','appendix_ope_extraction_details.tex','01_the_single_correlator_landscape_and_gap_dependence.tex','02_resolution_and_gap_dependence.tex','01_symmetry_projection_and_primary_identification.tex']:
 add(p.parent/'manuscript_R1_opecatalogue_20261112/project'/file)
import scipy
(d/'checks.json').write_text(json.dumps(dict(python=sys.version,scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__,
  spectra=len(o),conditioned=len(c),raw_classifications=len(cloud),unmatched_archive=sum(int(z['unmatched_old']) for z in recheck),
  contraction_max=err,D_max_diff=(oe.D-oe.Dpoly).abs().max(),rt_slope_max_diff=(oe.slope-oe.slope_poly).abs().max(),
  HF_insertion_max_abs=float(np.max(abs(mt.TRANSPORT['star'][:,:3]-mt.OPE[:,0]))),
  secant_neg=int((sec.D<0).sum()),secant_AA=int(((sec.flag1=='A')&(sec.flag2=='A')).sum()),
  all_hits=int(c.band.sum()),hits_narrow=int((c.band&c.narrow).sum()),
  max_upper_s=st[st.channel=='s'].upper.max(),max_upper_rt=st[st.channel=='t'].max_ratio.max()),indent=2),encoding='utf-8')

hashes.update(sh.HASH)
(d/'sources.json').write_text(json.dumps(hashes,ensure_ascii=False,indent=2),encoding='utf-8')

