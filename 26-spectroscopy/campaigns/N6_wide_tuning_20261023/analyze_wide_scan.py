"""Wide N6 coupling scan of production-exported affine Hamiltonians.

No physical Hamiltonian is reimplemented. The complete Casimir matrices select
exact SO(5) sectors before diagonalization. Root exclusion uses matrix-norm
bounds with explicit numerical margins; it is a numerical certificate for the
exported double-precision model, not directed-rounding interval arithmetic.
"""
from pathlib import Path
from functools import lru_cache
from collections import Counter
import hashlib,json,tomllib,time
import numpy as np
from scipy.linalg import eigh,eigvalsh
from scipy.optimize import brentq,minimize_scalar

ROOT=Path(__file__).resolve().parent
EXPORT=ROOT/'export'
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
GREF=.8614354464649371
ENERGY_MARGIN=1e-8
GAP_MARGIN=1e-8
MIN_WIDTH=2e-8
MAX_EVALUATIONS=100000
START=time.time()
meta=tomllib.loads((EXPORT/'meta.toml').read_text(encoding='utf-8'))
if meta['status']!='validated_dense_export' or meta['N']!=6:raise RuntimeError('Export validation is missing')
identity=json.loads((ROOT/'input_identity.json').read_text(encoding='utf-8'))
if meta['source_src_tree_sha256_canonical']!=identity['src_tree_sha256_canonical']:raise RuntimeError('Full production source tree mismatch')
if meta['export_script_sha256']!=identity['export_script_sha256']:raise RuntimeError('Export script mismatch')

full={}
for name,info in meta['blocks'].items():
    mats={}
    for key in ['A','B','C2']:
        entry=info[key];path=EXPORT/entry['file'];blob=path.read_bytes()
        if hashlib.sha256(blob).hexdigest()!=entry['sha256']:raise RuntimeError('Matrix SHA mismatch')
        matrix=np.frombuffer(blob,dtype='<f8').reshape((entry['rows'],entry['columns']),order='F').copy()
        if np.linalg.norm(matrix-matrix.T)>1e-10*max(1,np.linalg.norm(matrix)):raise RuntimeError('Nonsymmetric exported matrix')
        mats[key]=(matrix+matrix.T)/2
    full[name]=mats

class Sector:
    def __init__(self,block,c2):
        self.block=block;self.c2=c2
        mats=full[block];w,U=eigh(mats['C2'])
        ids=np.abs(w-c2)<1e-7
        if not np.any(ids):raise RuntimeError(f'Missing C2 {block,c2}')
        self.Q=U[:,ids];self.A=self.Q.T@mats['A']@self.Q;self.B=self.Q.T@mats['B']@self.Q
        self.A=(self.A+self.A.T)/2;self.B=(self.B+self.B.T)/2
        self.dim=len(self.A)
        self.c2_residual=float(np.linalg.norm(mats['C2']@self.Q-c2*self.Q))
        self.leak_A=float(np.linalg.norm(mats['A']@self.Q-self.Q@self.A))
        self.leak_B=float(np.linalg.norm(mats['B']@self.Q-self.Q@self.B))
        if max(self.c2_residual,self.leak_A,self.leak_B)>1e-7:raise RuntimeError('Casimir sector leakage')
        ev=eigvalsh(self.B);self.bmin=float(ev[0]);self.bmax=float(ev[-1])
    @lru_cache(maxsize=None)
    def at(self,g):
        E,V=eigh(self.A-g*self.B,check_finite=False)
        d=-float(V[:,0]@self.B@V[:,0])
        gap=float(E[1]-E[0]) if len(E)>1 else float('inf')
        cluster=int(np.sum(E-E[0]<=1e-9*max(1,abs(E[0]))))
        return dict(E=E,V=V,e=float(E[0]),derivative=d,gap=gap,cluster=cluster)

sectors={name:Sector(name,c2) for name,c2 in [('ground',0),('current',3),('stress',0)]}
diagnostic={('ground',0):sectors['ground']}
for block in ['ground','scalar_L1']:
    for c2 in [0,2,5]:
        if (block,c2) not in diagnostic:diagnostic[block,c2]=Sector(block,c2)

# Choose one COMMON scalar shift; coefficients 2-3+1 cancel it exactly.
weighted=[]
for name,weight in [('ground',1),('current',3),('stress',2)]:
    s=sectors[name];weighted.extend([(s.bmin+s.bmax)/2]*weight)
COMMON_SHIFT=float(np.median(weighted))
NORMS={name:max(abs(s.bmin-COMMON_SHIFT),abs(s.bmax-COMMON_SHIFT)) for name,s in sectors.items()}
L_G=2*NORMS['stress']+3*NORMS['current']+NORMS['ground']
L_D=NORMS['current']+NORMS['ground']
PROJECTION_BUDGET=max(s.leak_A+10*s.leak_B for s in sectors.values())
ENERGY_MARGIN=max(ENERGY_MARGIN,32*PROJECTION_BUDGET)
GAP_MARGIN=max(GAP_MARGIN,8*PROJECTION_BUDGET)

@lru_cache(maxsize=None)
def point(g):
    if point.cache_info().currsize>=MAX_EVALUATIONS:raise RuntimeError('Explicit evaluation budget exhausted')
    states={name:s.at(float(g)) for name,s in sectors.items()}
    e0=states['ground']['e'];ej=states['current']['e'];et=states['stress']['e']
    D=ej-e0;G=2*et-3*ej+e0
    dG=2*states['stress']['derivative']-3*states['current']['derivative']+states['ground']['derivative']
    return dict(g=float(g),G=G,D=D,F=G/D if D>GAP_MARGIN else None,dG=dG,states=states)

def scalar_point(g,include_diagnostics=False):
    p=point(float(g));out={k:p[k] for k in ['g','G','D','F','dG']}
    out['anchors']={name:{k:(None if isinstance(v,float) and not np.isfinite(v) else v) for k,v in state.items() if k not in ['E','V']} for name,state in p['states'].items()}
    out['lowest_full_s0_s0_L0_energy']=float(eigvalsh(full['ground']['A']-g*full['ground']['B'],subset_by_index=[0,0])[0])
    out['singlet_ground_is_lowest_in_full_s0_s0_L0']=abs(out['lowest_full_s0_s0_L0_energy']-p['states']['ground']['e'])<1e-7
    if include_diagnostics and p['D']>GAP_MARGIN:
        out['core_diagnostic_candidates']={}
        for label,c2,index in [('v',2,0),('S',0,1),('T14',5,0)]:
            state=diagnostic['ground',c2].at(float(g));grad=diagnostic['scalar_L1',c2].at(float(g))
            if len(state['E'])<=index:continue
            scalar_E=float(state['E'][index]);grad_E=grad['e'];alpha=2/p['D']
            out['core_diagnostic_candidates'][label]=dict(Delta=alpha*(scalar_E-p['states']['ground']['e']),
                lowest_same_rep_L1_Delta=alpha*(grad_E-p['states']['ground']['e']),
                level1_candidate_gap=alpha*(grad_E-scalar_E),
                level1_candidate_minus_one=alpha*(grad_E-scalar_E)-1,
                identity='lowest specified C2 and spin; not an independent descendant certification away from reference')
    return out

ref=point(GREF)
for name,s in sectors.items():
    err=abs(s.at(GREF)['e']-meta['regression']['energies'][name])
    if err>1e-9:raise RuntimeError(f'Independent frozen-g regression failed {name}')
if abs(ref['F']-meta['regression']['F'])>1e-10:raise RuntimeError('F regression failed')

# Dense initial grid is for reporting. Adaptive matrix-norm exclusion below does
# not assume there cannot be a pair of roots or a tangency between grid points.
grid=np.unique(np.r_[np.linspace(0,2,101),np.linspace(2,10,81),GREF])
samples=[scalar_point(float(g),True) for g in grid]
continuity=[]
for left,right in zip(grid,grid[1:]):
    entry=dict(left=float(left),right=float(right),anchors={})
    for name,s in sectors.items():
        a=s.at(float(left));b=s.at(float(right))
        Ua=a['V'][:,:a['cluster']];Ub=b['V'][:,:b['cluster']]
        sing=np.linalg.svd(Ua.T@Ub,compute_uv=False)
        entry['anchors'][name]=dict(left_cluster=a['cluster'],right_cluster=b['cluster'],
            principal_overlap_min=float(sing.min()),principal_overlap_max=float(sing.max()),
            isolated_both=a['cluster']==b['cluster']==1)
    continuity.append(entry)

certificates=[];root_boxes=[];unresolved=[]
stack=[(float(a),float(b),0) for a,b in zip(grid,grid[1:])]
def curvature_bound(mid,h):
    p=point(mid);bound=0.
    for name,w in [('stress',2),('current',3),('ground',1)]:
        delta=p['states'][name]['gap']-2*NORMS[name]*h-GAP_MARGIN
        if delta<=0 or p['states'][name]['cluster']!=1:return None
        if np.isfinite(delta):bound+=w*2*NORMS[name]**2/delta
    return bound

while stack:
    a,b,depth=stack.pop();mid=(a+b)/2;h=(b-a)/2;p=point(mid)
    # Weyl bound on each lowest eigenvalue applies even at a level crossing.
    if abs(p['G'])>L_G*h+ENERGY_MARGIN:
        certificates.append(dict(a=a,b=b,method='G_Lipschitz_exclusion',margin=abs(p['G'])-L_G*h-ENERGY_MARGIN));continue
    gap_lower=p['D']-L_D*h-GAP_MARGIN
    M=curvature_bound(mid,h)
    mono=None
    if M is not None:
        lo=p['dG']-M*h-ENERGY_MARGIN;hi=p['dG']+M*h+ENERGY_MARGIN
        if hi<0:mono='decreasing'
        elif lo>0:mono='increasing'
    pa=point(a);pb=point(b)
    signed=pa['G']*pb['G']<0
    if mono is not None and min(abs(pa['G']),abs(pb['G']))>ENERGY_MARGIN:
        if not signed:
            certificates.append(dict(a=a,b=b,method='G_monotone_same_sign_exclusion',direction=mono));continue
        if gap_lower>0:
            g=float(brentq(lambda x:point(float(x))['G'],a,b,xtol=5e-14,rtol=1e-14))
            root_boxes.append(dict(a=a,b=b,g=g,F=point(g)['F'],G=point(g)['G'],
                direction=mono,D_lower_bound=gap_lower,derivative_variation_bound=M*h,
                midpoint_dG=p['dG'],method='signed_bracket_and_isolated_eigenvalue_curvature_bound'))
            certificates.append(dict(a=a,b=b,method='one_simple_F_root',g=g));continue
    if b-a<=MIN_WIDTH or depth>=35:
        opt=minimize_scalar(lambda x:abs(point(float(x))['G']),bounds=(a,b),method='bounded',options={'xatol':1e-14})
        unresolved.append(dict(a=a,b=b,min_abs_G=float(opt.fun),at_g=float(opt.x),
             F=point(float(opt.x))['F'],D_lower_bound=gap_lower,
             reason='potential_tangent_or_endpoint_zero_or_unresolved_isolation_at_numerical_resolution'));continue
    if point.cache_info().currsize>MAX_EVALUATIONS-20:
        unresolved.append(dict(a=a,b=b,reason='evaluation_budget'));continue
    stack.extend([(a,mid,depth+1),(mid,b,depth+1)])

# Merge repeated root boxes when an exact root is a shared partition endpoint.
root_boxes.sort(key=lambda r:r['g']);roots=[]
for r in root_boxes:
    if roots and abs(roots[-1]['g']-r['g'])<1e-7 and max(roots[-1]['a'],r['a'])<=min(roots[-1]['b'],r['b'])+1e-14:continue
    roots.append(r)
for r in roots:
    r['point']=scalar_point(r['g'],True)
    r['shift_from_old_g']=r['g']-GREF
    r['Fprime_Hellmann_Feynman_at_zero']=point(r['g'])['dG']/point(r['g'])['D']
    r['scope']='root of the specified finite-N anchor equation; not a thermodynamic critical-point certificate'

# Report extrema and unusually small |F| on the reporting grid even if no sign
# change occurred. The adaptive coverage, not this list, is the exclusion test.
extrema=[]
for a,b in zip(grid,grid[1:]):
    da=point(float(a))['dG'];db=point(float(b))['dG']
    if da*db<0:
        x=float(brentq(lambda t:point(float(t))['dG'],float(a),float(b)))
        extrema.append(scalar_point(x,True))

# Numerically check complete interval coverage; no discarded intervals allowed.
cover=sorted([(r['a'],r['b']) for r in certificates+unresolved])
if not cover or abs(cover[0][0])>1e-12 or abs(cover[-1][1]-10)>1e-12:raise RuntimeError('Coverage endpoints failed')
for a,b in zip(cover,cover[1:]):
    if abs(a[1]-b[0])>2e-12:raise RuntimeError('Adaptive interval coverage has a gap or overlap')

# Independently cover the denominator: a zero of G is relevant only where the
# current excitation gap is positive. These bounds concern the entire interval,
# not just the reporting samples.
gap_stack=[(0.,10.)];gap_certificates=[];gap_unresolved=[]
while gap_stack:
    a,b=gap_stack.pop();mid=(a+b)/2;h=(b-a)/2
    lower=point(mid)['D']-L_D*h-GAP_MARGIN
    if lower>0:
        gap_certificates.append(dict(a=a,b=b,positive_current_gap_lower_bound=lower));continue
    if b-a<=MIN_WIDTH:
        gap_unresolved.append(dict(a=a,b=b,lower_bound=lower));continue
    gap_stack.extend([(a,mid),(mid,b)])

near_root_samples=[scalar_point(float(g),True) for g in np.linspace(GREF-5e-5,GREF+5e-5,101)]

report=dict(N=6,g_range=[0,10],old_g=GREF,root_function='G=2*ET-3*EJ+E0; F=G/(EJ-E0) only for positive current gap',
    production_version=meta['tcc_version'],production_commit=meta['expected_production_commit'],
    export_meta_sha256=hashlib.sha256((EXPORT/'meta.toml').read_bytes()).hexdigest(),
    numerical_margins=dict(G_margin=ENERGY_MARGIN,current_gap_margin=GAP_MARGIN,min_candidate_width=MIN_WIDTH,projection_leakage_budget=PROJECTION_BUDGET),
    sector_dimensions={k:s.dim for k,s in sectors.items()},common_B_scalar_shift=COMMON_SHIFT,
    shifted_B_operator_norms=NORMS,G_global_Lipschitz=L_G,gap_global_Lipschitz=L_D,
    reference=scalar_point(GREF,True),samples=samples,near_root_samples=near_root_samples,adjacent_sample_continuity=continuity,
    roots=roots,unresolved_intervals=unresolved,adaptive_interval_certificates=certificates,
    positive_current_gap_interval_certificates=gap_certificates,current_gap_unresolved_intervals=gap_unresolved,
    interval_method_counts=dict(Counter(r['method'] for r in certificates)),
    derivative_zero_candidates=extrema,evaluations=point.cache_info().currsize,
    elapsed_seconds=time.time()-START,
    conclusion='All intervals accounted for; interpret unresolved intervals explicitly. Numerical matrix-norm certificate uses double precision with margins, not formal directed-rounding interval arithmetic.',
    scope_limits=['specified SO5-target branches, not all possible physical stress candidates',
                  'only some subgroup/spin blocks; no full-Hilbert global-ground certificate',
                  'root of finite-size matching does not prove true criticality',
                  'first-descendant candidates away from reference are not certified conformal family identities'])
(OUT/'wide_scan.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
print(json.dumps({'root_count':len(roots),'roots':[{k:r[k] for k in ['g','F','shift_from_old_g']} for r in roots],
    'unresolved_intervals':len(unresolved),'method_counts':report['interval_method_counts'],
    'evaluations':report['evaluations'],'seconds':report['elapsed_seconds']},ensure_ascii=False,indent=2))
