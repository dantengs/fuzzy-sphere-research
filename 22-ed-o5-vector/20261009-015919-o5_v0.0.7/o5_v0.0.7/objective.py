"""Independent-N protected-spectrum fit; no cross-N term selects couplings."""
import math

CHANNELS = [
    ('vacuum_S',0,0,0,0,0.,2), ('phi',0,1,0,1,2.,1),
    ('T2',0,2,0,0,5.,1), ('J',1,1,1,0,3.,1),
    ('stress',2,0,0,0,0.,1), ('dphi',1,1,0,1,2.,1),
    ('dS',1,0,0,0,0.,1), ('dT2',1,2,0,0,5.,1),
    ('ddphi',2,1,0,1,2.,1),
]
SEEDS = [(0.197,-0.0985),(0.162,-0.085),(0.157,-0.085)]
BOUNDS = ((0.12,0.22),(-0.115,-0.07))
INITIAL_STEP = (0.01,0.005)
MIN_STEP = (0.0025,0.00125)
MAX_POINTS = 27

def key(point):
    return f'U{point[0]:.8f}_h{point[1]:.8f}'

def objective(E):
    e0 = E['vacuum']
    full = [E['stress']-e0,E['J']-e0,E['phi']-e0,E['S']-e0,E['T2']-e0,
            E['dphi']-E['phi'],E['dS']-E['S'],E['dT2']-E['T2'],E['ddphi']-E['phi']]
    if not all(math.isfinite(v) and v>0 for v in full):
        raise ValueError('missing/nonpositive/nonfinite physical gaps')
    prot=[full[i] for i in (1,0,5,6,7,8)]
    def fit(e,t):
        w=[1/x**2 for x in t]
        alpha=sum(a*b*c for a,b,c in zip(w,e,t))/sum(a*b*b for a,b in zip(w,e))
        cost=math.sqrt(sum(a*(b-alpha*c)**2 for a,b,c in zip(w,t,e))/sum(w))
        if not math.isfinite(alpha) or alpha<=0 or not math.isfinite(cost):
            raise ValueError('nonfinite/invalid fitted energy scale or score')
        return alpha,cost
    af,cf=fit(full,[3.,2.,.516985,1.7182,1.162,1.,1.,1.,2.])
    ap,cp=fit(prot,[2.,3.,1.,1.,1.,2.])
    residuals=[ap*e/t-1 for e,t in zip(prot,[2.,3.,1.,1.,1.,2.])]
    return {'Q_protected':math.sqrt(sum(x*x for x in residuals)/6),
            'alpha_protected':ap,'protected_relative_residuals':residuals,
            'cost_protected_historical_units':cp,'alpha_full':af,
            'cost_full_target_informed':cf,
            'dimensions':{k:ap*(E[k]-e0) for k in ('phi','S','T2','J','stress')}}

def best(rows):
    return min(rows, key=lambda r:(r['objective']['Q_protected'],r['id']))

def neighbours(point, step):
    result=[]
    for axis in range(2):
        for sign in (-1,1):
            p=list(point);p[axis]=round(p[axis]+sign*step[axis],8)
            if BOUNDS[axis][0]-1e-12 <= p[axis] <= BOUNDS[axis][1]+1e-12:
                result.append(tuple(p))
    return result

def boundary(point):
    return any(min(abs(p-lo),abs(p-hi))<1e-9 for p,(lo,hi) in zip(point,BOUNDS))

def next_batch(rows):
    """Reconstruct deterministic coordinate search from completed point data."""
    table={r['id']:r for r in rows}
    missing=[p for p in SEEDS if key(p) not in table]
    if missing:return missing,{'reason':'historical_seeds'}
    current=min((table[key(p)] for p in SEEDS),key=lambda r:(r['objective']['Q_protected'],r['id']))
    step=list(INITIAL_STEP)
    for _ in range(1000):
        point=(current['U1'],current['h1']);near=neighbours(point,step)
        missing=[p for p in near if key(p) not in table]
        if missing:
            room=MAX_POINTS-len(table)
            if room<=0:return [],{'reason':'point_budget','converged_local':False,'step':step}
            return missing[:room],{'reason':'coordinate_poll','centre':point,'step':step}
        candidates=[current]+[table[key(p)] for p in near]
        candidate=best(candidates)
        resolution=max(1e-8,candidate.get('score_resolution',0)+current.get('score_resolution',0))
        if candidate['objective']['Q_protected'] < current['objective']['Q_protected']-resolution:
            current=candidate
            continue
        if all(s<=m+1e-12 for s,m in zip(step,MIN_STEP)):
            return [],{'reason':'resolution_reached','converged_local':not boundary(point),
                       'boundary':boundary(point),'step':step,'selected_id':current['id'],
                       'numerically_indistinguishable_neighbours':[r['id'] for r in candidates if
                        abs(r['objective']['Q_protected']-current['objective']['Q_protected'])<=
                        max(1e-8,r.get('score_resolution',0)+current.get('score_resolution',0))]}
        step=[max(s/2,m) for s,m in zip(step,MIN_STEP)]
    raise RuntimeError('optimizer transition loop did not terminate')
