"""Independent OPE audit primitives.  No release analysis module is imported.

The fixture stage must pass before audit_data.py reads production matrix elements.
"""
from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre

HERE = Path(__file__).resolve().parent
TOL = 1e-10

def close(actual, expected):
    return math.isfinite(float(actual)) and abs(float(actual)-float(expected)) <= TOL*max(1., abs(float(expected)))

def spin_factor(rank):
    """Integrate the normalized axis STF tensor against Y_l0 / Y_00.

    STF(e_z^l):STF(e_z^l)=l!/(2l-1)!!; its angular polynomial is N_l P_l.
    Integration, not the release's explicit c_l product, supplies the factor.
    """
    if rank < 0 or int(rank) != rank:
        raise ValueError('invalid_rank')
    rank = int(rank)
    norm2 = math.factorial(rank)/math.prod(range(1, 2*rank, 2))
    x, w = leggauss(max(24, rank+2))
    pl = Legendre.basis(rank)(x)
    ratio = np.sqrt(norm2*(2*rank+1)) * np.dot(w, pl*pl)/2
    return float(1/ratio)

def reduce_me(*, route, rank, me1, me2=0., z=None, cg=None, dimz=1,
              px=None, pz=None, parity_certified=False, beta=None,
              vacuum=0., identity_overlap=0., diagonal=False,
              multiplicity=1, tensor_odd_proved=False):
    if z is None or not math.isfinite(z) or abs(z) < 1e-14:
        return {'status':'normalization_missing_or_zero'}
    if multiplicity != 1:
        return {'status':'multiplicity_unresolved'}
    if cg is None or not math.isfinite(cg) or cg < 1e-12:
        return {'status':'cg_unavailable'}
    if not parity_certified or px not in (-1,1) or pz not in (-1,1):
        return {'status':'parity_unresolved'}
    if route == 'phi':
        connected = me1
        insertion_p = -1
    elif route == 'T':
        if rank % 2 and not tensor_odd_proved:
            return {'status':'tensor_odd_unproved'}
        connected = me1 + (-1)**rank*me2
        insertion_p = 1
    elif route == 'S':
        if beta is None or len(beta) != 2:
            return {'status':'beta_missing'}
        connected = beta[0]*me1+beta[1]*me2-vacuum*identity_overlap
        connected *= (1+px*pz)/2
        insertion_p = 1
    else:
        raise ValueError(route)
    if px*insertion_p*pz != 1 and abs(connected/z) > TOL:
        return {'status':'PH_forbidden_nonzero','connected':connected}
    signed = diagonal and route in ('S','T')
    normalized = connected/(z if route == 'S' and signed else abs(z)) if signed else abs(connected)/abs(z)
    iso = spin_factor(rank)*normalized/cg
    return {'status':'ok','connected':connected,'lambda_iso':iso,
            'lambda_3j':iso*math.sqrt(dimz),'signed':signed}

def line_fit(ns, ys):
    """Centered closed-form OLS, independent of release matrix least squares."""
    x = 1/np.asarray(ns, float)
    y = np.asarray(ys, float)
    if len(x) < 4:
        return {'status':'insufficient_points'}
    xc = x-x.mean()
    slope = float(xc@(y-y.mean())/(xc@xc))
    intercept = float(y.mean()-slope*x.mean())
    residual = y-intercept-slope*x
    variance = float(residual@residual)/(len(x)-2)
    se = math.sqrt(variance*(1/len(x)+float(x.mean()**2/(xc@xc))))
    return {'status':'ok','value':intercept,'se':se,'slope':slope}

def fit_windows(values):
    main = line_fit(range(6,11), [values[n] for n in range(6,11)])
    alts = [line_fit(ns,[values[n] for n in ns]) for ns in [range(5,10), range(7,11)]]
    shift = max(abs(a['value']-main['value']) for a in alts)
    return {**main,'sys_window':shift,'err_main':math.hypot(main['se'],shift),'alternative_intercepts':[a['value'] for a in alts]}

def fixture_suite():
    rows = []
    def check(name, good, detail):
        rows.append({'fixture':name,'passed':bool(good),'detail':detail})
    for l in range(9):
        exact = math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l))
        got = spin_factor(l)
        check(f'harmonic_rank_{l}',close(got,exact),{'actual':got,'expected':exact})
    kw = dict(route='phi',rank=0,me1=2.,z=2.,cg=1.,dimz=5,
              px=1,pz=-1,parity_certified=True)
    v = reduce_me(**kw)
    check('vacuum_positive',close(v['lambda_iso'],1.) and close(v['lambda_3j'],math.sqrt(5)),v)
    bad = reduce_me(**{**kw,'z':4.})
    check('wrong_normfactor_detected',not close(bad['lambda_iso'],1.),bad)
    bad = reduce_me(**{**kw,'z':None})
    check('missing_normfactor_rejected',bad['status']=='normalization_missing_or_zero',bad)
    bad = reduce_me(**{**kw,'z':0.})
    check('zero_normfactor_rejected',bad['status']=='normalization_missing_or_zero',bad)
    bad = reduce_me(**{**kw,'pz':1})
    check('forbidden_phi_nonzero_rejected',bad['status']=='PH_forbidden_nonzero',bad)
    bad = reduce_me(**{**kw,'multiplicity':2})
    check('unresolved_multiplicity_rejected',bad['status']=='multiplicity_unresolved',bad)
    bad = reduce_me(**{**kw,'parity_certified':False})
    check('unresolved_PH_rejected',bad['status']=='parity_unresolved',bad)
    even = reduce_me(route='S',rank=0,me1=3.,me2=7.,z=-1.,cg=1.,
                     px=1,pz=-1,parity_certified=True,beta=[2.,4.])
    check('S_even_forbidden_exact_zero',close(even['connected'],0.) and close(even['lambda_iso'],0.),even)
    s = reduce_me(route='S',rank=0,me1=6.,me2=0.,z=-2.,cg=1.,
                  px=1,pz=1,parity_certified=True,beta=[1.,0.],vacuum=8.,
                  identity_overlap=1.,diagonal=True)
    check('signed_S_vacuum_subtraction',close(s['connected'],-2.) and close(s['lambda_iso'],1.),s)
    t = reduce_me(route='T',rank=1,me1=1.,me2=.2,z=1.,cg=1.,
                  px=1,pz=1,parity_certified=True)
    check('odd_tensor_without_proof_rejected',t['status']=='tensor_odd_unproved',t)
    l2 = reduce_me(**{**kw,'rank':2,'me1':1.,'z':1.,'dimz':1})
    check('missing_spin_factor_detected',not close(l2['lambda_iso'],1.),l2)
    check('wrong_sqrt_dimension_detected',not close(v['lambda_3j'],v['lambda_iso']*5),v)
    exact = line_fit(range(5,11),[1.25+.7/n for n in range(5,11)])
    check('linear_intercept_positive',close(exact['value'],1.25),exact)
    check('sparse_fit_rejected',line_fit([7,8,9],[1,1,1])['status']=='insufficient_points',{})
    check('relative_tolerance_boundary',close(1e6+1e-5,1e6) and not close(1e6+.001,1e6),{})
    result = {'all_passed':all(x['passed'] for x in rows),'tolerance':'1e-10*max(1,abs(expected))','fixtures':rows}
    (HERE/'fixtures.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    if not result['all_passed']:
        raise AssertionError([x for x in rows if not x['passed']])
    return result

if __name__ == '__main__':
    result = fixture_suite()
    print(json.dumps({'all_passed':result['all_passed'],'fixtures':len(result['fixtures'])}))
