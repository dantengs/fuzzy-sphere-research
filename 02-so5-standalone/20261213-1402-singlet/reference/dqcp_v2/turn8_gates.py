"""Fail-closed Turn 8 curve, fit and exact-reference diagnostics."""
import numpy as np
from scipy.stats import norm
from . import analysis


def fit_readiness(fit, *, rank=None):
    """Require a finite conditional fit and every advertised SNR >= 2."""
    if fit.get('status') != 'CONDITIONAL':
        return {'status': 'UNRESOLVED_FIT', 'reason': fit.get('status', 'missing status')}
    if rank is not None and fit.get('central_rank') != rank:
        return {'status': 'UNRESOLVED_RANK', 'actual': fit.get('central_rank'), 'required': rank}
    snr = fit.get('snr', {})
    values = np.asarray(snr.get('snr', []), dtype=float)
    if (snr.get('status') != 'CONDITIONAL_PASS' or values.size == 0
            or not np.isfinite(values).all() or np.min(values) < 2):
        return {'status': 'UNRESOLVED_SIGNAL_TO_NOISE', 'snr': snr}
    value = fit.get('E_S', fit.get('value'))
    se = fit.get('se')
    if value is None or se is None or not np.isfinite([value, se]).all() or se < 0:
        return {'status': 'UNRESOLVED_NONFINITE_FIT'}
    return {'status': 'CONDITIONAL_PASS'}


def raw_bonferroni(family, *, n, pair_count, alpha=.01):
    """Two-sided FWER test of the complete original per-anchor ED family.

    Normal marginal approximation is conditional on finite-dt QMC errors;
    comparisons are against continuous-time finite-Theta ED, so discretization
    and correlations are not removed by passing this statistical test.
    """
    channels=('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT','phi_para')
    if n not in (4,5) or pair_count!=40:
        return {'status':'UNRESOLVED_INCOMPLETE_FAMILY','reason':'expected N=4/5 with all 40 declared anchor pairs'}
    dims=len([k for k in (0,2,4) if k<n]);required={'singlet':(pair_count,dims,dims),
        **{'channel_'+k:(pair_count,) for k in channels},'energy':(),'m2':(),'S_L':(3,)}
    if set(family)!=set(required) or not 0<alpha<1:
        return {'status':'UNRESOLVED_INCOMPLETE_FAMILY','missing':sorted(set(required)-set(family)),
                'unexpected':sorted(set(family)-set(required))}
    entries={};all_z=[]
    for name,shape in required.items():
        row=family[name]
        try:
            x=np.asarray(row['value'],float);e=np.asarray(row['se'],float);y=np.asarray(row['finite_theta_ED'],float)
            if x.shape!=shape or e.shape!=shape or y.shape!=shape:return {'status':'UNRESOLVED_SHAPE','component':name,'expected':shape,'actual':x.shape}
            if not np.isfinite(x).all() or not np.isfinite(e).all() or not np.isfinite(y).all() or np.any(e<=0):
                return {'status':'UNRESOLVED_INVALID_ERRORS','component':name}
            z=(x-y)/e;entries[name]={'shape':shape,'z':z.tolist(),'max_abs_z':float(np.max(np.abs(z)))};all_z.extend(np.ravel(z))
        except (TypeError,KeyError,ValueError):return {'status':'UNRESOLVED_INVALID_COMPONENT','component':name}
    z=np.asarray(all_z);threshold=float(norm.isf(alpha/(2*z.size)))
    return {'status':'CONDITIONAL_PASS' if np.max(np.abs(z))<=threshold else 'UNRESOLVED_FWER',
            'alpha':alpha,'tests':int(z.size),'threshold_abs_z':threshold,'max_abs_z':float(np.max(np.abs(z))),
            'components':entries,'scope':'all per-anchor singlet matrix entries, eight channels and five equal observables; finite-dt QMC vs continuous-time finite-Theta ED; normal approximation'}


def exact_window_consistency(times, matrices, n, definitions, ed_gap):
    """Exact finite-Theta curve in each declared subspace against ED gap.

    Passing bounds the fitted gap discrepancy to 15% in these windows; it
    does not prove the absence of every pedestal or excited contribution.
    Full V0 basis is diagnostic only and never replaces the primary basis.
    """
    t=np.asarray(times,float); c=np.asarray(matrices,complex); out={}
    if c.ndim!=3 or c.shape[0]!=len(t) or not np.isfinite(c).all() or not np.isfinite(ed_gap) or ed_gap<=0:
        return {'status':'UNRESOLVED_INVALID_ED_REFERENCE','windows':{}}
    for spec in definitions:
        name=spec['label']; win=spec['window']; diag={}
        try:
            if n==4:
                curve=c[:,1,1];fit=analysis.fit_connected(t,curve,win);rank=1
            else:
                sub=c[:,1:3,1:3]
                fit=analysis.heldout_gevp(t,sub,sub,train_ids=(0,),validation_ids=(1,),t0=spec['t0'],td=spec['td'],fit_window=win)
                rank=fit.diagnostics.get('rank')
                vec=np.asarray(fit.diagnostics.get('vector_real',[]))+1j*np.asarray(fit.diagnostics.get('vector_imag',[]))
                curve=np.einsum('i,tij,j->t',vec.conj(),sub,vec) if vec.shape==(2,) else np.full(len(t),np.nan)
                full=analysis.heldout_gevp(t,c,c,train_ids=(0,),validation_ids=(1,),t0=spec['t0'],td=spec['td'],fit_window=win)
                diag={'full_basis_status':full.status,'full_basis_rank':full.diagnostics.get('rank'),'full_basis_gap':full.value}
            required=1 if n==4 else 2
            good=fit.status=='CONDITIONAL' and rank==required and fit.value is not None and np.isfinite(fit.value)
            delta=abs(float(fit.value)-ed_gap) if good else None
            idx=analysis._window(t,win);values=np.asarray(curve)[idx]
            if np.max(np.abs(values.imag))>1e-10*max(1.,float(np.max(np.abs(values.real)))) or not np.isfinite(values).all() or np.any(values.real<=0):raise ValueError('invalid projected ED curve')
            gaps=np.log(values.real[:-1]/values.real[1:])/np.diff(t[idx]);point_ok=bool(np.isfinite(gaps).all() and np.all(np.abs(gaps-ed_gap)<=.15*ed_gap))
            out[name]={'status':'CONDITIONAL_PASS' if good and delta<=.15*ed_gap and point_ok else 'UNRESOLVED_ED_WINDOW',
                       'exact_fit_gap':fit.value,'exact_gap':ed_gap,'difference':delta,'budget':.15*ed_gap,'rank':rank,
                       'pointwise_gaps':gaps.tolist(),'pointwise_intervals':np.stack((t[idx[:-1]],t[idx[1:]]),axis=1).tolist(),
                       'pointwise_pass':point_ok,**diag}
        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as e:
            out[name]={'status':'UNRESOLVED_ED_FIT','reason':str(e)}
    return {'status':'CONDITIONAL_PASS' if out and all(v['status']=='CONDITIONAL_PASS' for v in out.values()) else 'UNRESOLVED_ED_WINDOW',
            'windows':out,'scope':'exact finite-Theta ED; 15% spectral budget; does not prove absence of a pedestal'}
