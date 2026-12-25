"""Spectral diagnostics with explicit conditional and convergence statuses."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import least_squares
from scipy.stats import chi2


@dataclass(frozen=True)
class Estimate:
    value: float | None
    error: float | None
    status: str
    diagnostics: dict


def jackknife(loo):
    v=np.asarray(loo,dtype=float)
    if v.ndim<1 or len(v)<3 or not np.isfinite(v).all():raise ValueError('need >=3 finite whole-chain replicates')
    center=v.mean(axis=0)
    return center,np.sqrt((len(v)-1)/len(v)*np.sum((v-center)**2,axis=0))


def _window(t, window):
    t=np.asarray(t,float)
    if t.ndim!=1 or len(t)<3 or not np.isfinite(t).all() or np.any(np.diff(t)<=0):raise ValueError('strictly increasing times required')
    lo,hi=window
    if not np.isfinite([lo,hi]).all() or hi<=lo:raise ValueError('invalid physical window')
    idx=np.flatnonzero((t>=lo-1e-12)&(t<=hi+1e-12))
    if len(idx)<3:raise ValueError('physical window has fewer than 3 points')
    return idx


def signal_to_noise_gate(t,curve,loo,window,*,min_snr=2.):
    """Predeclared positive-signal gate using whole-chain deletion errors.

    The central curve and all replicate curves must come from the same fixed
    estimator and matching independent-chain deletions. For a learned GEVP
    vector, a validation-only fixed-vector SNR is conditional on training and
    is not an overall uncertainty or proof of a spectral plateau.
    """
    t=np.asarray(t,float);c=np.asarray(curve,complex);r=np.asarray(loo,complex)
    if c.shape!=t.shape or r.ndim!=2 or r.shape[1:]!=t.shape or len(r)<3 or not np.isfinite(min_snr) or min_snr<=0:raise ValueError('invalid SNR inputs')
    idx=_window(t,window)
    if not np.isfinite(c).all() or not np.isfinite(r).all():return {'status':'UNRESOLVED_NONFINITE'}
    a=r.real;se=np.sqrt((len(a)-1)/len(a)*np.sum((a-a.mean(axis=0))**2,axis=0))
    snr=np.divide(c.real,se,out=np.full(len(c),np.nan),where=se>0)
    ok=bool(np.all(c.real[idx]>0) and np.all(np.isfinite(snr[idx])) and np.all(snr[idx]>=min_snr))
    return {'status':'CONDITIONAL_PASS' if ok else 'UNRESOLVED_SIGNAL_TO_NOISE',
            'times':t[idx].tolist(),'signal':c.real[idx].tolist(),'se':se[idx].tolist(),
            'snr':snr[idx].tolist(),'min_required':float(min_snr)}


def fit_connected(t, y, window, *, model='raw', sigma=None):
    """Conditional central fit. Errors require separately recomputed replicates."""
    t=np.asarray(t,float);y=np.asarray(y)
    if np.iscomplexobj(y):
        if np.any(np.abs(y.imag)>1e-10*np.maximum(1.,np.abs(y.real))):
            return Estimate(None,None,'UNRESOLVED_COMPLEX_CURVE',{})
        y=y.real
    y=np.asarray(y,float)
    if y.shape!=t.shape:raise ValueError('curve length differs from times')
    i=_window(t,window);x=t[i];z=y[i]
    if not np.isfinite(z).all():return Estimate(None,None,'UNRESOLVED_NONFINITE',{})
    if sigma is None:s=np.ones_like(z)
    else:
        s=np.asarray(sigma,float)[i]
        if not np.isfinite(s).all() or np.any(s<=0):raise ValueError('invalid sigma')
    if model=='raw':
        if np.any(z<=0):return Estimate(None,None,'UNRESOLVED_NONPOSITIVE',{})
        slope,intercept=np.polyfit(x,np.log(z),1)
        if slope>=0:return Estimate(None,None,'UNRESOLVED_NONDECAYING',{})
        return Estimate(float(-slope),None,'CONDITIONAL',{'model':'single_exp','amplitude':float(np.exp(intercept)),'indices':i.tolist()})
    if model=='exp+c':
        if len(i)<4:return Estimate(None,None,'UNRESOLVED_TOO_FEW_POINTS',{})
        initial=[max(z[0]-z[-1],1e-12),1/max(x[-1]-x[0],1e-12),z[-1]]
        fit=least_squares(lambda p:(p[0]*np.exp(-p[1]*x)+p[2]-z)/s,initial,
                          bounds=([0,1e-12,-np.inf],[np.inf,np.inf,np.inf]))
        rank=int(np.linalg.matrix_rank(fit.jac))
        if not fit.success or rank<3:return Estimate(None,None,'UNRESOLVED_MODEL',{'rank':rank})
        return Estimate(float(fit.x[1]),None,'CONDITIONAL',{'model':'exp+c','amplitude':float(fit.x[0]),'constant':float(fit.x[2]),'rank':rank,'indices':i.tolist()})
    raise ValueError('unknown model')


CURRENT_RELATIVE_BUDGET = 0.05


def current_gap_plateau(taus, central_curve, loo_curves, window, *,
                        relative_budget=CURRENT_RELATIVE_BUDGET, min_snr=2.0):
    """Test one fixed current window using paired whole-chain deletions.

    `loo_curves[i]` must be the ratio of sums after deleting chain i.
    The fit is unweighted least squares on log C, as in fit_connected.
    Compare disjoint halves, then compare at least three immediately
    following lags with the full fit. Windows are never selected by ED.
    """
    times = np.asarray(taus, dtype=float)
    central = np.asarray(central_curve)
    loo = np.asarray(loo_curves)
    if central.shape != times.shape or loo.ndim != 2 or loo.shape[1:] != times.shape or len(loo) < 3:
        raise ValueError("current plateau requires a curve and at least three whole-chain deletions")
    if not np.isfinite(relative_budget) or relative_budget <= 0 or not np.isfinite(min_snr) or min_snr <= 0:
        raise ValueError("positive finite current precision budget and SNR threshold required")
    indices = _window(times, window)
    curves = np.vstack((central, loo))
    result = {
        "status": "UNRESOLVED_CURRENT_PLATEAU", "value": None, "se": None,
        "window": list(window), "relative_budget": float(relative_budget),
        "subwindows": {}, "comparisons": {}, "failed_checks": [],
    }
    failed = result["failed_checks"]
    if window[0] < times[0] - 1e-12 or window[1] > times[-1] + 1e-12:
        failed.append("window_outside_measured_grid")

    def slopes(name, selected):
        x = times[selected]
        values = curves[:, selected]
        info = {"window": [float(x[0]), float(x[-1])], "n_lags": len(x)}
        result["subwindows"][name] = info
        if (not np.isfinite(values).all() or np.any(values.real <= 0)
                or np.any(np.abs(values.imag) > 1e-10 * np.maximum(1.0, np.abs(values.real)))):
            failed.append(name + "_signal")
            return None
        values = values.real
        snr = signal_to_noise_gate(x, values[0], values[1:], info["window"], min_snr=min_snr)
        snr["snr"] = [value if np.isfinite(value) else None for value in snr["snr"]]
        info["snr"] = snr
        if snr["status"] != "CONDITIONAL_PASS":
            failed.append(name + "_snr")
        centered_t = x - x.mean()
        estimates = -np.log(values) @ centered_t / (centered_t @ centered_t)
        if np.any(estimates <= 0) or not np.isfinite(estimates).all():
            failed.append(name + "_nondecaying")
            return None
        info.update(value=float(estimates[0]), se=float(jackknife(estimates[1:])[1]))
        return estimates

    full = slopes("full", indices)
    result["snr"] = result["subwindows"]["full"].get("snr", {"status": "UNRESOLVED_SIGNAL"})
    if full is None:
        return result
    result["value"] = float(full[0])
    result["se"] = result["subwindows"]["full"]["se"]
    budget = relative_budget * float(full[0])
    result["budget"] = budget
    if 2.0 * result["se"] > budget:
        failed.append("full_precision")
    half = len(indices) // 2
    if half < 3:
        failed.append("fewer_than_six_in_window")
        return result

    def compare(name, left, right):
        if left is None or right is None:
            return
        delta = right - left
        diff = float(delta[0])
        error = float(jackknife(delta[1:])[1])
        bound = abs(diff) + 2.0 * error
        # Analytically identical slopes can differ by roundoff under resampling.
        floor = 128.0 * np.finfo(float).eps * max(abs(left[0]), abs(right[0]))
        consistent = abs(diff) <= 2.5 * error + floor
        result["comparisons"][name] = {
            "difference": diff, "se": error, "bound": bound, "budget": budget,
            "statistically_consistent": bool(consistent), "within_precision_budget": bool(bound <= budget),
        }
        if not consistent or bound > budget:
            failed.append(name)

    early = slopes("early", indices[:half])
    late = slopes("late", indices[-half:])
    compare("late_minus_early", early, late)
    following = np.arange(indices[-1] + 1, min(len(times), indices[-1] + 1 + half))
    result["n_following_lags"] = int(len(following))
    if len(following) >= 3:
        compare("following_minus_full", full, slopes("following", following))
    else:
        failed.append("fewer_than_three_following_lags")
    if not failed:
        result["status"] = "CONDITIONAL_PASS"
    return result


def heldout_gevp(t, train, validation, *, train_ids, validation_ids, t0, td, fit_window, metric_rcond=1e-8):
    """Train on one ensemble; fit a fixed vector on a disjoint ensemble.

    Caller supplies chain IDs for each group. Disjoint IDs are necessary but
    cannot establish independently seeded or otherwise independent chains.
    """
    train_ids=tuple(train_ids);validation_ids=tuple(validation_ids)
    if (not train_ids or not validation_ids or len(set(train_ids))!=len(train_ids)
            or len(set(validation_ids))!=len(validation_ids) or set(train_ids)&set(validation_ids)):
        raise ValueError('train and validation chain IDs must be nonempty and disjoint')
    t=np.asarray(t,float);a=np.asarray(train,complex);b=np.asarray(validation,complex)
    if a.shape!=b.shape or a.ndim!=3 or a.shape[0]!=len(t) or a.shape[1]!=a.shape[2]:raise ValueError('expected equal (time,operator,operator) matrices')
    i0=np.flatnonzero(np.isclose(t,t0,rtol=0,atol=1e-12));id_=np.flatnonzero(np.isclose(t,td,rtol=0,atol=1e-12))
    if len(i0)!=1 or len(id_)!=1 or td<=t0 or fit_window[0]<=td:raise ValueError('training and fit must have ordered physical times')
    m=(a[i0[0]]+a[i0[0]].conj().T)/2;w,u=np.linalg.eigh(m)
    if w[-1]<=0:return Estimate(None,None,'UNRESOLVED_METRIC',{})
    keep=w>metric_rcond*w[-1]
    if not keep.any():return Estimate(None,None,'UNRESOLVED_METRIC',{})
    x=u[:,keep]/np.sqrt(w[keep]);h=x.conj().T@((a[id_[0]]+a[id_[0]].conj().T)/2)@x
    lam,q=eigh(h);v=x@q[:,-1]
    curve=np.einsum('i,tij,j->t',v.conj(),b,v)
    fit=fit_connected(t,curve,fit_window)
    return Estimate(fit.value,None,fit.status,{**fit.diagnostics,'train_t0':float(t0),'train_td':float(td),'rank':int(keep.sum()),'eigenvalue':float(lam[-1]),'vector_real':v.real.tolist(),'vector_imag':v.imag.tolist(),'train_ids':train_ids,'validation_ids':validation_ids,'validation':'disjoint_ids_independence_not_certified'})


def heldout_gevp_ensemble(t,train_chains,validation_chains,*,train_ids,validation_ids,t0,td,fit_window,metric_rcond=1e-8):
    """Retrain GEVP in every independent training/validation group LOO.

    Equal-weight chain matrices only. Separately stratified delete-one
    contributions preserve the independent-group variance decomposition.
    This is still conditional on the fixed physical window and group split.
    """
    a=np.asarray(train_chains,complex);b=np.asarray(validation_chains,complex)
    ti=tuple(train_ids);vi=tuple(validation_ids)
    if a.ndim!=4 or b.ndim!=4 or len(a)!=len(ti) or len(b)!=len(vi) or len(a)<3 or len(b)<3 or a.shape[1:]!=b.shape[1:]:
        raise ValueError('need at least three matrix-valued independent chains in each group')
    def fit(x,y,xi,yi):
        return heldout_gevp(t,x.mean(axis=0),y.mean(axis=0),train_ids=xi,validation_ids=yi,
                            t0=t0,td=td,fit_window=fit_window,metric_rcond=metric_rcond)
    central=fit(a,b,ti,vi)
    if central.value is None:return central
    reps=[]
    for idx in range(len(a)):
        result=fit(np.delete(a,idx,axis=0),b,ti[:idx]+ti[idx+1:],vi)
        if result.value is None or result.diagnostics.get('rank')!=central.diagnostics.get('rank'):
            return Estimate(None,None,'UNRESOLVED_TRAIN_JACKKNIFE',{'failed_chain':ti[idx]})
        reps.append(result.value)
    train_reps=np.asarray(reps);reps=[]
    for idx in range(len(b)):
        result=fit(a,np.delete(b,idx,axis=0),ti,vi[:idx]+vi[idx+1:])
        if result.value is None:return Estimate(None,None,'UNRESOLVED_VALIDATION_JACKKNIFE',{'failed_chain':vi[idx]})
        reps.append(result.value)
    val_reps=np.asarray(reps)
    variance=((len(a)-1)/len(a)*np.sum((train_reps-train_reps.mean())**2)
              +(len(b)-1)/len(b)*np.sum((val_reps-val_reps.mean())**2))
    return Estimate(central.value,float(np.sqrt(variance)),'CONDITIONAL',
                    {**central.diagnostics,'jackknife':'whole_chain_stratified_retrained',
                     'train_loo':train_reps.tolist(),'validation_loo':val_reps.tolist()})


def descendant_gls(spacings, covariance, levels=(1,2,1,1), *, min_p=0.01):
    y=np.asarray(spacings,float);c=np.asarray(covariance,float);h=np.asarray(levels,float)
    if y.shape!=h.shape or c.shape!=(len(y),len(y)) or not np.isfinite(y).all() or not np.isfinite(c).all():raise ValueError('invalid GLS inputs')
    eig=np.linalg.eigvalsh((c+c.T)/2)
    if eig[0]<=0:return Estimate(None,None,'UNRESOLVED_COVARIANCE',{'eigenvalues':eig.tolist()})
    inv=np.linalg.inv(c);den=float(h@inv@h)
    if den<=0:return Estimate(None,None,'UNRESOLVED_COVARIANCE',{})
    weights=inv@h/den;value=float(weights@y);r=y-h*value;ch=float(r@inv@r);dof=len(y)-1;p=float(chi2.sf(ch,dof))
    ok=p>=min_p and value>0
    return Estimate(value if ok else None,float(1/np.sqrt(den)) if ok else None,
                    'CONDITIONAL_PASS' if ok else 'UNRESOLVED_DESCENDANT_GLS',
                    {'chi2':ch,'dof':dof,'p':p,'weights':weights.tolist(),'raw_alpha':value})


def paired_drift(block2,block3,weights):
    """Fixed public weights, paired independent chains; no blockwise reweighting."""
    a=np.asarray(block2,float);b=np.asarray(block3,float);w=np.asarray(weights,float)
    if a.shape!=b.shape or a.ndim!=2 or a.shape[1]!=len(w) or len(a)<3 or not np.isfinite(a).all() or not np.isfinite(b).all() or not np.isfinite(w).all():raise ValueError('invalid paired arrays')
    d=(b-a)@w;loo=(d.sum()-d)/(len(d)-1);_,se=jackknife(loo)
    return Estimate(float(d.mean()),float(se),'CONDITIONAL',{'chains':len(d),'weights':w.tolist()})


def convergence_gate(*,dt_pass,theta_pass,plateau_pass,drift_pass,certificate_pass):
    flags={'dt':dt_pass,'theta':theta_pass,'plateau':plateau_pass,'drift':drift_pass,'certificate':certificate_pass}
    return {'status':'RESOLVED' if all(v is True for v in flags.values()) else 'UNRESOLVED',
            'checks':flags,'failed_or_missing':[k for k,v in flags.items() if v is not True]}


def compare_control(coarse,fine,se_coarse,se_fine,*,budget,covariance=0.,z=2.):
    """Conservative finite-difference control using a predeclared error budget.

    Statistical covariance is zero only for independent runs. Passing the
    finite pair is not proof of asymptotic dt or Theta convergence.
    """
    a=np.asarray([coarse,fine,se_coarse,se_fine,budget,covariance,z],float)
    if not np.isfinite(a).all() or min(se_coarse,se_fine)<0 or budget<=0 or z<=0:raise ValueError('invalid control comparison')
    variance=se_coarse**2+se_fine**2-2*covariance
    if variance < -1e-14*max(se_coarse**2+se_fine**2,1e-300):raise ValueError('invalid covariance')
    se=np.sqrt(max(variance,0.));difference=float(fine-coarse)
    bound=abs(difference)+z*se
    return {'status':'CONDITIONAL_PASS' if bound<=budget else 'UNRESOLVED',
            'difference':difference,'se_difference':float(se),'bound':float(bound),
            'budget':float(budget),'caveat':'finite_pair_not_asymptotic_proof'}
