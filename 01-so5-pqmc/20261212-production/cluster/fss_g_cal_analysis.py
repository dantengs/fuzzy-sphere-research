"""Blind equal-time finite-size scaling, with whole independent chain bootstrap.

The length is sqrt(N); normalized S0 scales as N**(-Delta_phi). No ED value
enters these estimators. Truncated angular reconstruction is a diagnostic,
not a claim that omitted multipoles are negligible.
"""
from __future__ import annotations
import math
import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_distribution
from numpy.polynomial import legendre as leg

SOURCES = {
    "whole_chain_crossings": "https://arxiv.org/html/2611.37075v1#A1.SS9",
    "so5_phase_scaling": "https://arxiv.org/html/2605.03700v2",
    "conformal_correlations": "https://arxiv.org/html/2602.11255v1",
    "sphere_scaling": "https://arxiv.org/html/2310.19880v2",
}
KEYS = ("s_para", "s_perp", "s_curr", "m2", "m5_pow4")


def result_config(result):
    cfg=result.get("provenance",{}).get("task") or result.get("cfg") or result
    n=cfg.get("n",cfg.get("N"));g=cfg.get("g")
    if isinstance(n,bool) or not isinstance(n,(int,np.integer)) or n<2:
        raise ValueError("N must be an integer >=2")
    if isinstance(g,bool) or g is None or not math.isfinite(float(g)) or not 0<float(g)<=4:
        raise ValueError("g must be finite in (0,4]")
    return int(n),float(g)


def chain_data(result):
    d = result.get("fss_chain_means")
    if not isinstance(d, dict):
        raise ValueError("missing opt-in fss_chain_means; aggregate errors cannot recover covariance")
    out = {k: np.asarray(d[k], dtype=float) for k in KEYS}
    out["weights"] = np.asarray(d["weights"], dtype=float)
    c = len(out["weights"])
    exact = "exact_dyadic" in d or ("weight_xf" in d and "wy_xf" in d)
    if c < 2 or out["weights"].shape != (c,) or (not exact and np.any(out["weights"] <= 0)):
        raise ValueError("need >=2 whole chains with positive weights")
    for k in KEYS:
        if out[k].shape[0] != c or not np.isfinite(out[k]).all():
            raise ValueError("invalid chain observable " + k)
    if out["s_para"].shape != out["s_perp"].shape or out["s_curr"].shape != out["s_perp"].shape or out["s_perp"].ndim != 2 or out["s_perp"].shape[1] < 2:
        raise ValueError("spectra require common [chain,l] shape and lmax>=1")
    for k in ("m2", "m5_pow4"):
        if out[k].shape != (c,):
            raise ValueError("moments require [chain] shape")
    if not np.allclose(out["m2"],out["s_para"][:,0],rtol=2e-12,atol=1e-15):
        raise ValueError("m2 must equal the longitudinal l=0 structure factor")
    if not exact and not np.isfinite(out["weights"]).all():
        raise ValueError("nonfinite weights")
    if exact:
        from so5_sphere_qmc._xfloat import _chain_terms, xf_signed_pairs
        width=out["s_perp"].shape[1]
        def decode(key,low,shape):
            hi=xf_signed_pairs(d[key],shape,key)
            lo=xf_signed_pairs(d[low],shape,low) if low in d else None
            return _chain_terms(*hi,lo)
        if "exact_dyadic" in d:
            raw=d["exact_dyadic"]
            wi=np.array([int(v) for v in raw["weight_terms"]],dtype=object)
            yi=np.array([[int(v) for v in row] for row in raw["wy_terms"]],dtype=object)
            we,ye=raw["weight_exponent"],raw["wy_exponent"]
            if type(we) is not int or type(ye) is not int or wi.shape!=(c,) or yi.shape!=(c,3*width+1):
                raise ValueError("invalid authoritative exact_dyadic arrays")
        else:
            wi,we=decode("weight_xf","weight_lo",(c,))
            yi,ye=decode("wy_xf","wy_lo",(c,3*width+1))
        if np.any(wi<=0): raise ValueError("exact weights must be positive")
        out["exact"]=(wi,we,yi,ye,width)
    return out


def weighted_means(d, indices=None):
    """One index vector selects ALL numerators and denominators together."""
    ix = np.arange(len(d["weights"])) if indices is None else np.asarray(indices)
    if "exact" in d:
        from so5_sphere_qmc._xfloat import xf_from_dyadic,xf_div,xf_to_float
        wi,we,yi,ye,width=d["exact"]
        denominator=xf_from_dyadic(sum(wi[ix]),we)
        means=np.array([xf_to_float(xf_div(xf_from_dyadic(sum(col),ye),denominator)) for col in yi[ix].T])
        return {"s_para":means[:width],"s_perp":means[width:2*width],"s_curr":means[2*width:3*width],"m2":means[0],"m5_pow4":means[-1]}
    w = d["weights"][ix]
    return {k: np.tensordot(w, d[k][ix], axes=1)/w.sum() for k in KEYS}


def observables(means, n):
    if n<2: raise ValueError("FSS requires N>=2")
    p, t, j = (means[k] for k in KEYS[:3])
    iso = (p+4*t)/5
    def ratio(a,b):
        return float(a/b) if np.isfinite(a+b) and abs(b)>1e-300 else np.nan
    o = {"S0":float(t[0]), "R_perp":1-ratio(t[1],t[0]),
         "R_iso":1-ratio(iso[1],iso[0]),
         "R_tilde":1-(n+1)/(n-1)*ratio(t[1],t[0]),
         "Binder":ratio(means["m5_pow4"], means["m2"]**2),
         "rel_anisotropy":ratio(p[0]-t[0], iso[0])}
    o["U4_single"]=1-o["Binder"]/3
    coeff = (2*np.arange(len(t))+1)*t
    for label, gamma in (("pi2",np.pi/2),("2pi3",2*np.pi/3)):
        o["lambda_"+label] = ratio(leg.legval(-1,coeff),leg.legval(np.cos(gamma),coeff))
    jc = (2*np.arange(len(j))+1)*j
    jc[0] = 0
    theta = 7*np.pi/9
    cj = leg.legval(np.cos(theta),jc)
    derivative = -np.sin(theta)*leg.legval(np.cos(theta),leg.legder(jc))
    o["CJ"]=float(cj)
    o["DeltaJ"] = -np.tan(theta/2)*ratio(derivative,cj) if cj<0 else np.nan
    return o


def projection_gate(value, error=None, threshold=.01, max_snr=None):
    valid = math.isfinite(value) and abs(value)<threshold
    if max_snr is not None:
        valid = valid and error is not None and math.isfinite(error) and error>0 and abs(value)/error<max_snr
    return bool(valid)


def roots_in_window(x,y):
    x,y=np.asarray(x),np.asarray(y)
    found=[]
    for i in range(len(x)-1):
        if y[i] == 0:
            found.append(float(x[i]))
        elif y[i]*y[i+1]<0:
            found.append(float(x[i]-y[i]*(x[i+1]-x[i])/(y[i+1]-y[i])))
    if len(y) and y[-1] == 0:
        found.append(float(x[-1]))
    return sorted(set(found))


def _valid_point(point,key):
    try:
        error=point.get("errors",{}).get(key,1.)
        return bool(not point.get("invalid_grid_slot",False) and math.isfinite(point.get(key,np.nan)) and math.isfinite(error) and error>0)
    except (TypeError,ValueError):
        return False


def contiguous_segments(points,key):
    """Retain invalid grid slots as barriers, including projection exclusions."""
    segments=[];current=[];invalid=[]
    for p in sorted(points,key=lambda p:p["g"]):
        valid=_valid_point(p,key)
        if valid:current.append(p)
        else:
            invalid.append(p["g"])
            if current:segments.append(current);current=[]
    if current:segments.append(current)
    return segments,invalid


def rg_drift(points):
    """Fit ln S0 vs ln N above each Nmin, then Delta_eff vs 1/Nmin."""
    table=[]
    for g in sorted({p["g"] for p in points}):
        rows=sorted((p for p in points if p["g"]==g and p.get("S0",np.nan)>0),key=lambda p:p["n"])
        slides=[]
        for i in range(len(rows)-2):
            subset=rows[i:]
            delta=-np.polyfit(np.log([p["n"] for p in subset]),np.log([p["S0"] for p in subset]),1)[0]
            slides.append({"nmin":subset[0]["n"],"DeltaPhi":float(delta)})
        if len(slides)>=3:
            slope, intercept=np.polyfit([1/p["nmin"] for p in slides],[p["DeltaPhi"] for p in slides],1)
            table.append({"g":g,"drift":float(slope),"DeltaPhi":float(intercept),"sliding":slides})
        else:
            table.append({"g":g,"drift":np.nan,"DeltaPhi":np.nan,"sliding":slides,"status":"insufficient_sizes"})
    roots=roots_in_window([r["g"] for r in table],[r["drift"] for r in table])
    if len(roots)!=1:
        return {"status":"insufficient_or_nonunique_zero", "roots":roots,"table":table}
    gc=roots[0]
    return {"status":"ok","gc":gc,"DeltaPhi":float(np.interp(gc,[r["g"] for r in table],[r["DeltaPhi"] for r in table])),"table":table}


def _fit_quality(chi2, dof, min_pvalue, max_reduced_chi2):
    reduced = float(chi2/dof) if dof > 0 else np.inf
    pvalue = float(chi2_distribution.sf(chi2, dof)) if dof > 0 else 0.
    return {"chi2":float(chi2), "dof":int(dof), "reduced_chi2":reduced,
            "pvalue":pvalue, "goodness_accepted":bool(dof > 0 and pvalue >= min_pvalue and reduced <= max_reduced_chi2)}


def _crossing_existence(row, valid, requested, threshold):
    probability = valid/requested if requested else None
    row.update(existence_probability=probability, existence_threshold=threshold,
               existence_draws={"valid":valid,"requested":requested},
               existence_status=("UNTESTED" if not requested else
                                 "GO" if row.get("status")=="ok" and probability>=threshold else "NO_GO"))


def crossing_analysis(points,key,*,window_points=5,min_pvalue=.01,max_reduced_chi2=2.,
                      bootstrap=0,seed=20261205,existence_threshold=.90,reference=None):
    """Quadratics in fixed local grid windows, never across an invalid slot.

    A window is chosen by grid position before fitting (nearest window_points
    samples to each cell midpoint). Roots must lie in that cell and both fits
    must pass goodness tests. Optional direct bootstrap is Gaussian/pointwise;
    analyze_calibration instead supplies its joint whole-chain draws externally.
    """
    if type(window_points) is not int or window_points<4:raise ValueError("window_points must be >=4")
    if type(bootstrap) is not int or bootstrap<0:raise ValueError("bootstrap must be a nonnegative integer")
    if not 0<existence_threshold<=1:raise ValueError("existence_threshold must be in (0,1]")
    if not 0<=min_pvalue<=1 or max_reduced_chi2<=0:raise ValueError("invalid goodness thresholds")
    sizes=sorted({p["n"] for p in points}); grid=sorted({p["g"] for p in points})
    segments_by_size={};grid_status={}
    for n in sizes:
        indexed={p["g"]:p for p in points if p["n"]==n}
        rows=[indexed.get(g,{"n":n,"g":g}) for g in grid]
        segments,invalid=contiguous_segments(rows,key)
        segments_by_size[n]=segments
        grid_status[str(n)]={"invalid_g":invalid,"valid_segments":[[r[0]["g"],r[-1]["g"]] for r in segments]}
    output=[]
    for n1,n2 in zip(sizes,sizes[1:]):
        candidates=[]; diagnostics=[]
        reference_pair=next((r for r in (reference or {}).get("pairs",[]) if r["sizes"]==[n1,n2]),None)
        frozen_windows=reference_pair.get("local_fit",{}).get("windows") if reference_pair else None
        for seg1 in segments_by_size[n1]:
            for seg2 in segments_by_size[n2]:
                lo=max(seg1[0]["g"],seg2[0]["g"]);hi=min(seg1[-1]["g"],seg2[-1]["g"])
                if frozen_windows is not None:
                    lo=max(lo,max(w[0] for w in frozen_windows));hi=min(hi,min(w[1] for w in frozen_windows))
                cells=[g for g in grid if lo<=g<=hi]
                if len(seg1)<window_points or len(seg2)<window_points:continue
                for left,right in zip(cells,cells[1:]):
                    midpoint=(left+right)/2;scale=right-left; fits=[];qualities=[];windows=[]
                    for segment_index,seg in enumerate((seg1,seg2)):
                        if frozen_windows is None:
                            rows=sorted(sorted(seg,key=lambda p:(abs(p["g"]-midpoint),p["g"]))[:window_points],key=lambda p:p["g"])
                        else:
                            bounds=frozen_windows[segment_index]
                            rows=[p for p in seg if bounds[0]<=p["g"]<=bounds[1]]
                            if len(rows)!=window_points:break
                        x=(np.array([p["g"] for p in rows])-midpoint)/scale
                        y=np.array([p[key] for p in rows]);err=np.array([p.get("errors",{}).get(key,1.) for p in rows])
                        a=np.polynomial.polynomial.polyvander(x,2)/err[:,None]
                        coef=np.linalg.lstsq(a,y/err,rcond=None)[0]
                        quality=_fit_quality(np.sum((a@coef-y/err)**2),len(rows)-3,min_pvalue,max_reduced_chi2)
                        fits.append(coef);qualities.append(quality);windows.append([rows[0]["g"],rows[-1]["g"]])
                    if len(fits)!=2:continue
                    diag={"cell":[left,right],"windows":windows,"fits":qualities}
                    if frozen_windows is not None and windows!=frozen_windows:continue
                    diagnostics.append(diag)
                    if not all(q["goodness_accepted"] for q in qualities):continue
                    difference=fits[0]-fits[1]
                    if np.max(np.abs(difference))<1e-12:continue
                    for root in np.polynomial.polynomial.polyroots(difference):
                        if abs(root.imag)>1e-8:continue
                        z=float(root.real);gc=midpoint+scale*z
                        if left-1e-12<=gc<=right+1e-12 and lo<gc<hi:
                            s1=(fits[0][1]+2*fits[0][2]*z)/scale;s2=(fits[1][1]+2*fits[1][2]*z)/scale
                            candidate={"gc":float(gc),"local_fit":diag}
                            if s1*s2>0 and abs(s1)>1e-10:candidate["invnu"]=float(2*np.log(s2/s1)/np.log(n2/n1))
                            if not any(abs(c["gc"]-gc)<1e-10 for c in candidates):candidates.append(candidate)
        candidates.sort(key=lambda c:c["gc"])
        row={"sizes":[n1,n2],"roots":[c["gc"] for c in candidates],"status":"nonunique_or_missing_crossing",
             "local_windows":diagnostics}
        if len(candidates)==1:row.update(status="ok",**candidates[0])
        _crossing_existence(row,0,0,existence_threshold);output.append(row)
    good=[r for r in output if r["status"]=="ok"]
    result={"status":"ok" if good else "insufficient_or_no_crossing", "pairs":output,"grid_segments":grid_status,
            "gc":float(np.median([r["gc"] for r in good])) if good else None,
            "windows_frozen_from_reference":reference is not None,"window_points":window_points,"min_pvalue":min_pvalue,"max_reduced_chi2":max_reduced_chi2,
            "existence_status":"UNTESTED","bootstrap_policy":"none"}
    if bootstrap:
        rng=np.random.default_rng(seed);counts={tuple(r["sizes"]):0 for r in output}
        for _ in range(bootstrap):
            draw=[{**p,key:rng.normal(p[key],p.get("errors",{}).get(key,1.))} if
                  _valid_point(p,key) else p for p in points]
            fitted=crossing_analysis(draw,key,window_points=window_points,min_pvalue=0.,max_reduced_chi2=np.inf,existence_threshold=existence_threshold,reference=result)
            for pair in fitted["pairs"]:
                if pair["status"]=="ok":counts[tuple(pair["sizes"])]+=1
        for row in output:_crossing_existence(row,counts[tuple(row["sizes"])],bootstrap,existence_threshold)
        result["existence_status"]="GO" if any(r["existence_status"]=="GO" for r in output) else "NO_GO"
        result["bootstrap_policy"]="independent Gaussian point errors; not whole-chain covariance"
    return result


def attach_crossing_bootstrap(central,draw_reports,requested,threshold=.90):
    """Attach paired whole-chain crossing draws in place; never resample again.

    Each draw report must have the crossing_analysis schema. Compute draws with
    reference=central and no goodness re-rejection; central windows/gates stay fixed.
    Missing/failed/nonunique draws remain in the requested denominator.
    """
    if type(requested) is not int or requested<1:raise ValueError("requested must be positive")
    if len(draw_reports)>requested:raise ValueError("too many draw reports")
    if not 0<threshold<=1:raise ValueError("threshold must be in (0,1]")
    for row in central.get("pairs",[]):
        values={"gc":[],"invnu":[]}
        for report in draw_reports:
            match=next((p for p in report.get("pairs",[]) if p["sizes"]==row["sizes"]),None)
            if match is None or match.get("status")!="ok":continue
            for key in values:
                if match.get(key) is not None and np.isfinite(match[key]):values[key].append(match[key])
        row["bootstrap"]={key:{"valid":len(v),"requested":requested,
                                "se":float(np.std(v,ddof=1)) if len(v)>=max(2,requested//2) else None,
                                "ci95":np.percentile(v,[2.5,97.5]).tolist() if len(v)>=max(2,requested//2) else None}
                          for key,v in values.items()}
        _crossing_existence(row,len(values["gc"]),requested,threshold)
    central["existence_status"]="GO" if any(r["existence_status"]=="GO" for r in central.get("pairs",[])) else "NO_GO"
    central["bootstrap_policy"]="paired whole-chain draws; central windows and goodness eligibility fixed; no nested bootstrap"
    return central


def collapse_fit(points,key,initial=None,smoothing=1e-3,*,min_pvalue=.01,max_reduced_chi2=2.):
    """Variable-projection weighted cubic smoothing spline (curvature penalty).

    Six B-spline coefficients share a global scaling curve. A fixed, weak
    second-difference penalty regularizes curvature. Nmin/g-window variation
    is reported separately, not absorbed into a fitted statistical error.
    """
    if not 0<=min_pvalue<=1 or max_reduced_chi2<=0 or smoothing<0:raise ValueError("invalid fit thresholds")
    rows=[p for p in points if _valid_point(p,key)]
    if len(rows)<12 or len({p["n"] for p in rows})<3 or len({p["g"] for p in rows})<4:
        return {"status":"insufficient_data"}
    n=np.array([p["n"] for p in rows]); g=np.array([p["g"] for p in rows]); y=np.array([p[key] for p in rows])
    err=np.array([p.get("errors",{}).get(key,1.) for p in rows]); err=np.maximum(err,1e-10)
    if np.ptp(y)<max(1e-10, np.median(err)*.2): return {"status":"degenerate_flat_observable"}
    lo,hi=float(g.min()),float(g.max())
    knots=np.r_[[0.]*4,[1/3,2/3],[1.]*4]
    penalty=np.diff(np.eye(6),2,axis=0)
    def solve(z, detail=False):
        gc,invnu=z; x=(g-gc)*n**(invnu/2)
        xx=(x-x.min())/(x.max()-x.min())
        design=BSpline.design_matrix(xx,knots,3).toarray()
        a=design/err[:,None]; b=y/err
        a1=np.vstack([a,np.sqrt(smoothing)*penalty]); b1=np.r_[b,np.zeros(4)]
        coef=np.linalg.lstsq(a1,b1,rcond=None)[0]
        loss=float(np.sum((a@coef-b)**2)+smoothing*np.sum((penalty@coef)**2))
        return (loss,coef,design) if detail else loss
    starts=[initial] if initial is not None else [(lo+(hi-lo)*f,v) for f in (.3,.5,.7) for v in (.7,1.5)]
    # Normalize gc to its scan span and objective to sample count. This avoids
    # false line-search failures for very small statistical errors across SciPy versions.
    def objective(z):return solve([lo+(hi-lo)*z[0],z[1]])/len(rows)
    bounds=[(0.,1.),(.05,4.)]
    fits=[minimize(objective,[(start[0]-lo)/(hi-lo),start[1]],method="L-BFGS-B",bounds=bounds,
                   options={"maxiter":250,"ftol":1e-12,"gtol":1e-7}) for start in starts]
    fit=min(fits,key=lambda r:r.fun)
    if not fit.success:
        retry=minimize(objective,fit.x,method="Powell",bounds=bounds,options={"maxiter":250,"ftol":1e-11,"xtol":1e-9})
        if retry.success and retry.fun<=fit.fun+1e-7:fit=retry
    fit.x=np.array([lo+(hi-lo)*fit.x[0],fit.x[1]])
    gc,v=fit.x
    if not fit.success or min(gc-lo,hi-gc)<1e-5*(hi-lo) or min(v-.05,4-v)<1e-5:
        return {"status":"failed_or_boundary_fit","candidate_gc":float(gc),"candidate_invnu":float(v)}
    support=[]
    common_grid=sorted({p["g"] for p in points})
    for size in sorted({p["n"] for p in points}):
        indexed={p["g"]:p for p in points if p["n"]==size}
        segments,_=contiguous_segments([indexed.get(g,{"n":size,"g":g}) for g in common_grid],key)
        if any(len(segment)>=3 and segment[0]["g"]<=gc<=segment[-1]["g"] for segment in segments):support.append(size)
    if len(support)<2:
        return {"status":"gc_in_excluded_gap","candidate_gc":float(gc),"candidate_invnu":float(v),"support_sizes":support}
    loss,coef,design=solve(fit.x,True)
    # Check identifiability after removing the spline nuisance parameters.
    h=np.array([(hi-lo)*1e-4,1e-4]); deriv=[]
    for k in range(2):
        z1=fit.x.copy();z2=fit.x.copy();z1[k]+=h[k];z2[k]-=h[k]
        deriv.append(((solve(z1,True)[2]@coef)-(solve(z2,True)[2]@coef))/(2*h[k])/err)
    a=design/err[:,None]; jac=np.array(deriv).T; jac-=a@np.linalg.lstsq(a,jac,rcond=None)[0]
    sv=np.linalg.svd(jac,compute_uv=False)
    if sv[-1]<1e-6 or sv[0]/sv[-1]>1e8:
        return {"status":"degenerate_parameters","candidate_gc":float(gc),"candidate_invnu":float(v),
                "parameter_singular_values":sv.tolist()}
    parameter_errors=np.sqrt(np.diag(np.linalg.inv(jac.T@jac)))
    if parameter_errors[0]>hi-lo or parameter_errors[1]>3.95:
        return {"status":"degenerate_parameters","candidate_gc":float(gc),"candidate_invnu":float(v),
                "profile_parameter_errors":parameter_errors.tolist(),"reason":"uncertainty_exceeds_parameter_domain"}
    quality=_fit_quality(np.sum(((design@coef-y)/err)**2),len(rows)-8,min_pvalue,max_reduced_chi2)
    result={"status":"ok","gc":float(gc),"invnu":float(v),"DeltaS":float(3-v),
            "chi2_penalized":loss,**quality,"smoothing":smoothing,"spline_coefficients":coef.tolist(),
            "min_pvalue":min_pvalue,"max_reduced_chi2":max_reduced_chi2,
            "profile_parameter_errors":parameter_errors.tolist()}
    if not quality["goodness_accepted"]:
        result.update(status="rejected_goodness",candidate_gc=result.pop("gc"),candidate_invnu=result.pop("invnu"))
        result.pop("DeltaS")
    return result


def current_diagnostic(points):
    output=[]
    for n in sorted({p["n"] for p in points}):
        rows=sorted((p for p in points if p["n"]==n),key=lambda p:p["g"])
        values=[p.get("DeltaJ",np.nan)-2 if p.get("CJ",0)<0 else np.nan for p in rows]
        roots=roots_in_window([p["g"] for p in rows],values)
        output.append({"n":n,"roots":roots,"invalid_g":[p["g"] for p,v in zip(rows,values) if not np.isfinite(v)],"status":"ok" if len(roots)==1 else "nonunique_or_missing"})
    valid=[r["roots"][0] for r in output if r["status"]=="ok"]
    return {"status":"ok" if len(valid)>=2 else "insufficient_unique_size_roots",
            "gc":float(np.median(valid)) if len(valid)>=2 else None,
            "cross_size_root_spread":float(np.ptp(valid)) if len(valid)>=2 else None,
            "sizes":output,"criterion":"DeltaJ=2 with negative CJ and unique in-window root for each N; >=2 sizes for gc diagnostic",
            "warning":"check spectrum completeness and finite-size stability before interpreting dimension two"}


def _estimates(points,initial=None,collapse_n_min=None,bootstrap_draw=False):
    fit_options={"min_pvalue":0.,"max_reduced_chi2":np.inf} if bootstrap_draw else {}
    methods={"rg_zero_drift":rg_drift(points)}
    collapse_points=[p for p in points if collapse_n_min is None or p["n"]>=collapse_n_min]
    for key in ("R_perp","R_iso","R_tilde","lambda_pi2","lambda_2pi3","Binder"):
        start=None
        if initial and initial.get(key,{}).get("status")=="ok": start=[initial[key]["gc"],initial[key]["invnu"]]
        methods[key]=collapse_fit(collapse_points,key,initial=start,**fit_options)
        methods[key]["crossings"]=crossing_analysis(collapse_points,key,reference=initial.get(key,{}).get("crossings") if bootstrap_draw and initial else None,**fit_options)
        methods[key]["size_cut"]=collapse_n_min
    methods["R_tilde"]["role"]="diagnostic_only: finite-size LLL correction; excluded from consensus"
    methods["current"]=current_diagnostic(points)
    delta=methods["rg_zero_drift"].get("DeltaPhi")
    if delta is not None:
        rescaled=[{**p,"S0_rescaled":p.get("S0",np.nan)*p["n"]**delta,
                   "errors":{**p.get("errors",{}),"S0_rescaled":p.get("errors",{}).get("S0",1.)*p["n"]**delta}} for p in collapse_points]
        start=None
        if initial and initial.get("S0_rescaled",{}).get("status")=="ok": start=[initial["S0_rescaled"]["gc"],initial["S0_rescaled"]["invnu"]]
        methods["S0_rescaled"]=collapse_fit(rescaled,"S0_rescaled",initial=start,**fit_options)
        methods["S0_rescaled"]["crossings"]=crossing_analysis(rescaled,"S0_rescaled",reference=initial.get("S0_rescaled",{}).get("crossings") if bootstrap_draw and initial else None,**fit_options)
        methods["S0_rescaled"]["DeltaPhi_used"]=delta
    else:methods["S0_rescaled"]={"status":"missing_DeltaPhi"}
    return methods


def _clean(obj):
    if isinstance(obj,dict): return {k:_clean(v) for k,v in obj.items()}
    if isinstance(obj,(tuple,list)): return [_clean(v) for v in obj]
    if isinstance(obj,(float,np.floating)): return float(obj) if np.isfinite(obj) else None
    if isinstance(obj,np.integer): return int(obj)
    return obj


def analyze_calibration(results,*,bootstrap=200,seed=20261205,anisotropy_threshold=.01,max_anisotropy_snr=None,windows=None,bracket_grid_floor=None,collapse_n_min: int | None=None):
    if type(bootstrap) is not int or bootstrap<2: raise ValueError("bootstrap must be an integer >=2")
    if not math.isfinite(anisotropy_threshold) or anisotropy_threshold<=0:raise ValueError("anisotropy threshold must be finite and positive")
    if max_anisotropy_snr is not None and (not math.isfinite(max_anisotropy_snr) or max_anisotropy_snr<=0):raise ValueError("max anisotropy SNR must be finite and positive")
    if bracket_grid_floor is not None and (not math.isfinite(bracket_grid_floor) or bracket_grid_floor<=0):raise ValueError("bracket grid floor must be finite and positive")
    if collapse_n_min is not None and (type(collapse_n_min) is not int or collapse_n_min<2):
        raise ValueError("collapse_n_min must be an integer >=2 or None")
    rng=np.random.default_rng(seed); points=[]; draws=[]; excluded=[]; seen=set()
    for result in results:
        n,g=result_config(result)
        if (n,g) in seen: raise ValueError("multiple meshes/projections at one (N,g): analyze separately")
        seen.add((n,g))
        try:
            d=chain_data(result); central=observables(weighted_means(d),n)
            reps=[observables(weighted_means(d,rng.integers(len(d["weights"]),size=len(d["weights"]))),n) for _ in range(bootstrap)]
            errors={k:float(np.std([r[k] for r in reps],ddof=1)) for k in central}
            if not projection_gate(central["rel_anisotropy"],errors["rel_anisotropy"],anisotropy_threshold,max_anisotropy_snr):
                excluded.append({"n":n,"g":g,"reason":"projection_anisotropy_gate",**central});continue
            point={"n":n,"g":g,**central,"errors":errors,"chains":len(d["weights"]),
                   "fss_lmax":d["s_perp"].shape[1]-1,"full_spectrum":d["s_perp"].shape[1]==n}
            points.append(point);draws.append([{**point,**r} for r in reps])
        except (KeyError,ValueError) as exc:
            excluded.append({"n":n,"g":g,"reason":str(exc)})
    all_sizes=sorted({n for n,g in seen});all_g=sorted({g for n,g in seen})
    valid_pairs={(p["n"],p["g"]) for p in points}
    barriers=[{"n":n,"g":g,"invalid_grid_slot":True} for n in all_sizes for g in all_g if (n,g) not in valid_pairs]
    fit_points=points+barriers
    central=_estimates(fit_points,collapse_n_min=collapse_n_min)
    samples={k:{v:[] for v in ("gc","invnu","DeltaPhi")} for k in central}
    bootstrap_methods=[];current_samples={}
    for b in range(bootstrap):
        fitted=_estimates([p[b] for p in draws]+barriers,central,collapse_n_min=collapse_n_min,bootstrap_draw=True)
        bootstrap_methods.append(fitted)
        for row in fitted["current"]["sizes"]:
            if row["status"]=="ok":current_samples.setdefault(row["n"],[]).append(row["roots"][0])
        for k,m in fitted.items():
            if m.get("status")!="ok":continue
            for v in samples[k]:
                if m.get(v) is not None: samples[k][v].append(m[v])
    for k,m in central.items():
        if "crossings" in m:
            attach_crossing_bootstrap(m["crossings"],[draw.get(k,{}).get("crossings",{}) for draw in bootstrap_methods],bootstrap)
        m["bootstrap"]={}
        for v,values in samples[k].items():
            m["bootstrap"][v]={"valid":len(values),"requested":bootstrap,
                "se":float(np.std(values,ddof=1)) if len(values)>=max(2,bootstrap//2) else None,
                "ci95":np.percentile(values,[2.5,97.5]).tolist() if len(values)>=max(2,bootstrap//2) else None}
    for row in central["current"]["sizes"]:
        values=current_samples.get(row["n"],[])
        row["bootstrap"]={"valid":len(values),"requested":bootstrap,"gc_se":float(np.std(values,ddof=1)) if len(values)>=max(2,bootstrap//2) else None}
    sizes=sorted({p["n"] for p in points}); gs=sorted({p["g"] for p in points})
    if windows is None:
        windows=[{"nmin":n,"gmin":gs[0],"gmax":gs[-1]} for n in sizes[1:-2]] if gs else []
        if len(gs)>=6: windows += [{"nmin":sizes[0],"gmin":gs[1],"gmax":gs[-2]}]
    variations=[]
    for w in windows:
        subset=[p for p in fit_points if p["n"]>=w["nmin"] and w["gmin"]<=p["g"]<=w["gmax"]]
        variations.append({"window":w,"methods":_estimates(subset,central)})
    delta=central["rg_zero_drift"].get("DeltaPhi")
    auxiliary=[]
    if delta is not None:
        auxiliary=[{"n":p["n"],"g":p["g"],"S0_rescaled":p["S0"]*p["n"]**delta} for p in points]
    primary=central["R_perp"]
    # Families, not observable variants, receive equal weights. The SAME
    # bootstrap draw supplies every family so their covariance is retained.
    families={"rg":["rg_zero_drift"],"dimensionless":["R_perp","R_iso"],
              "realspace":["lambda_pi2","lambda_2pi3"]}
    selected={family:[k for k in members if central[k].get("status")=="ok" and central[k].get("gc") is not None]
              for family,members in families.items()}
    selected={k:v for k,v in selected.items() if v}
    def consensus(methods,field):
        values={}
        for family,members in selected.items():
            eligible=[k for k in members if central[k].get(field) is not None]
            if not eligible:continue
            if any(methods[k].get("status")!="ok" or methods[k].get(field) is None for k in eligible):return None,{}
            values[family]=float(np.mean([methods[k][field] for k in eligible]))
        return (float(np.mean(list(values.values()))) if values else None),values
    gc,family_gc=consensus(central,"gc");invnu,family_v=consensus(central,"invnu")
    gc_draws=[consensus(m,"gc")[0] for m in bootstrap_methods];gc_draws=[v for v in gc_draws if v is not None]
    v_draws=[consensus(m,"invnu")[0] for m in bootstrap_methods];v_draws=[v for v in v_draws if v is not None]
    gc_stat=float(np.std(gc_draws,ddof=1)) if len(gc_draws)>=max(2,bootstrap//2) else None
    v_stat=float(np.std(v_draws,ddof=1)) if len(v_draws)>=max(2,bootstrap//2) else None
    window_gc=[consensus(r["methods"],"gc")[0] for r in variations]
    window_gc=[v for v in window_gc if v is not None]
    spread=float(np.ptp(list(family_gc.values()))) if len(family_gc)>1 else None
    variant_spreads={family:float(np.ptp([central[k]["gc"] for k in members])) for family,members in selected.items()}
    variant_spread=max(variant_spreads.values(),default=None)
    window_shifts=[abs(x-gc) for x in window_gc] if gc is not None else []
    # Small-N cuts can remove the five-size RG estimator. Retain valid family
    # window shifts rather than discarding the whole window in that case.
    for variation in variations:
        for family,members in selected.items():
            values=[variation["methods"][k].get("gc") for k in members
                    if variation["methods"][k].get("status")=="ok"]
            if len(values)==len(members) and all(v is not None for v in values):
                window_shifts.append(abs(float(np.mean(values))-family_gc[family]))
    window_spread=max(window_shifts,default=None)
    grid_floor=bracket_grid_floor if bracket_grid_floor is not None else (float(np.min(np.diff(gs)))/2 if len(gs)>1 else None)
    dg=max([v for v in (2*gc_stat if gc_stat is not None else None,window_spread,spread/2 if spread is not None else None,variant_spread,grid_floor) if v is not None],default=None)
    summary={"status":("ok" if gc_stat is not None else "insufficient_bootstrap") if gc is not None else "no_valid_family", "gc":gc,"gc_stat":gc_stat,
             "gc_window_spread":window_spread,"gc_intermethod_spread":spread,
             "gc_within_family_variant_spreads":variant_spreads,"gc_variant_spread":variant_spread,
             "gc_method_envelope":[min(family_gc.values()),max(family_gc.values())] if family_gc else None,
             "gc_bracket":[gc-dg,gc,gc+dg] if gc is not None and dg is not None else None,
             "dg":dg,"bracket_scheme":"dg=max(2*consensus_bootstrap_se,window_spread,interfamily_halfspread,within_family_fullspread,grid_floor)",
             "bracket_grid_floor":grid_floor,"invnu":invnu,"DeltaS":3-invnu if invnu is not None else None,"DeltaPhi":delta,
             "window_spread_policy":"maximum common-family consensus shift or valid same-family shift across windows",
             "primary_R_perp":{k:primary.get(k) for k in ("status","gc","invnu","DeltaS")},
             "consensus":{"families":selected,"family_gc":family_gc,"family_invnu":family_v,"valid_gc_draws":len(gc_draws),"valid_invnu_draws":len(v_draws),
                          "policy":"equal family weights, equal variants within family, fixed central membership, paired bootstrap; R_tilde/auxiliary/current excluded"}}
    # Keep the old central candidate/bracket for diagnostics, but do not turn a
    # single observable family or missing evidence into a calibrated freeze.
    family_evidence={};missing=[];gate_reasons=[];intervals=[]
    for family,members in families.items():
        accepted=selected.get(family,[])
        rejected={k:central[k].get("status","missing") for k in members if k not in accepted}
        family_draws=[]
        if accepted:
            for fitted in bootstrap_methods:
                if all(fitted[k].get("status")=="ok" and fitted[k].get("gc") is not None for k in accepted):
                    family_draws.append(float(np.mean([fitted[k]["gc"] for k in accepted])))
        ci=np.percentile(family_draws,[2.5,97.5]).tolist() if len(family_draws)>=max(2,int(np.ceil(.9*bootstrap))) else None
        crossing_ok=family=="rg" or any(central[k].get("crossings",{}).get("existence_status")=="GO" for k in accepted)
        reasons=[]
        if rejected:reasons.append("required_member_rejected_or_missing")
        if not accepted:reasons.append("no_accepted_member");missing.append(family)
        if ci is None:reasons.append("insufficient_valid_bootstrap_for_interval")
        if not crossing_ok:reasons.append("no_crossing_with_existence_probability_ge_0.90")
        family_evidence[family]={"status":"ok" if not reasons else "missing_or_rejected_evidence",
                                 "accepted_members":accepted,"rejected_members":rejected,"reasons":reasons,
                                 "gc_ci95":ci,"valid_gc_draws":len(family_draws),"requested_draws":bootstrap}
        if ci is not None:intervals.append(ci)
        gate_reasons.extend(family+":"+r for r in reasons)
    if len(selected)<2:gate_reasons.append("fewer_than_two_independent_families")
    compatible=len(intervals)>=2 and max(c[0] for c in intervals)<=min(c[1] for c in intervals)
    if not compatible:gate_reasons.append("family_gc_intervals_unavailable_or_incompatible")
    summary["candidate_status"]=summary["status"]
    summary["status"]="ok" if not gate_reasons else "incomplete_evidence"
    summary["freeze_eligible"]=not gate_reasons
    summary["freeze_reasons"]=gate_reasons
    summary["consensus"].update(family_evidence=family_evidence,missing_families=missing,
                                independent_family_count=len(selected),gc_intervals_compatible=compatible,
                                required_families=list(families))
    summary["invnu_stat"]=v_stat
    summary["DeltaS_stat"]=summary["invnu_stat"]
    summary["DeltaPhi_stat"]=central["rg_zero_drift"]["bootstrap"]["DeltaPhi"]["se"]
    full_spectrum=bool(points) and all(p["full_spectrum"] for p in points)
    spectrum_note=("full finite-N fuzzy-sphere spectra at all valid points; finite-size and projection/time-step systematics remain"
                   if full_spectrum else "truncated or unavailable spectra; angular truncation stability must be checked")
    central["current"]["warning"]=spectrum_note
    return _clean({"schema":1,"tuning_frozen":summary["freeze_eligible"],"ed_used":False,"summary":summary,"methods":central,
        "full_spectrum_all_points":full_spectrum,"spectrum_note":spectrum_note,
        "collapse_n_min":collapse_n_min,"size_cut_policy":"primary collapses/crossings and their bootstrap use the cut; RG and window sensitivity retain all valid sizes",
        "points":points,"excluded":excluded,"invalid_grid_slots":barriers,"windows":variations,"auxiliary_rescaled_S0":auxiliary,
        "bootstrap_policy":"whole chains independently within each (N,g); one draw carries all observables and weights; fixed central eligibility; goodness gates apply to observed fits, not reapplied to resampled fits to avoid censoring uncertainty",
        "gate":{"abs_relative_anisotropy_lt":anisotropy_threshold,"optional_max_snr":max_anisotropy_snr},
        "sources":SOURCES,"method_note":"weighted penalized spline is this implementation's choice; cited methods adapted, not exact reproductions",
        "limitations":["window and intermethod spreads are not confidence intervals",spectrum_note,"bootstrap cannot diagnose insufficient within-chain equilibration"]})
