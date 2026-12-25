"""Signed free-power variable projection with confluent p=0/1 closures.

Uses system Python's NumPy/SciPy. No input files are modified. Profile ranges
are deterministic residual-equivalence sets, never statistical confidence sets.
The search is a prescribed bounded signed-p domain with expansion/tail checks;
it does not claim exhaustive optimization over the entire real line.
"""
from __future__ import annotations
import math
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.special import exprel


def _basis(t, p, kind):
    t = np.asarray(t, float)
    x, u = np.exp(t), np.expm1(t)
    if kind == "F3":
        return np.column_stack((np.ones_like(t), t * exprel(p*t)))
    # Stable divided difference. The t-series also protects x very near 1.
    if abs(p) <= .5:
        g = (t*exprel(p*t)-u)/(p-1)
    elif abs(p-1) <= .5:
        g = (x*t*exprel((p-1)*t)-u)/p
    else:
        g = (np.expm1(p*t)-p*u)/(p*(p-1))
    use = np.maximum(1., abs(p))*np.abs(t) < .1
    if np.any(use):
        q = t[use]
        term, power_sum = q*q/2, 1.
        series = term.copy()
        for k in range(3, 19):
            term = term*q/k
            power_sum = 1 + p*power_sum
            series += power_sum*term
        g[use] = series
    return np.column_stack((np.ones_like(t), u, g))


def _condition(matrix):
    norms = np.linalg.norm(matrix, axis=0)
    if np.any(norms == 0):
        return math.inf
    s = np.linalg.svd(matrix/norms, compute_uv=False)
    if s[-1] <= 32*np.finfo(float).eps*max(matrix.shape)*s[0]:
        return math.inf
    return float(s[0]/s[-1])


def _parameters(theta, p, kind, nref):
    alpha, beta = map(float, theta[:2])
    gamma = float(theta[2]) if kind == "F4" else None
    if p == 0:
        return dict(a=None, b=None, c=None, finite_limit=False,
                    limit_kind="log_closure_p0_no_identified_finite_a")
    if kind == "F3":
        a, bscaled = alpha-beta/p, beta/p
        return dict(a=a, b=bscaled*nref**p, c=None, b_scaled=bscaled,
                    finite_limit=p>0, limit_kind="finite" if p>0 else "negative_p_divergent_power")
    a = alpha-beta+gamma/p
    if p == 1:
        return dict(a=a, b=None, c=None, finite_limit=True,
                    limit_kind="p1_log_correction_closure",
                    log_closure_coefficients=dict(constant=a, x=beta-gamma, x_log_x=gamma))
    bscaled, cscaled = beta-gamma/(p-1), gamma/(p*(p-1))
    return dict(a=a, b=bscaled*nref, c=cscaled*nref**p,
                b_scaled=bscaled, c_scaled=cscaled, finite_limit=p>0,
                limit_kind="finite" if p>0 else "negative_p_divergent_power")


def _a_vector(p, kind):
    if p == 0:
        return None
    return np.array([1.,-1./p]) if kind == "F3" else np.array([1.,-1.,1./p])


class _Projection:
    def __init__(self, ns, y, kind):
        self.ns, self.y, self.kind = ns, y, kind
        self.nref = float(np.exp(np.mean(np.log(ns))))
        self.t = np.log(self.nref/ns)
        self.center = float(np.mean(y))
        self.scale = max(float(np.ptp(y)), float(np.sqrt(np.mean(y*y))), np.finfo(float).tiny)
        self.cache = {}

    def solve(self, p):
        p = float(p)
        if p in self.cache:
            return self.cache[p]
        X = _basis(self.t, p, self.kind)
        columns = np.linalg.norm(X, axis=0)
        Xs = X/columns
        U, singular, Vh = np.linalg.svd(Xs, full_matrices=False)
        cutoff = 16*np.finfo(float).eps*max(Xs.shape)*singular[0]
        inverse = np.where(singular > cutoff, 1/singular, 0.)
        P = ((Vh.T*inverse)@U.T)/columns[:,None]
        theta_centered = P@(self.y-self.center)
        residual = (self.y-self.center)-X@theta_centered
        theta = theta_centered.copy(); theta[0] += self.center
        sse = float(residual@residual)
        result = dict(p=p, theta=theta, residual=residual, SSE=sse,
                      RMSE=math.sqrt(sse/len(self.y)), pinv=P, X=X,
                      rank=int(np.sum(singular > cutoff)),
                      cond_linear=float(singular[0]/singular[-1]))
        self.cache[p] = result
        return result

    def objective(self, p):
        return self.solve(p)["SSE"]/self.scale**2


def _grid(span, quick=False):
    step = span/(64 if quick else 128)
    base = np.arange(-span, span+step/2, step)
    special = np.array([0.,1.,-1.,.5,2.,3.,-3.])
    tiny = np.array([1e-8,1e-6,1e-4,.001,.01,.05,.1])
    special = np.r_[special,tiny,-tiny,1+tiny,1-tiny]
    return np.unique(np.r_[base,special])


def _scan(proj, span, quick=False):
    grid = _grid(span, quick)
    values = np.array([proj.objective(p) for p in grid])
    candidates = [proj.solve(float(p)) for p in (-span,span,0.,1.)]
    indices = [i for i in range(1,len(grid)-1)
               if values[i] <= values[i-1] and values[i] <= values[i+1]
               and (values[i] < values[i-1] or values[i] < values[i+1])]
    indices.append(int(np.argmin(values)))
    for i in sorted(set(indices)):
        candidates.append(proj.solve(grid[i]))
        if 0 < i < len(grid)-1:
            opt = minimize_scalar(proj.objective, bounds=(grid[i-1],grid[i+1]),
                                  method="bounded", options={"xatol":1e-11,"maxiter":160})
            if opt.success:
                candidates.append(proj.solve(opt.x))
    candidates.sort(key=lambda r:r["SSE"])
    unique=[]
    for r in candidates:
        if not any(abs(r["p"]-s["p"]) <= 2e-6*max(1.,abs(r["p"])) for s in unique):
            unique.append(r)
    return grid, unique


def _profile(proj, best, grid, minima, span, floor):
    n = len(proj.y)
    rmslim = 2*best["RMSE"]+floor
    rsslim = n*rmslim*rmslim
    nodes = np.unique(np.r_[grid,[r["p"] for r in minima],best["p"],0.,1.])
    def accepted(p):
        return proj.solve(p)["SSE"] <= rsslim*(1+1e-12)
    flags = [accepted(p) for p in nodes]
    intervals=[]; left=float(nodes[0]) if flags[0] else None
    def crossing(a,b):
        try:
            return float(brentq(lambda p:proj.solve(p)["RMSE"]-rmslim,a,b,xtol=2e-12,rtol=1e-12))
        except ValueError:
            return float((a+b)/2)
    for i in range(len(nodes)-1):
        if not flags[i] and flags[i+1]:
            left=crossing(nodes[i],nodes[i+1])
        elif flags[i] and not flags[i+1]:
            intervals.append([left,crossing(nodes[i],nodes[i+1])]); left=None
    if flags[-1]:
        intervals.append([left,float(nodes[-1])])
    def envelope_at(p):
        r=proj.solve(p); h=_a_vector(p,proj.kind)
        if h is None or r["SSE"] > rsslim*(1+1e-10):
            return None
        ahat=float(h@r["theta"])
        radius=math.sqrt(max(0.,rsslim-r["SSE"]))*float(np.linalg.norm(h@r["pinv"]))
        return ahat-radius,ahat+radius,ahat,radius
    zero=accepted(0.)
    positive_points=[]
    envelope_cell_searches=0
    for a,b in intervals:
        if b <= 0:
            continue
        lo=max(a,np.nextafter(0.,1.))
        # p=0 is separately marked undefined/unbounded; avoid a floating underflow call.
        if lo < 1e-12:
            lo=min(1e-8,b/2)
        pts=[p for p in nodes if lo<=p<=b and accepted(p)]+[lo,b]
        # Coefficient freedom vanishes as sqrt(distance) at a profile endpoint.
        # An envelope extremum can therefore sit strictly inside the first/last
        # cell even when the endpoint itself looks like the sampled extremum.
        # Add a modest interior mesh, then optimize EVERY cell on both sides.
        # If p=0 is admissible the finite-a envelope is already undefined, so
        # retain sample diagnostics without spending work on its extrema.
        if not zero and b>lo:
            pts.extend(np.linspace(lo,b,33))
        positive_points.extend(pts)
        pts=sorted(set(pts))
        if zero:
            continue
        for side,sign in ((0,1.),(1,-1.)):
            for cell_lo,cell_hi in zip(pts,pts[1:]):
                if cell_hi<=cell_lo:
                    continue
                def objective(p):
                    v=envelope_at(p)
                    return sign*v[side] if v is not None else math.inf
                opt=minimize_scalar(objective,bounds=(cell_lo,cell_hi),method="bounded",
                                    options={"xatol":1e-12,"maxiter":120})
                envelope_cell_searches+=1
                if opt.success and math.isfinite(opt.fun):
                    positive_points.append(float(opt.x))
    ranges=[envelope_at(p) for p in positive_points]
    ranges=[r for r in ranges if r is not None and np.all(np.isfinite(r))]
    aenv=dict(conditional_domain="p>0, including p=1 log closure for F4",
              includes_fixed_p_linear_coefficient_radius=True,
              unbounded_or_undefined=bool(zero),
              lower=None if zero or not ranges else min(r[0] for r in ranges),
              upper=None if zero or not ranges else max(r[1] for r in ranges),
              finite_sample_lower=min((r[0] for r in ranges),default=None),
              finite_sample_upper=max((r[1] for r in ranges),default=None),
              extremum_search="33-point interval mesh plus every cell bounded minimization on both envelope sides; endpoint cells included",
              extremum_cell_searches=envelope_cell_searches,
              reason="p0 accepted: finite a is not identified and near-zero profiles can diverge" if zero else
                     "no accepted positive-p branch" if not ranges else "profile plus fixed-p coefficient envelope")
    return dict(meaning="operational deterministic residual-equivalence set; not a confidence interval",
                RMSE_limit=rmslim,RSS_limit=rsslim,numeric_scale_floor=floor,
                p_intervals=intervals,accepts_zero=zero,accepts_one=accepted(1.),
                accepts_negative=any(a<0 for a,b in intervals),
                reaches_boundary=accepted(-span) or accepted(span),
                p0_RMSE=proj.solve(0.)["RMSE"],p1_RMSE=proj.solve(1.)["RMSE"],
                a_envelope=[aenv["lower"],aenv["upper"]],a_envelope_diagnostics=aenv,grid_p=nodes.tolist(),
                grid_RMSE=[proj.solve(p)["RMSE"] for p in nodes])


def fit_free(ns, y, kind="F4", eps=None, profile=True):
    """Fit F3=a+b/N**p or F4=a+b/N+c/N**p with freely signed p.

    F4 uses its p=1 logarithmic closure and p=0 logarithmic closure; the latter
    has no identified finite intercept. Negative-p terms are not rounded to zero.
    eps is a numerical-error floor, not a statistical weight or likelihood.
    """
    kind=kind.upper()
    if kind not in ("F3","F4"): raise ValueError("kind must be F3 or F4")
    ns=np.asarray(ns,float); y=np.asarray(y,float)
    npar=3 if kind=="F3" else 4
    if ns.ndim!=1 or ns.shape!=y.shape or len(ns)<npar or len(np.unique(ns))!=len(ns):
        raise ValueError("Need distinct sizes, matching one-dimensional y, and n>=parameter count")
    if not np.all(np.isfinite(ns)) or not np.all(np.isfinite(y)) or np.any(ns<=0):
        raise ValueError("Sizes/y must be finite, sizes positive")
    order=np.argsort(ns); ns,y=ns[order],y[order]
    epsarr=np.zeros_like(y) if eps is None else np.broadcast_to(np.asarray(eps,float),y.shape).copy()[order]
    if not np.all(np.isfinite(epsarr)) or np.any(epsarr<0): raise ValueError("eps must be finite and nonnegative")
    floor=max(float(np.max(epsarr)),1e-10*max(1.,float(np.max(np.abs(y)))))
    proj=_Projection(ns,y,kind)
    scans=[]; allmin=[]
    for span in (32.,64.,128.):
        grid,minima=_scan(proj,span,quick=not profile)
        allmin.extend(minima)
        best=min(allmin,key=lambda r:r["SSE"])
        edge=min(proj.solve(-span)["SSE"],proj.solve(span)["SSE"])
        boundary_better=abs(best["p"])>=span*(1-1e-8) or edge<=best["SSE"]+floor**2*len(y)*1e-6
        boundary_acceptable=math.sqrt(edge/len(y))<=2*best["RMSE"]+floor
        scans.append(dict(domain=[-span,span],best_p=best["p"],best_SSE=best["SSE"],
                          boundary_preferred=boundary_better,boundary_profile_acceptable=boundary_acceptable))
        if not (boundary_better or (profile and boundary_acceptable)):
            break
    best=min(allmin,key=lambda r:r["SSE"])
    par=_parameters(best["theta"],best["p"],kind,proj.nref)
    p=best["p"]; h=1e-4*max(1.,abs(p))
    deriv=(_basis(proj.t,p-2*h,kind)-8*_basis(proj.t,p-h,kind)+
           8*_basis(proj.t,p+h,kind)-_basis(proj.t,p+2*h,kind))/(12*h)
    dp=deriv@best["theta"]
    jac=np.column_stack((best["X"],dp))
    cond=_condition(jac)
    x=np.exp(proj.t)
    if p not in (0.,1.) or (kind=="F3" and p!=0.):
        if kind=="F3": orig=np.column_stack((np.ones_like(x),x**p,par["b_scaled"]*x**p*proj.t))
        else: orig=np.column_stack((np.ones_like(x),x,x**p,par["c_scaled"]*x**p*proj.t))
        condorig=_condition(orig)
    else: condorig=math.inf
    def compact(r):
        pp=_parameters(r["theta"],r["p"],kind,proj.nref)
        return dict(p=r["p"],SSE=r["SSE"],RMSE=r["RMSE"],a=pp["a"],finite_limit=pp["finite_limit"],limit_kind=pp["limit_kind"])
    unique=[]
    for r in sorted(allmin,key=lambda r:r["SSE"]):
        if not any(abs(r["p"]-q["p"])<2e-6*max(1.,abs(r["p"])) for q in unique): unique.append(r)
    # Boundary and closure evaluations are search candidates, not necessarily valleys.
    def is_valley(r):
        q=r["p"]
        if not -span<q<span: return False
        step=1e-4*max(1.,abs(q))
        return r["SSE"]<=min(proj.solve(q-step)["SSE"],proj.solve(q+step)["SSE"])+1e-28*max(1.,proj.scale**2)
    valleys=[r for r in unique if is_valley(r)]
    result=dict(kind=kind,n=len(y),df=len(y)-npar,parameter_count=npar,p=p,Nref=proj.nref,
                **par,SSE=best["SSE"],RMSE=best["RMSE"],normalized_RMS=best["RMSE"]/proj.scale,
                normalization_scale=proj.scale,condJ=cond if math.isfinite(cond) else None,
                condJ_rank_deficient=not math.isfinite(cond),condJ_original=condorig if math.isfinite(condorig) else None,
                condJ_definition="column-normalized Jacobian; confluent coordinates for condJ, original scaled power coordinates for condJ_original",
                coefficients_confluent=best["theta"].tolist(),predicted=(y-best["residual"]).tolist(),
                residuals=best["residual"].tolist(),ns=ns.tolist(),linear_design_condition=best["cond_linear"],
                eps=epsarr.tolist(),numeric_scale_floor=floor,
                sample_role="df0 interpolation" if len(y)==npar else "df1 diagnostic" if len(y)==npar+1 else "df>=2 available",
                search=dict(description="bounded signed-p scan with local refinement and optional tail expansion, not all-real certification",
                            scans=scans,final_domain=[-span,span],boundary_best=abs(p)>=span*(1-1e-8),
                            evaluation_count=len(proj.cache)),
                search_candidates=[compact(r) for r in unique],
                local_minima=[compact(r) for r in valleys],
                near_alternative_minima=[compact(r) for r in valleys if
                    abs(r["p"]-p)>2e-6*max(1.,abs(p)) and r["RMSE"]<=2*best["RMSE"]+floor],
                p1_log_closure=bool(kind=="F4" and p==1.),
                p0_log_closure=bool(p==0.),
                intercept_weights_at_fixed_p=None if _a_vector(p,kind) is None else
                    (_a_vector(p,kind)@best["pinv"]).tolist(),
                profile=None)
    if profile:
        result["profile"]=_profile(proj,best,grid,unique,span,floor)
        result["a_envelope"]=result["profile"]["a_envelope"]
        result["a_unbounded_or_undefined"]=result["profile"]["a_envelope_diagnostics"]["unbounded_or_undefined"]
        result["p1_closure_admissible"]=result["profile"]["accepts_one"] if kind=="F4" else False
        result["search"]["evaluation_count"]=len(proj.cache)
    return result


def fit(ns, y, kind="F4", eps=None, profile=False):
    """Lightweight call for CV: p is re-estimated on this call's training data."""
    return fit_free(ns,y,kind=kind,eps=eps,profile=profile)


def predict(result, ns):
    ns=np.asarray(ns,float)
    if np.any(ns<=0): raise ValueError("Prediction sizes must be positive")
    return _basis(np.log(result["Nref"]/ns),result["p"],result["kind"])@np.asarray(result["coefficients_confluent"])

