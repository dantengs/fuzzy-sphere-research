"""One shared scalar scaling field. Analysis of historical ED tables only."""
from pathlib import Path
import hashlib
import json

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares, minimize_scalar
from analyze import G, NS, OBS, OUT, SRC, g_code, spectrum, table, write

D = OUT / "shared"
ROOT = OUT.parents[3]
R1 = ROOT / "DQCP_vstmixing/manuscript_review_20261204/source/data/fuzzy_R1"
AUDIT = ROOT / "fuzzy sphere计算事务/DQCP_audit_Nle12_20261101/data"
LABELS = ("sss","phiphis","stt")
GRID = np.arange(5,21)/10
PAIR = (.9,1.)
HASH = {}


def read(path):
    HASH[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    return table(path)


def save(name, rows):
    write("shared/"+name+".csv", rows)


def load():
    raw = read(SRC/"fixed.csv")
    grid = {(int(r["N"]),float(r["g"])):r for r in raw}
    spec = np.stack([spectrum([grid[n,g] for g in GRID]) for n in NS])
    matched = sorted(read(SRC/"matched.csv"), key=lambda r:int(r["N"]))
    pre = spectrum(matched)
    summary = {int(r["N"]):r for r in read(R1/"finite_size_summary.csv")}
    norm = {(int(r["N"]),r["quantity"]):float(r["value"])
            for r in read(R1/"normalization_constants.csv")}
    rows = read(R1/"table_III_contractions.csv")
    inputs = []
    for ix,n in enumerate(NS):
        g = norm[n,"g"]
        assert abs(g-float(summary[n]["g_star"]))<1e-12
        assert abs(g-float(matched[ix]["g"]))<1e-12
        alpha,z,b1,b2 = [norm[n,k] for k in ("alpha","Z_S_raw","beta_1","beta_2")]
        fs = [float(summary[n][k]) for k in LABELS]
        for key, f in zip(LABELS,fs):
            r, = [v for v in rows if int(v["N"])==n and v["quantity"]==key]
            assert r["rank"]=="0" and r["insertion"]=="singlet"
            assert all(float(r[k])==1 for k in ("cg_iso","spin_factor","lambda_over_isometric"))
            assert abs(float(r["me"])/z-f)<1e-12
        folder = AUDIT/f"N{n:02d}"/"unified"
        named = {r["channel"]:float(r["value"]) for r in read(folder/"ope_named.csv")}
        np.testing.assert_allclose(fs, [named[k] for k in
            ("SSS","phi_phi_S_Os","STT_singlet_insertion")],rtol=0,atol=1e-10)
        ft = named["stress_S_stress_rank0"]
        ft2, = [float(r["lambda_XXS"]) for r in read(folder/"ope_spin2_singlet.csv")
                if r["basis"]=="raw" and abs(float(r["Delta"])-float(matched[ix]["T2"]))<1e-6]
        # Measured rank-0 insertion and H use the same two contact terms.
        # Estimate f_J from D_J alone, not a regression against scalar dimensions.
        C = (4*np.pi)**1.5*(2*n-1)
        B = g*b1+b2
        k = -alpha*z*C/B
        gaps = np.array([float(grid[n,x]["EJ"])-float(grid[n,x]["E0"]) for x in GRID])
        cur = np.array([float(grid[n,x]["curlJ"]) for x in GRID])
        arr = np.column_stack([gaps,spec[ix]*gaps[:,None]/2,cur*gaps/2,spec[ix]])
        near = np.sort(np.argsort(abs(GRID-g))[:8])
        slope = np.polynomial.polynomial.polyfit(GRID[near]-g,arr[near],7)[1]
        other = CubicSpline(GRID,arr).derivative()(g)
        diag = (b1*np.r_[2,pre[ix],float(matched[ix]["J1"])]/alpha-B*slope[:6])/(C*z)
        fj = diag[0]
        f = np.array(fs+[ft])
        K = f-pre[ix]*fj/2
        err = max(abs(diag[1:5]-f))
        assert err < 5e-5
        # Alternative J response inferred from three scalar slopes (a check only).
        aa,bb = np.linalg.lstsq(np.c_[fs,pre[ix,:3]],slope[6:9],rcond=None)[0]
        inputs.append(dict(N=n,g_star=g,alpha=alpha,beta1=b1,beta2=b2,Z=z,
                           f_s=fs[0],f_phi=fs[1],f_t=fs[2],f_stress=ft,f_stress2=ft2,
                           f_J_HF=fj,f_J_from_scalars=-2*bb/aa,f_J1_HF=diag[5],
                           f_J_spline=(b1*2/alpha-B*other[0])/(C*z),
                           HF_check_max=err,HF_scale=k,
                           **{"K_"+key:val for key,val in zip(OBS,K)}))
    coeff = np.array([[r["K_"+key] for key in OBS] for r in inputs])
    return grid,spec,matched,inputs,coeff


def fit(spec,K,inputs,lo=8,hi=12,gs=PAIR,gc=G,p=1.,model="critical",ope="by_N",shift=0):
    """Equal-weight fit of S, phi and t only, using directly sampled couplings."""
    keep = (NS>=lo)&(NS<=hi)
    data = spec[:,[list(GRID).index(g) for g in gs],:3]
    r = K[:,:3].copy()
    if ope=="N12":
        r[:] = r[-1]
    if ope=="omit_J":
        r = np.array([[a["f_s"],a["f_phi"],a["f_t"]] for a in inputs])
    x = ((NS-shift)/(12-shift))[:,None]
    def predict(v):
        d = v[:3]
        ref = v[7] if gc is None else gc
        z = np.array(gs)[None,:]-ref
        power = v[-1] if model=="free_power" else (3-d[0])/2
        lam = v[6]*z*x**power
        if model=="curvature":
            lam += v[-1]*x**(power-1)
        if model=="local_log":
            lam = v[6]*z+v[-1]*np.log(x)
        y = d + v[3:6]*x[:,:,None]**(-p) + r[:,None,:]*lam[:,:,None]
        if model=="g_slope":
            y += v[-3:]*(z*x**(-p))[:,:,None]
        return y,lam,ref,power
    init = [2.6,.54,1.35,.18,.03,.08,.52]
    if gc is None: init.append(G)
    if model in ("free_power","curvature","local_log"): init.append(.15 if model=="free_power" else 0.)
    if model=="g_slope": init.extend([0.,0.,0.])
    def loss(v): return (predict(v)[0]-data)[keep].ravel()
    sol = least_squares(loss,init,ftol=1e-12,gtol=1e-12,xtol=1e-12)
    assert sol.success and np.isfinite(sol.x).all()
    v = sol.x
    y,lam,ref,power = predict(v)
    extra = v[(8 if gc is None else 7):].tolist()
    row = dict(model=model,Nmin=lo,Nmax=hi,gs=" ".join(map(str,gs)),OPE=ope,p=p,shift=shift,
               fixed_gc=gc is not None,gc=ref,within_g_window=min(gs)<=ref<=max(gs),
               D_s=v[0],D_phi=v[1],D_t=v[2],A_s=v[3],A_phi=v[4],A_t=v[5],kappa=v[6],
               power=power if model!="local_log" else None,extra=json.dumps(extra),
               rms=np.sqrt(np.mean(sol.fun**2)),max_abs=max(abs(sol.fun)),
               cond=np.linalg.cond(sol.jac),nr_values=sol.fun.size,npar=len(v),
               test_max12=np.max(abs(y[-1]-data[-1])) if hi<12 else None)
    return row,y,lam


def scenarios(spec,K,inputs):
    base = [(f"Nmin{lo}",dict(lo=lo)) for lo in (5,6,7,8,9)]
    base += [(f"p{p}",dict(p=p)) for p in (.9,.95,1.45)]
    base += [("Nminus1",dict(shift=1)),("QMC_lo",dict(gc=g_code(.163))),
             ("QMC_hi",dict(gc=g_code(.189))),("last_OPE",dict(ope="N12")),
             ("no_J",dict(ope="omit_J")),("omit12spectra",dict(hi=11))]
    for model in ("free_power","curvature","local_log","g_slope"):
        base.append((model,dict(model=model)))
    for gs in [(.8,.9,1.),(.9,1.,1.1),(.8,.9,1.,1.1)]:
        base.append(("window_"+str(gs),dict(gs=gs)))
    candidates = []
    for key,kw in base:
        for free in (False,True):
            if free and ("gc" in kw or key in ("no_J","omit12spectra","g_slope")): continue
            settings = dict(kw)
            if free: settings["gc"]=None
            row,_,lam = fit(spec,K,inputs,**settings)
            mask = (NS>=row['Nmin']) & (NS<=row['Nmax'])
            channels = [list(GRID).index(g) for g in settings.get("gs",PAIR)]
            rawT = spec[mask][:,channels,3]
            kt = K[mask,3].copy()
            if row['OPE']=="N12": kt[:]=K[-1,3]
            if row['OPE']=="omit_J":
                kt = np.array([r["f_stress"] for r in inputs])[mask]
            xx = ((12-row['shift'])/(NS[mask]-row['shift']))**row['p']
            # Keep stress out of the optimization. Use the same leading power.
            row["stress_offset_check"]=np.polyfit(np.repeat(xx,len(channels)),
                (rawT-kt[:,None]*lam[mask]).ravel(),1)[1]
            candidates.append(dict(case=key,**row))
    return candidates


def diagnostics(grid,spec,matched,inputs,K,main,pred,lam):
    h = main["D_s"]
    cas = h*(h-3)
    flows,checks,towers = [],[],[]
    for i,n in enumerate(NS):
        a,m = inputs[i],matched[i]
        fj,ft = a["f_J_HF"],a["f_stress"]
        # The tower check at the old tuning point does not require a g extrapolation.
        e1,e2 = float(m["J1"])-3,float(m["J2"])-3
        u2,u3 = [float(m[t])-float(m["stress"])-1 for t in ("T2","T3")]
        jj,jt = (e1-5*e2)/2,(u2-7*u3)/3
        np.testing.assert_allclose([jj,jt],[float(m["j_from_J"]),float(m["j_from_T"])],atol=1e-10)
        towers.append(dict(N=n,g_star=a["g_star"],J1_gap_error=e1,J2_gap_error=e2,
                           T2_gap_error=u2,T3_gap_error=u3,j_from_J=jj,j_from_T=jt,
                           diff=jt-jj,J1_J_HF=a["f_J1_HF"]/fj,J1_J_CPT=1+cas/4,
                           T2_T_meas=a["f_stress2"]/ft,T2_T_CPT=1+cas/6,
                           min_weight=min(float(m[t+"_weight"]) for t in ("J1","J2","T2","T3"))))
        if n<8: continue
        actual = spec[i,[list(GRID).index(g) for g in PAIR],:]
        for b,g in enumerate(PAIR):
            flows.append(dict(N=n,g=g,lambda_s=lam[i,b],
                              **{k:actual[b,j] for j,k in enumerate(OBS)},
                              **{k+"_fit":pred[i,b,j] for j,k in enumerate(OBS[:3])},
                              T_after_subtraction=actual[b,3]-K[i,3]*lam[i,b]))
        dy = actual[1]-actual[0]
        dl = lam[i,1]-lam[i,0]
        # Same-N differences cancel all g-independent offsets, including A_i/N.
        per = dy[:3]/K[i,:3]
        dl_free = K[i,:3]@dy[:3]/(K[i,:3]@K[i,:3])
        dj1,dj2 = [float(grid[n,1.][k])-float(grid[n,.9][k]) for k in ("curlJ","dJ")]
        checks.append(dict(N=n,delta_lambda=dl,delta_lambda_independent_N=dl_free,
                           dl_s=per[0],dl_phi=per[1],dl_t=per[2],
                           T_pred=K[i,3]*dl,T_data=dy[3],
                           J1_pred=(cas/4-.5)*fj*dl,J1_data=dj1,
                           J2_pred=(cas/20-.5)*fj*dl,J2_data=dj2,
                           common_scale_pred=-fj*dl/2,common_scale_data=(5*dj2-dj1)/4))
    save("flows",flows)
    save("checks",checks)
    save("towers",towers)
    # The stress fit is a diagnostic after locking the scalar parameters.
    ts = np.array([r["T_after_subtraction"] for r in flows])
    x = np.array([12/r["N"] for r in flows])
    stress = np.polyfit(x,ts,1)
    only_three = 3 + (x[:-2]@(ts[:-2]-3))/(x[:-2]@x[:-2])
    # Free lambda at each N and g. The small singular values quantify non-identifiability.
    freedom = []
    for lo in range(5,10):
        sizes = NS[NS>=lo]
        basis = np.repeat(K[NS>=lo,:3],2,axis=0)
        count = len(basis)
        eye = np.tile(np.eye(3),(count,1,1))
        size = np.repeat(12/sizes,2)
        xmat = np.concatenate([eye,eye*size[:,None,None],
                               np.eye(count)[:,None,:]*basis[:,:,None]],axis=2).reshape(-1,6+count)
        ym = spec[NS>=lo][:,[list(GRID).index(g) for g in PAIR],:3].ravel()
        coef,resid,rank,sval = np.linalg.lstsq(xmat,ym,rcond=None)
        freedom.append(dict(Nmin=lo,rank=rank,columns=xmat.shape[1],cond=sval[0]/sval[-1],
                            D_s=coef[0],D_phi=coef[1],D_t=coef[2],
                            rms=np.sqrt(np.mean((ym-xmat@coef)**2)),
                            lambda_12_09=coef[-2],lambda_12_10=coef[-1]))
    save("free_lambda",freedom)
    return dict(T_intercept=float(stress[1]),T_slope=float(stress[0]),
                T_at_12_if_3_train_8_11=float(only_three),T_at_12_measured_subtracted=ts[-2:].tolist(),
                max_HF_check=float(max(r["HF_check_max"] for r in inputs)),
                max_J_spline_change=float(max(abs(r["f_J_spline"]-r["f_J_HF"]) for r in inputs)),
                max_J_scalar_difference=float(max(abs(r["f_J_from_scalars"]-r["f_J_HF"]) for r in inputs)))


def main():
    D.mkdir(exist_ok=True)
    grid,spec,matched,inputs,K = load()
    save("inputs",inputs)
    cases = scenarios(spec,K,inputs)
    save("fits",cases)
    base,y,lam = fit(spec,K,inputs)
    # Hold h fixed and solve the remaining six linear coefficients independently.
    x = NS[3:,None]/12
    blocks = np.tile(np.eye(3),(5,2,1,1))
    def profile(h):
        data=spec[3:,4:6,:3].copy()
        data[:,:,0]-=h
        u=K[3:,None,:3]*((np.array(PAIR)-G)*x**((3-h)/2))[:,:,None]
        mat=np.concatenate([blocks[:,:,:,1:],blocks/x[:,:,None,None],u[:,:,:,None]],axis=3).reshape(30,6)
        val=np.linalg.lstsq(mat,data.ravel(),rcond=None)[0]
        return np.sum((mat@val-data.ravel())**2),np.r_[h,val]
    opt=minimize_scalar(lambda h:profile(h)[0],method="bounded",bounds=(1.,3.),options={"xatol":1e-12})
    assert opt.success
    main_params=[base[t] for t in ("D_s","D_phi","D_t","A_s","A_phi","A_t","kappa")]
    np.testing.assert_allclose(profile(opt.x)[1],main_params,rtol=0,atol=1e-7)
    info = diagnostics(grid,spec,matched,inputs,K,base,y,lam)
    info["profile_max_difference"]=float(max(abs(main_params-profile(opt.x)[1])))
    print(base)
    print(info)
    (D/"audit.json").write_text(json.dumps(dict(inputs=HASH,diagnostics=info,main=base),
                                          indent=2,ensure_ascii=False),encoding="utf-8")


if __name__=="__main__":
    main()
