"""Post-lock reanalysis. Whiten via the metric spectrum, select right singular
vectors of the stacked lowering map and directly form weighted angular norms.
Never import either producer or its analysis functions.
"""
from math import sqrt
import numpy as np

L = (0,0,2,1,1,3,2)
EDGES = ((3,1),(4,0),(2,4),(5,2),(6,3),(2,2),(3,3),(4,4))
TOL = 2e-7


def check(report,name,a,b):
    a,b = np.asarray(a),np.asarray(b)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all() or not np.allclose(a,b,atol=TOL,rtol=TOL):
        raise ArithmeticError(name)
    report["max_abs"][name] = float(np.max(abs(a-b)))


def evaluate(E,M):
    s,o,t,d,v = (E[i] for i in range(5))
    energies = np.array([s[0],o[0],s[1],t[0],d[0],v[0]])
    g = energies[1:]-s[0]
    h = d[0]-o[0]
    he = v[0]-s[1]
    dim = (t-s[0])/h
    dipole = np.stack([M["A40"],M["V40"]],axis=-1)
    z = dipole[:,0]
    alpha,beta = dipole[np.argmin(abs(v-s[1]-h)),1]
    vector = np.array([alpha,beta])
    length = np.linalg.norm(vector)
    c = np.zeros(2)
    if length**2>1e-20 and g[1]/h>0:
        f = np.array([beta,-alpha])/length
        c = np.sqrt(2*g[1]/h)*vector/length**2
        free = z @ f
        if np.linalg.norm(free)**2>1e-20*max(1.,np.linalg.norm(z)**2):
            c += f*np.linalg.lstsq(free[:,None],-z @ c,rcond=None)[0][0]

    lower,raised = {i:{} for i in range(5)},{}
    for i,j in EDGES:
        y = c[0]*M[f"A{i}{j}"]+c[1]*M[f"V{i}{j}"]
        l = L[j]
        hi = E[i][:,None]>E[j]+1e-8
        lo = E[i][:,None]<E[j]-1e-8
        if i==j:
            lower[j][i] = sqrt(l*(l+1))*lo*y
        else:
            lower[j][i] = sqrt((2*l+3)/(l+1))*lo*y
            if i in lower:
                lower[i][j] = -sqrt((2*l+1)/(l+1))*(hi*y).T
            raised[i,j] = sqrt((2*l+1)/(l+1))*hi*y

    def unit(x):
        r = np.linalg.norm(x)
        return x/r if r**2>1e-20 else x*0

    def reduced(i):
        stack = np.vstack(tuple(lower[i].values()))
        if i==2:
            stack = stack[:,:2]
        _,vals,r = np.linalg.svd(stack,full_matrices=stack.shape[0]<stack.shape[1])
        sizes = np.zeros(len(r))
        sizes[:len(vals)] = vals**2
        modes = r[sizes<=.25]
        return np.sort(sizes),modes,(modes*modes).sum(axis=0)
    q,modes,p = reduced(2)
    parent = {i:reduced(i)[2] for i in (0,1,3,4)}
    # Rayleigh minimum in the accepted subspace of the pair.
    state = np.zeros(2)
    if len(modes)==2:
        state[0] = 1.
    elif len(modes)==1:
        state = modes[0]
    dp = np.dot(dim[:2],state**2)
    ds = unit(raised[3,1][:,0])
    de = unit(raised[4,0][:,1])
    image = unit(raised[2,4] @ raised[4,0][:,1])
    channels = np.concatenate([np.linalg.norm(lower[2][i][:,:2],axis=0)**2 for i in (4,2,5)])
    return np.r_[energies,g,h,he,g[:3]/h,he/h,t[1],dim[1],dim[1]-dim[0],
        dp,dp-dim[0],abs(dim[0]-3)-abs(dp-3),p,image[:2]**2,q,channels,
        parent[0][1],de[0]**2,ds[0]**2,(state @ image[:2])**2,
        3*np.linalg.norm(z @ c)**2,c**2,c[0]*c[1],dim @ image**2,
        parent[3][0],parent[4][0],parent[1][0]]


def transformed(report,source,data,masks):
    values = []
    for depth in (0,1):
        coeff,E = {},{}
        for i in range(7):
            g,k = (data[f"{op}{i}"] for op in "GK")
            idx = masks[i][depth]
            ix = np.ix_(idx,idx)
            if np.any(np.diag(g[ix])<=0):
                raise ArithmeticError("bad diagonal")
            scale = np.sqrt(np.diag(g[ix]))
            den = np.outer(scale,scale)
            a,r = np.linalg.eigh(g[ix]/den)
            ratio = float(a[0]/a[-1])
            if not ratio>1e-10:
                raise ArithmeticError("audit metric rank")
            report["min_metric_ratio"][source] = min(report["min_metric_ratio"][source],ratio)
            white = r/np.sqrt(a)
            small = white.T @ (k[ix]/den) @ white
            small = (small+small.T)*.5
            E[i],u = np.linalg.eigh(small)
            if not np.linalg.norm(small @ u-u*E[i],axis=0).max()<=5e-10:
                raise ArithmeticError("projected residual")
            c = white @ u / scale[:,None]
            coeff[i] = np.zeros((len(g),len(idx)))
            coeff[i][idx] = c
        y = {op+str(i)+str(j):coeff[i].T @ data[f"{op}{i}{j}"] @ coeff[j]
             for i,j in EDGES for op in "AV"}
        values.append(evaluate(E,y))
    return np.array(values)


def verify(report,n,mc,ed,trial,rebuilt,direct):
    energies = {i:ed[f"E{i}"] for i in range(7)}
    exact = evaluate(energies,ed)
    check(report,"direct ED",evaluate(rebuilt,direct),exact)
    check(report,"ED slots",exact[:6],ed["energy"])
    report["ref"] = exact.tolist()

    keys = [op+str(i) for i in range(7) for op in "GK"]
    masks = [(trial[f"mask{i}"],np.arange(len(trial[f"G{i}"]))) for i in range(7)]
    sums = {key:trial[key] for key in keys}
    for i,j in EDGES:
        m = "1_" if i==j else ""
        for op in "AV":
            tag = f"{op}{i}{j}"
            sums[tag] = trial[f"B{m}{i}"].T @ trial[f"{op}B{m}{j}"]
            keys.append(tag)
    trial_values = transformed(report,"trial",sums,masks)
    check(report,"trial slots",trial_values[:,:6],trial["energy"])
    slots = [0,1,2,3,4,5,17]
    if not (np.all(trial_values[:,slots]>=exact[slots]-2e-8)
            and np.all(trial_values[1,slots]<=trial_values[0,slots]+2e-8)):
        raise ArithmeticError("Ritz bound")
    report["trial"] = trial_values.tolist()
    stored = {k:mc[k] for k in keys}
    bad = 0
    for j,sl in enumerate([slice(None),slice(64),slice(64,128)]):
        blocks = {k:a[sl] for k,a in stored.items()}
        b = len(blocks["G0"])
        total = {k:x.sum(axis=0) for k,x in blocks.items()}
        full = transformed(report,"mc",{k:x/b for k,x in total.items()},masks)
        reps = np.array([transformed(report,"mc",
            {k:(x-blocks[k][r])/(b-1) for k,x in total.items()},masks) for r in range(b)])
        bad += int(np.any(full[:,6:13]<=0,axis=1).sum()+np.any(reps[:,:,6:13]<=0,axis=2).sum())
        reps = reps.reshape(b,-1)
        check(report,f"deleted{j}",reps,mc[f"deleted{j}"])
        cov = np.cov(reps,rowvar=False,ddof=0)*(b-1)
        for name,arr in (("value",full.ravel()),("cov",cov),("se",np.sqrt(np.diag(cov))),
                         ("bias",(b-1)*(reps.mean(axis=0)-full.ravel()))):
            check(report,name+str(j),arr,mc[name][j])
    if bad!=mc["nonpositive"].item():
        raise ArithmeticError("nonpositive disagreement")
