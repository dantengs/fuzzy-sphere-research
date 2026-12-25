"""Post-release first-order covariance breakdown. No fitting, resampling or ED data."""
import csv
import json
import sys
import numpy as np
from pathlib import Path

base = Path(sys.argv[1])
data = json.loads((base / "estimate.json").read_text())
rep = np.loadtxt(base / "jackknife.tsv")
raw = np.asarray(data["main"]["raw"])
se = np.asarray(data["main"]["se"])
assert rep.shape == (64, 79) and data["samples"] == 8192
rep -= rep.mean(axis=0)
fac = 63 / 64
assert np.allclose(np.sqrt(fac * (rep * rep).sum(axis=0)), se, rtol=1e-8, atol=1e-12)
labels = ["D","D2","D4","Bperp"]
pairs = [(i,j) for j in range(4) for i in range(j+1)]
def symmetric(row):
    a = np.zeros((4,4))
    for v,(i,j) in zip(row,pairs):
        a[i,j] = a[j,i] = v
    return a

def derivative(g,c,energy,dt):
    # The rank-one cofactor matrix recovers vv' at the saved root,
    # with v' G v = 1. No re-solve or reference eigenvectors.
    lam = np.exp(-dt*energy)
    a = c - lam*g
    adj = np.asarray([[(-1)**(i+j)*np.linalg.det(np.delete(np.delete(a,j,0),i,1))
                       for j in range(4)] for i in range(4)])
    proj = adj / np.trace(adj@g)
    assert np.max(np.abs(a@proj)) < 1e-11
    assert np.max(np.abs(proj@g@proj-proj)) < 1e-10
    return np.array([proj[i,j]*(1 if i==j else 2) for i,j in pairs])/dt,lam

result = []
for w in (0,1):
    t0,t1 = data["times"][w:w+2]
    left = slice(10*w,10*w+10)
    right = slice(10*w+10,10*w+20)
    g,c = symmetric(raw[left]),symmetric(raw[right])
    start = 46+7*w
    contrib = []
    for j in range(4):
        coeff,lam = derivative(g,c,raw[start+j],t1-t0)
        contrib.append((rep[:,left]-rep[:,right]/lam)*coeff)
    for j in (1,2,3):
        contrib.append(contrib[j]-contrib[0])
    for j,u in enumerate(contrib):
        # Covariances with the full measured fluctuation, keeping time,
        # entry and level correlations. Terms can have either sign.
        x = rep[:,start+j]
        name = "E"+str(j) if j<4 else "gap"+str(j-3)
        cols = [labels[a]+"/"+labels[b] for a,b in pairs] + ["nonlinear residual"]
        u = np.column_stack((u, x-u.sum(axis=1)))
        fractions = (u.T@x)/(x@x)
        assert abs(fractions.sum()-1)<1e-12
        for k,col in enumerate(cols):
            sd = np.sqrt(fac*(u[:,k]@u[:,k]))
            result.append([t0,t1,name,col,se[start+j],sd,100*fractions[k]])
with open("noise.csv","x",newline="") as f:
    out = csv.writer(f)
    out.writerow(["t0","t1","quantity","C_entry","full_SE","term_SE","signed_covariance_pct"])
    out.writerows(result)
