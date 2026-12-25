"""Post-seal exploratory diagnostics on 64 existing paired fields. No new measurements."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.stats import t
from stats import check, write, factors

root = Path.cwd()
trial = root/"routeB/trial1"
output = root/"routeB/diagnostic1"
output.mkdir()


def rows(path):
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def exact_matrix():
    # Only same-discretization raw ED_step is used. Never load levels, predictions or other reference values.
    idx = {}
    with (root/"results01/elements.csv").open(newline="") as file:
        src = csv.reader(file)
        header = next(src)
        ids = [header.index(k) for k in ("key","part","channel","early","late","ED_step")]
        for r in src:
            key, part, channel, early, late, val = [r[k] for k in ids]
            if key == "disc":
                continue
            label = key, part, channel, int(early), int(late)
            check(label not in idx, "duplicate reference")
            idx[label] = float(val)
    check(len(idx)==602, "reference count")
    cut = t.isf(.05/(2*602),63)
    data = []
    for r in rows(trial/"pooled/entries.csv"):
        key = r["channel"]
        if key=="disc":
            continue
        channel = {"j":"J","energy":"H"}.get(key, key+"_"+r["modes"])
        j = int(r["j"])
        value = idx.pop((key,r["part"],channel,100-j,100+j))
        item = dict(key=key, part=r["part"], channel=channel, j=j, tau=r["tau"], ED_step=value)
        for k in ("point","orbit"):
            x,e = float(r[k]),float(r[k+"_se"])
            diff = x-value
            check(np.isfinite([x,e,value]).all() and e>=0, "raw comparison")
            item.update({k:x,k+"_se":e,k+"_diff":diff,k+"_z":diff/e if e>1e-14 else None,
                         k+"_flag":abs(diff)>cut*e+1e-9})
        data.append(item)
    check(not idx and len(data)==602, "missing raw entry")
    write(output/"matched.csv",data)
    summary = {}
    for k in ("point","orbit"):
        s = [r for r in data if r[k+"_flag"]]
        defined = [r for r in data if r[k+"_z"] is not None]
        peak = max(defined, key=lambda r:abs(r[k+"_z"]))
        summary[k] = dict(flags=len(s),imag_flags=sum(r["part"]=="Im" for r in s),
                          peak_z=peak[k+"_z"],peak_part=peak["part"],peak_j=peak["j"],
                          peak_channel=peak["channel"],defined=len(defined))
    return dict(count=len(data),per_method_cutoff=cut,details=summary)


def influence():
    all_chains, leading, terms = [], [], []
    main = slice(4,9)
    with np.load(trial/"pooled/estimates.npz") as f, np.load(trial/"pooled/inputs.npz") as inp:
        for method in ("point","orbit"):
            den = inp[method+"_den"]
            D = den.sum()
            for i in (1,2):
                mode = 2*i
                e = f[method+"_one"][:,main,i]
                l = f[method+"_late"][:,main,i]
                t2 = f[method+"_two"][:,main,i,i]
                c = f[method+"_conn"][:,main,i,i].real.sum(axis=1)
                delta = c[0]-c[1:]
                f_jk = factors(c)
                share = f_jk**2 / (f_jk@f_jk)
                winner = int(np.argmax(share))
                for j in range(64):
                    all_chains.append(dict(method=method,mode=mode,chain=j,delta=delta[j],factor=f_jk[j],
                                           square_share=share[j],den_share=den[j]/D))
                folder = trial/("pilot" if winner<5 else "main")
                with np.load(folder/f"c{winner:02d}.npz") as raw:
                    if method=="point":
                        q = np.array([den[winner]])
                        def values(k):
                            return raw["point_"+k][None] / q[0]
                    else:
                        q = np.exp(raw["log0"]-np.logaddexp.reduce(raw["logW"]))
                        def values(k):
                            return raw["shift_"+k]
                    T = values("two")[:,main,i,i]
                    E = values("one")[:,main,i]
                    L = values("late")[:,main,i]
                    # Exact identity for the difference of two products, using
                    # midpoint derivatives. This is full minus deleted, before centering.
                    v = T-t2[0] - (l[0]+l[winner+1])/2*(E-e[0]) - (e[0]+e[winner+1])/2*(L-l[0])
                    h = q*v.real.sum(axis=1)/(D-den[winner])
                    check(np.isclose(h.sum(),delta[winner],rtol=1e-9,atol=1e-10), "chain decomposition")
                    # Allocate the jackknife centering correction by within-orbit physical mass.
                    p = q/den[winner]
                    z = -np.sqrt(63/64)*(h - p*delta.mean())
                    check(np.isclose(z.sum(),f_jk[winner],rtol=1e-9,atol=1e-10), "factor decomposition")
                    g = int(np.argmax(abs(h)))
                    lead = dict(method=method,mode=mode,chain=winner,jk_se=np.linalg.norm(f_jk),
                                jk_factor=f_jk[winner],peak_share=share[winner],top3_share=np.sort(share)[-3:].sum(),
                                delta=delta[winner],shift=g,shift_delta=h[g],shift_factor=z[g],
                                shift_abs_share=abs(h[g])/np.sum(abs(h)), shift_h2_share=h[g]**2/(h@h),
                                shift_physical_share=p[g],shift_fraction=np.exp(raw["log0"][g]-raw["logW"][g]),
                                orientation0_share=p[0],original_shift_delta=h[0],peak_physical_share=p.max())
                    leading.append(lead)
                    for k in range(len(h)):
                        terms.append(dict(method=method,mode=mode,chain=winner,shift=k,physical_share=p[k],
                                          shift_delta=h[k],shift_factor=z[k],shift_abs_share=abs(h[k])/np.sum(abs(h)),
                                          shift_h2_share=h[k]**2/(h@h)))
    write(output/"influence.csv",all_chains)
    write(output/"leaders.csv",leading)
    write(output/"shifts.csv",terms)


influence()
with (output/"check.json").open("x") as f:
    json.dump(exact_matrix(),f,allow_nan=False,indent=2)
