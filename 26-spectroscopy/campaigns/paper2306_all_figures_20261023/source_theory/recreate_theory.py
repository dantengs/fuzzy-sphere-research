"""Own analytical redraws and SO(5) character calculations for arXiv:2306.16435v3.

Run with Python + numpy/matplotlib/scienceplots/Pillow. No ED data are used.
Figure 1: conceptual geometry/flow, no quantitative beta-function model.
Figure 2: leading-order Eqs (13),(15),(17), explicit initial conditions.
Table IV: computed representation-ring characters, not transcribed numerics.
"""
from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import platform
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import matplotlib
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
import paper_style as style
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Rectangle
from PIL import Image

style.configure()
matplotlib.rcParams.update({"figure.facecolor": "white", "axes.facecolor": "white"})
RED = "#B94F55"
INK = "#252525"
GREY = "#999999"


def dump_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def label(ax, letter, x=-0.07, y=1.03):
    ax.text(x, y, letter, transform=ax.transAxes, fontweight="bold", fontsize=10,
            ha="left", va="top")


def arrow(ax, x0, x1, y=0, color=INK, lw=.95, scale=8):
    ax.annotate("", xy=(x1, y), xytext=(x0, y),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw,
                                shrinkA=0, shrinkB=0, mutation_scale=scale))


def figure1():
    fig = plt.figure(figsize=(7.1, 2.75))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.1, 2.25],
                          left=.045, right=.985, bottom=.16, top=.91, wspace=.25)
    ax = fig.add_subplot(gs[0, 0])
    ax.set_aspect("equal")
    ax.set(xlim=(-1.3, 1.3), ylim=(-1.3, 1.3))
    ax.axis("off")
    label(ax, "a", -.02, 1.06)
    # The dashed curves are geometric latitude guides, not orbital density data.
    ax.add_patch(Circle((0, 0), 1, facecolor="none", edgecolor=INK, lw=.9))
    for z in [-.72, -.38, 0, .38, .72]:
        radius = math.sqrt(1-z*z)
        ax.add_patch(Ellipse((0, z*.83), 2*radius, .29*radius, facecolor="none",
                             edgecolor=INK, lw=.6, ls=(0, (3, 3))))
    ax.plot(0, 0, marker="*", color=RED, ms=8, mec=RED, mew=.4)
    ax.annotate(r"$4\pi s$", xy=(0, 0), xytext=(.28, .12), color=RED, fontsize=10,
                bbox=dict(facecolor="white", edgecolor="none", pad=.3))
    ax.text(.53, .94, "LLL", fontsize=10)
    ax.text(0, -1.22, r"$N_{\rm orb}=2s+1$", ha="center", fontsize=10)

    bx = fig.add_subplot(gs[0, 1])
    bx.set(xlim=(-.22, 4.05), ylim=(-.49, 2.65))
    bx.axis("off")
    label(bx, "b", -.045, 1.06)
    xA, xB, xC, xD = .35, 1.65, 2.8, 2.25
    ys = [2.05, .99, -.03]
    for y, title in zip(ys, [r"i. $N>N_c$", r"ii. $N=N_c$", r"iii. $N<N_c$"]):
        bx.plot([-.04, 3.86], [y, y], color=INK, lw=.8)
        bx.text(-.04, y+.27, title, fontsize=9)
        bx.plot(xA, y, marker="o", mfc="white", mec=RED, mew=.85, ms=5.2, zorder=4)
        bx.text(xA, y-.29, r"$A$", color=RED, ha="center", fontsize=10)
    for x, name in [(xB, "B"), (xC, "C")]:
        bx.plot(x, ys[0], "o", color=RED, ms=4.6, mec="white", mew=.45, zorder=4)
        bx.text(x, ys[0]-.29, "$"+name+"$", color=RED, ha="center", fontsize=10)
    bx.plot(xD, ys[1], "o", color=RED, ms=4.8, mec="white", mew=.45, zorder=4)
    bx.text(xD, ys[1]-.29, r"$D$", color=RED, ha="center", fontsize=10)
    # i. beta<0 between A and B, beta>0 B-to-C, beta<0 above C.
    for start, end in [(1.30, .88), (1.96, 2.38), (3.58, 3.18)]:
        arrow(bx, start, end, ys[0])
    for start, end in [(1.29, .87), (3.55, 3.12)]:
        arrow(bx, start, end, ys[1])
    for start, end in [(1.29, .87), (2.48, 2.18), (3.55, 3.12)]:
        arrow(bx, start, end, ys[2])
    # Conjugate off-axis fixed points are indicated explicitly without invented data.
    bx.plot([xD, xD], [ys[2]-.29, ys[2]+.29], ls=":", lw=.65, color=GREY)
    bx.plot([xD, xD], [ys[2]-.21, ys[2]+.21], "o", color=RED, ms=4.6,
            mec="white", mew=.45, zorder=5)
    # Separate text glyphs avoid an Agg mathtext bounding-box issue for STIX Z_-.
    for delta, sign in [(.21,"+"),(-.21,"−")]:
        bx.text(xD+.13, ys[2]+delta, "Z", color=RED, fontsize=9,
                va="center", clip_on=False)
        bx.annotate(sign, xy=(xD+.13,ys[2]+delta), xytext=(5.5,-2.5),
                    textcoords="offset points", color=RED, fontsize=7,
                    va="center", clip_on=False)
    bx.text(2.9, .29, "walking", color=style.COLORS[8], ha="left", fontsize=9)
    bx.text(3.9, ys[2]-.17, r"$\mathrm{Re}$", ha="right", color=GREY, fontsize=8)
    bx.text(3.85, 2.43, r"$g\sim V/U$", ha="right", fontsize=10)
    fig.text(.5, .047, "Conceptual illustration; N labels flavor generalization, and Norb counts LLL orbitals.",
             ha="center", fontsize=8)
    style.save(fig, ROOT / "Figure01_conceptual")
    dump_json(ROOT / "Figure01_parameters.json", {
        "status": "source-grounded conceptual redraw; no numerical data",
        "source": "arXiv:2306.16435v3 Figure1, pp3-4, Eqs6,9",
        "setup": {"flux": "4*pi*s", "orbital_count": "2*s+1", "latitude_curves": "illustrative geometric guides"},
        "RG": {"A": "symmetry-breaking non-CFT fixed point",
               "B": "repulsive CFT", "C": "attractive CFT", "D": "merged CFT",
               "Z_plus_minus": "complex conjugate CFTs", "coordinate_positions": "arbitrary schematic units"},
        "N_semantics": "flavor generalization, not N_orb"})


def pseudo_q(q0, t, k=.2):
    return np.tan(np.arctan(q0) - k*np.asarray(t))


def real_q(q0, t, k=.5):
    # Real Mobius form avoids complex arctanh/coth branch conventions outside |q0|<1.
    a = np.tanh(k*np.asarray(t))
    return (q0+a)/(1+q0*a)


def figure2():
    q0_p = [-1., -.5, 0., .5, 1.]
    q0_r = [-1.1, -.55, 0., .55, 1.1]
    cols = [style.COLORS[n] for n in [5, 6, 7, 8, 9]]
    rr = np.geomspace(.2, 5, 501)
    t = np.log(rr)
    fig = plt.figure(figsize=(7.1, 4.35))
    gs = fig.add_gridspec(2, 2, height_ratios=[.95, 2.05], left=.105, right=.98,
                          bottom=.20, top=.89, hspace=.17, wspace=.33)
    fa = fig.add_subplot(gs[0, 0])
    fb = fig.add_subplot(gs[0, 1])
    ca = fig.add_subplot(gs[1, 0])
    cb = fig.add_subplot(gs[1, 1])
    arrow_rows, curve_rows = [], []
    for top, bot, qs, fn, k, name, mark in [(fa, ca, q0_p, pseudo_q, .2, "pseudo", "y"),
                                            (fb, cb, q0_r, real_q, .5, "real", "x")]:
        top.set(xlim=(-2.4, 2.4), ylim=(-1.15, 1.15))
        top.axis("off")
        top.plot([-2.35, 2.35], [0, 0], color=GREY, lw=.65)
        top.text(2.34, -.29, "$\\lambda/"+mark+"$", ha="right", fontsize=9)
        for q0, color in zip(qs, cols):
            q = fn(q0, t)
            ds = 3+2*k*q
            bot.plot(rr, ds, color=color, lw=1.05)
            for r in [.5, 2.]:
                qpos = float(fn(q0, math.log(r)))
                dq = -k*(qpos*qpos+1) if name == "pseudo" else k*(1-qpos*qpos)
                top.plot(qpos, 0, marker="<" if dq < 0 else ">", ms=6,
                         color=color, mec="none", zorder=3)
                arrow_rows.append({"scenario": name, "q0": q0, "R_over_R0": r,
                                   "lambda_over_scale": qpos, "d_q_d_log_R": dq})
            curve_rows.extend({"scenario": name, "q0": q0, "R_over_R0": float(r),
                               "lambda_over_scale": float(qi), "Delta_S": float(di),
                               "alpha": 1., "scale_y_or_x": k}
                              for r, qi, di in zip(rr, q, ds))
        bot.set_xscale("log")
        bot.set_xlim(.2, 5)
        bot.set_xticks([.2, .5, 1, 2, 5], labels=["0.2", "0.5", "1", "2", "5"])
        bot.set_xlabel(r"$R/R_0$")
        bot.set_ylabel(r"$\Delta_S$")
        for level in [3-2*k, 3, 3+2*k]:
            bot.axhline(level, color="#B8B8B8", lw=.5, zorder=0)
        bot.set_yticks([3-2*k, 3, 3+2*k],
                      labels=["$3-2\\alpha "+mark+"$", "$3$", "$3+2\\alpha "+mark+"$"])
    fa.plot([0, 0], [-.88, .88], marker="*", ls="none", color=RED, ms=9, mew=.4)
    fa.text(.13, .88, r"$+iy$", color=RED, fontsize=8, va="center")
    fa.text(.13, -.88, r"$-iy$", color=RED, fontsize=8, va="center")
    fb.plot([-1, 1], [0, 0], marker="*", ls="none", color=RED, ms=9, mew=.4)
    fb.text(-1, .44, r"$-x$", color=RED, fontsize=8, ha="center")
    fb.text(1, .44, r"$+x$", color=RED, fontsize=8, ha="center")
    ca.set_ylim(2.13, 3.87)
    cb.set_ylim(1.25, 4.75)
    for ax, letter in [(fa,"a"), (fb,"b"), (ca,"c"), (cb,"d")]:
        label(ax, letter, -.18 if ax in [ca,cb] else -.12, 1.02)
    fig.text(.30, .955, r"Pseudo-criticality: $\alpha y=0.2$", ha="center", fontsize=10)
    fig.text(.78, .955, r"Two real fixed points: $\alpha x=0.5$", ha="center", fontsize=10)
    fig.text(.5, .105, r"Initial $\lambda_0/y=(-1,-0.5,0,0.5,1)$;  $\lambda_0/x=(-1.1,-0.55,0,0.55,1.1)$.",
             ha="center", fontsize=8)
    fig.text(.5, .052, r"Analytical leading-order RG; arrows mark $R/R_0=0.5,2$; $\Delta_S=3+2\alpha\lambda$.",
             ha="center", fontsize=8)
    style.save(fig, ROOT / "Figure02_analytical")
    write_csv(ROOT / "Figure02_curves.csv", curve_rows)
    write_csv(ROOT / "Figure02_flow_arrows.csv", arrow_rows)
    # Independent differential equation checks, with an explicit centered step.
    h = 1e-5
    checks = {}
    for name, fn, qs, k in [("pseudo", pseudo_q, q0_p, .2), ("real", real_q, q0_r, .5)]:
        errs = []
        for q0 in qs:
            q = fn(q0, t)
            deriv = (fn(q0, t+h)-fn(q0,t-h))/(2*h)
            expected = -k*(q*q+1) if name=="pseudo" else k*(1-q*q)
            errs.append(float(np.max(abs(deriv-expected))))
        checks[name+"_max_ODE_absolute_residual"] = max(errs)
        checks[name+"_initial_condition_max_error"] = max(abs(float(fn(q, 0))-q) for q in qs)
    checks["real_fixed_points_stationary_max_error"] = max(
        float(np.max(abs(real_q(q,t)-q))) for q in [-1,1])
    checks["pseudo_all_curves_monotonic_decreasing"] = all(
        np.all(np.diff(pseudo_q(q,t)) < 0) for q in q0_p)
    checks["all_values_finite_on_domain"] = bool(all(
        np.all(np.isfinite(fn(q,t))) for fn,qs in [(pseudo_q,q0_p),(real_q,q0_r)] for q in qs))
    assert checks["pseudo_max_ODE_absolute_residual"] < 1e-7
    assert checks["real_max_ODE_absolute_residual"] < 1e-7
    assert checks["pseudo_all_curves_monotonic_decreasing"]
    assert checks["all_values_finite_on_domain"]
    dump_json(ROOT / "Figure02_parameters.json", {
        "status": "purely theoretical illustration, no ED data or fitted empirical parameters",
        "source": "arXiv:2306.16435v3 Figure2,p5; Eqs13,15,17 (Delta_S=3+2alpha lambda)",
        "alpha": 1., "y": .2, "x": .5,
        "pseudo_q0=lambda0/y": q0_p, "real_q0=lambda0/x": q0_r,
        "initial_condition_choice": "explicit illustrative choices, not digitized from the paper",
        "R_over_R0_domain": [.2,5], "log_spacing_points": 501,
        "flow_arrow_R_over_R0": [.5,2],
        "pseudo_solution": "q=tan(arctan(q0)-alpha*y*log(R/R0))",
        "real_solution": "q=(q0+tanh(alpha*x*log(R/R0)))/(1+q0*tanh(alpha*x*log(R/R0)))",
        "higher_order_terms": "omitted as in the leading-order illustration; not a physical fit",
        "color_semantics": "initial conditions; colors do not encode N_orb",
        "QA": checks})
    return checks


@dataclass
class MonomialRep:
    """A weight basis with signed-permutation actions of X1 and X2."""
    weights: list[tuple[int,int]]
    x1: list[tuple[int,int]]
    x2: list[tuple[int,int]]

    def character(self):
        d = Counter(self.weights)
        z = [i for i,w in enumerate(self.weights) if w==(0,0)]
        tr1 = sum(self.x1[i][1] for i in z if self.x1[i][0]==i)
        tr2 = sum(self.x2[i][1] for i in z if self.x2[i][0]==i)
        tr12 = 0
        for i in z:
            j,s2 = self.x2[i]
            k,s1 = self.x1[j]
            if k==i:
                tr12 += s1*s2
        return VirtualChar(d, [len(z),tr1,tr2,tr12])


@dataclass
class VirtualChar:
    weights: Counter
    zero_traces: list[int]

    def __sub__(self, other):
        w = self.weights.copy()
        w.subtract(other.weights)
        return VirtualChar(w,[a-b for a,b in zip(self.zero_traces,other.zero_traces)])

    def zero_x_multiplicities(self):
        d,t1,t2,t12 = self.zero_traces
        result = []
        for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]:
            n = d+a*t1+b*t2+a*b*t12
            assert n%4==0
            result.append(n//4)
        assert all(n>=0 for n in result)
        assert sum(result)==d
        return result


def symmetric_power(rep, k):
    n = len(rep.weights)
    basis = list(itertools.combinations_with_replacement(range(n),k))
    index = {b:i for i,b in enumerate(basis)}
    weights = [tuple(sum(rep.weights[i][j] for i in b) for j in range(2)) for b in basis]
    actions = []
    for op in [rep.x1,rep.x2]:
        arr=[]
        for b in basis:
            out=tuple(sorted(op[i][0] for i in b))
            arr.append((index[out],math.prod(op[i][1] for i in b)))
        actions.append(arr)
    return MonomialRep(weights,*actions)


def wedge2(rep):
    n=len(rep.weights)
    basis=list(itertools.combinations(range(n),2))
    index={b:i for i,b in enumerate(basis)}
    weights=[tuple(rep.weights[a][j]+rep.weights[b][j] for j in range(2)) for a,b in basis]
    actions=[]
    for op in [rep.x1,rep.x2]:
        arr=[]
        for a,b in basis:
            aa,sa=op[a]; bb,sb=op[b]
            perm_sign=1 if aa<bb else -1
            arr.append((index[tuple(sorted((aa,bb)))],sa*sb*perm_sign))
        actions.append(arr)
    return MonomialRep(weights,*actions)


def tensor(rep1,rep2):
    basis=list(itertools.product(range(len(rep1.weights)),range(len(rep2.weights))))
    index={b:i for i,b in enumerate(basis)}
    weights=[tuple(rep1.weights[a][j]+rep2.weights[b][j] for j in range(2)) for a,b in basis]
    actions=[]
    for op1,op2 in [(rep1.x1,rep2.x1),(rep1.x2,rep2.x2)]:
        arr=[]
        for a,b in basis:
            aa,sa=op1[a]; bb,sb=op2[b]
            arr.append((index[aa,bb],sa*sb))
        actions.append(arr)
    return MonomialRep(weights,*actions)


def group_table():
    # V=primitive wedge^2 fundamental Sp(2), with basis
    # [e1^e3-e2^e4,e1^e2,e1^e4,e2^e3,e3^e4].
    # Eq(A2): X1=J; X2=(12)(34). Overall fundamental sign cancels.
    V=MonomialRep([(0,0),(1,1),(1,-1),(-1,1),(-1,-1)],
                  [(0,1),(4,1),(3,1),(2,1),(1,1)],
                  [(0,-1),(1,-1),(3,1),(2,1),(4,-1)])
    J=np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
    swap=np.array([[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]])
    gamma_zero=np.diag([1,-1,1,-1])
    zero_bilinear_QA={"X1_plus_error":float(np.max(abs(J.T@gamma_zero@J-gamma_zero))),
                      "X2_minus_error":float(np.max(abs(swap.T@gamma_zero@swap+gamma_zero)))}
    assert max(zero_bilinear_QA.values())==0
    A=wedge2(V)
    syms={k:symmetric_power(V,k).character() for k in range(5)}
    chars={"1":syms[0],"5":syms[1],"10":A.character(),
           "14":syms[2]-syms[0],"30":syms[3]-syms[1],
           "35":tensor(V,A).character()-A.character()-V.character(),
           "35prime":symmetric_power(A,2).character()-syms[2]-syms[1],
           "55":syms[4]-syms[2]}
    irreps=[("1",[],[]), ("5",[1,1],[1]), ("10",[2],[1,1]),
            ("14",[2,2],[2]), ("30",[3,3],[3]), ("35",[3,1],[2,1]),
            ("35prime",[4],[2,2]), ("55",[4,4],[4])]
    sectors=[(0,0),(1,1),(2,0),(2,2),(3,1),(3,3),(4,0),(4,2),(4,4)]
    # Independently read published entries only for verification of the generated characters.
    source_weights={"1":[1,0,0,0,0,0,0,0,0],"5":[1,1,0,0,0,0,0,0,0],
        "10":[2,1,1,0,0,0,0,0,0],"14":[2,1,1,1,0,0,0,0,0],
        "30":[2,2,1,1,1,1,0,0,0],"35":[3,3,2,1,1,0,0,0,0],
        "35prime":[3,2,2,1,1,0,1,0,0],"55":[3,2,2,2,1,1,1,1,1]}
    source_x={"1":[1,0,0,0],"5":[0,0,1,0],"10":[0,1,0,1],
              "14":[2,0,0,0],"30":[0,0,2,0],"35":[0,1,1,1],
              "35prime":[2,0,1,0],"55":[3,0,0,0]}
    rows=[]
    fullweights=[]
    comparisons=[]
    for name,sp,so in irreps:
        ch=chars[name]
        assert all(v>=0 for v in ch.weights.values())
        dimension=sum(ch.weights.values())
        l1=so[0] if so else 0
        l2=so[1] if len(so)>1 else 0
        weyldim=(2*l1+3)*(2*l2+1)*(l1-l2+1)*(l1+l2+2)//6
        assert dimension==int(name.replace("prime",""))==weyldim
        c2=(l1*(l1+3)+l2*(l2+1))//2
        wm=[ch.weights.get(w,0) for w in sectors]
        xm=ch.zero_x_multiplicities()
        swapped=[xm[0],xm[2],xm[1],xm[3]]
        assert wm==source_weights[name], (name,wm,source_weights[name])
        assert swapped==source_x[name], (name,xm,source_x[name])
        row={"irrep":name,"dimension":dimension,"Sp2_Young_rows":";".join(map(str,sp)),
             "SO5_Young_rows":";".join(map(str,so)),"C2":c2}
        row.update({f"weight_{a}_{b}":n for (a,b),n in zip(sectors,wm)})
        row.update({f"X1_{a}_X2_{b}":n for (a,b),n in zip([("+","+"),("+","-"),("-","+"),("-","-")],xm)})
        rows.append(row)
        fullweights.extend({"irrep":name,"sigma1":a,"sigma2":b,"multiplicity":n}
                           for (a,b),n in sorted(ch.weights.items()) if n)
        comparisons.append({"irrep":name,"computed_EqA2_X":xm,"published_TableIV_X":source_x[name],
                            "computed_after_swap_X1_X2":swapped,"weights_match_source":wm==source_weights[name],
                            "published_X_matches_after_swap":swapped==source_x[name],
                            "zero_weight_traces_identity_X1_X2_X1X2":ch.zero_traces})
    write_csv(ROOT/"TableIV_group_theory.csv",rows)
    write_csv(ROOT/"TableIV_all_weights.csv",fullweights)
    dump_json(ROOT/"TableIV_derivation_and_comparison.json",{
        "status":"own exact representation-theory calculation, no ED data",
        "basis_vector":"primitive wedge^2 of Sp(2) fundamental: e1^e3-e2^e4,e1^e2,e1^e4,e2^e3,e3^e4",
        "fundamental_Cartan_weights":[[1,0],[0,1],[-1,0],[0,-1]],
        "EqA2_X1":"J: e1->-e3,e2->-e4,e3->e1,e4->e2",
        "EqA2_X2":"swap e1<->e2,e3<->e4",
        "irrep_character_construction":{
            "1":"Sym^0 V","5":"V","10":"wedge^2 V","14":"Sym^2 V - 1",
            "30":"Sym^3 V - V","35":"V tensor wedge^2 V - wedge^2 V - V",
            "35prime":"Sym^2(wedge^2 V)-Sym^2 V-V","55":"Sym^4 V-Sym^2 V"},
        "SO5_dimension":"(2*l1+3)*(2*l2+1)*(l1-l2+1)*(l1+l2+2)/6",
        "Casimir_paper_normalization":"[l1(l1+3)+l2(l2+1)]/2",
        "X_projector":"m(e1,e2)=[tr1+e1*trX1+e2*trX2+e1*e2*trX1X2]/4 on zero Cartan-weight space",
        "source_convention_issue":"Published multiplicities agree after a global X1<->X2 exchange relative to EqA2; delivered main table follows explicit EqA2.",
        "independent_bilinear_check": {"gamma_zero":"diag(1,-1,1,-1)",
                                      "definition":"J.T gamma_zero J=+gamma_zero; swap.T gamma_zero swap=-gamma_zero",
                                      "absolute_residuals":zero_bilinear_QA},
        "checks":comparisons})
    plot_group_table(rows,irreps,sectors)
    return {"rows":len(rows),"all_dimensions_verified":True,"all_weights_match_published":True,
            "published_X_columns_match_after_global_X1_X2_swap":True}


def draw_young(ax, cx, cy, partition, box=.15):
    if not partition:
        ax.text(cx,cy,r"$\varnothing$",ha="center",va="center",fontsize=8)
        return
    w=max(partition)*box
    h=len(partition)*box
    for row,count in enumerate(partition):
        for col in range(count):
            ax.add_patch(Rectangle((cx-w/2+col*box,cy+h/2-(row+1)*box),box,box,
                                    fill=False,edgecolor=INK,lw=.5))


def plot_group_table(rows,irreps,sectors):
    fig,ax=plt.subplots(figsize=(7.6,3.12))
    fig.subplots_adjust(left=.025,right=.985,bottom=.19,top=.86)
    ax.set(xlim=(0,16.8),ylim=(-.15,5.12))
    ax.axis("off")
    pos=[.35,1.25,2.25,3.08]+list(np.linspace(4.05,11.25,9))+list(np.linspace(12.25,16.15,4))
    ax.hlines([5.02,4.91,4.12,.01,-.1],0,16.75,color=INK,lw=[.65,.4,.4,.4,.65])
    ax.vlines([3.53,11.78],-.1,4.91,color=INK,lw=.4)
    ax.text(pos[0],4.48,"rep.",ha="center",va="center",fontsize=8)
    ax.text((pos[1]+pos[2])/2,4.70,"Young diagram",ha="center",va="center",fontsize=8)
    ax.text(pos[1],4.30,"Sp(2)",ha="center",va="center",fontsize=8)
    ax.text(pos[2],4.30,"SO(5)",ha="center",va="center",fontsize=8)
    ax.text(pos[3],4.48,r"$C_2$",ha="center",va="center",fontsize=9)
    ax.text((pos[4]+pos[12])/2,4.70,r"Multiplicity in sector $(\sigma_1,\sigma_2)$",
            ha="center",va="center",fontsize=8)
    ax.text((pos[13]+pos[-1])/2,4.70,r"$(\sigma_1,\sigma_2)=(0,0)$",
            ha="center",va="center",fontsize=8)
    for x,w in zip(pos[4:13],sectors):
        ax.text(x,4.30,f"({w[0]},{w[1]})",ha="center",va="center",fontsize=7.7)
    for x,txt in zip(pos[13:],[r"$(+,+)$",r"$(+,-)$",r"$(-,+)$",r"$(-,-)$"]):
        ax.text(x,4.30,txt,ha="center",va="center",fontsize=8)
    for i,(row,(_,sp,so)) in enumerate(zip(rows,irreps)):
        y=3.87-i*.51
        name=r"$35^{\prime}$" if row["irrep"]=="35prime" else row["irrep"]
        ax.text(pos[0],y,name,ha="center",va="center",fontsize=9,fontweight="bold")
        draw_young(ax,pos[1],y,sp)
        draw_young(ax,pos[2],y,so)
        ax.text(pos[3],y,str(row["C2"]),ha="center",va="center",fontsize=9)
        vals=[row[f"weight_{a}_{b}"] for a,b in sectors]
        vals += [row[f"X1_{a}_X2_{b}"] for a,b in [("+","+"),("+","-"),("-","+"),("-","-")]]
        for x,v in zip(pos[4:],vals):
            if v:
                ax.text(x,y,str(v),ha="center",va="center",fontsize=9)
    fig.text(.5,.955,"Table IV: SO(5) / Sp(2) representation theory",ha="center",fontsize=11)
    fig.text(.5,.115,r"Exact character calculation; $X_1=J$, $X_2=(12)(34)$ as in Eq. (A2); blank cells are zero.",
             ha="center",fontsize=8)
    fig.text(.5,.06,r"Published multiplicities agree after a global $X_1\leftrightarrow X_2$ exchange relative to Eq. (A2).",
             ha="center",fontsize=8)
    style.save(fig,ROOT/"TableIV_group_theory_EqA2")


def export_manifest(qa):
    outputs=[]
    for stem in ["Figure01_conceptual","Figure02_analytical","TableIV_group_theory_EqA2"]:
        for ext in ["pdf","svg","png"]:
            path=ROOT/(stem+"."+ext)
            out={"file":path.name,"bytes":path.stat().st_size,
                 "sha256":hashlib.sha256(path.read_bytes()).hexdigest()}
            if ext=="png":
                with Image.open(path) as im:
                    out.update({"pixels":list(im.size),"mode":im.mode,"dpi":list(im.info.get("dpi",()))})
                    out["alpha_opaque"] = im.mode!="RGBA" or im.getchannel("A").getextrema()==(255,255)
            outputs.append(out)
    dump_json(ROOT/"theory_manifest.json",{
        "source_pdf_sha256":"76e1516018ea597f24b85264c1d2be481eba0b918e3bf88f8bf9fe7abe7d048b",
        "source_version":"arXiv:2306.16435v3", "created_date":"2026-10-23",
        "python":platform.python_version(),"numpy":np.__version__,"matplotlib":matplotlib.__version__,
        "fonts":{"family":"STIXGeneral","math":"STIX","PDF_type":42,"SVG_text":"editable; font not embedded"},
        "scope":"general scientific redraw; no journal-submission compliance claim",
        "workflow_reference":"Kassis T, Agarwal V, He Y, Patel D, Brueckner AM (2026). Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. arXiv:2609.00065, current record v2 checked2026-10-23. https://doi.org/10.48550/arXiv.2609.00065",
        "QA":qa,"outputs":outputs})


def main():
    figure1()
    qa={"Figure2":figure2(),"TableIV":group_table()}
    export_manifest(qa)
    print(json.dumps(qa,indent=2))


if __name__=="__main__":
    main()
