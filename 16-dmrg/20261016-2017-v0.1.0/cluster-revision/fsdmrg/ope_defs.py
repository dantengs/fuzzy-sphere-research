"""Tcc OPE conventions (src/ope.jl, src/ope3.jl, integer sector (s_A,s_B)=(0,0), raw states).

States (all S=0, Lz=0, s_A=s_B=0): vacuum 0, phi = lowest C2=2, T = lowest C2=5, S = second C2=0.
Operators: n0 = rank-0 Gamma^2 density = c (N_A - N_B) (overall factor irrelevant),
           Q_G = Tcc tensor insertion (exported Terms, traceless; overall factor irrelevant).
Signs (Tcc anchors): phi so that <phi|n0|0> > 0; S so that <phi|n0|S> > 0; T so that Z_T=<T|Q|0> > 0.
"""
from __future__ import annotations

import math

import numpy as np

from .model import Op, NF


def n0_op(nm: int) -> Op:
    op = Op()
    for m in range(nm):
        for f in range(NF):
            op.add_one(NF * m + f, NF * m + f, 1.0 if f in (0, 2) else -1.0)   # A=(1,3) minus B=(2,4)
    return op


ELEMENTS_P1 = [("phi", "n0", "vac"), ("phi", "n0", "S"), ("phi", "n0", "T"),
               ("T", "Q", "vac"), ("T", "Q", "T"), ("S", "Q", "T"), ("vac", "Q", "vac"), ("S", "Q", "S")]
ELEMENTS_P2 = ([("phi", "G0", "vac"), ("stress", "G2", "phi")] +
               [(x, f"B{c}{r}", "vac") for c in "dp" for (x, r) in (("S", 0), ("stress", 2))] +
               [(x, f"B{c}0", x) for c in "dp" for x in ("vac", "S", "T", "phi", "stress")])
# operator name -> exported Terms file stem (ops/<stem>_N<N>.txt), see scripts/export_ope2.jl
OP_FILES = {"Q": "qg", "G0": "gamma2_r0", "G2": "gamma2_r2", "Bd0": "singlet_r0_d", "Bp0": "singlet_r0_p",
            "Bd2": "singlet_r2_d", "Bp2": "singlet_r2_p"}


def coefficients(a: dict) -> dict:
    """a: matrix elements with keys like ('phi','n0','vac') meaning <phi|n0|vac> (real)."""
    sphi = np.sign(a[("phi", "n0", "vac")])
    nrm = abs(a[("phi", "n0", "vac")])
    out = {}
    if ("phi", "n0", "S") in a:
        sS = np.sign(sphi * a[("phi", "n0", "S")])            # makes <phi|n0|S> > 0
        out["phi_phi_S_Gamma2"] = abs(a[("phi", "n0", "S")]) / nrm
    if ("phi", "n0", "T") in a:
        out["phi_phi_T14_Gamma2"] = math.sqrt(5) / 2 * abs(a[("phi", "n0", "T")]) / nrm
    if ("T", "Q", "vac") in a:
        sT = np.sign(a[("T", "Q", "vac")])
        ZT = abs(a[("T", "Q", "vac")])
        if ("T", "Q", "T") in a:
            out["TTT_trace"] = a[("T", "Q", "T")] / (ZT * 3 / math.sqrt(20))
            out["TTT_isometric"] = out["TTT_trace"] * math.sqrt(27 / 20)
        if ("S", "Q", "T") in a and ("phi", "n0", "S") in a:
            out["STT_tensor_insertion"] = sS * sT * a[("S", "Q", "T")] / ZT
        out["Z_T_over_norm"] = ZT
    out.update(singlet_coefficients(a, sphi, sS if ("phi", "n0", "S") in a else None))
    if ("phi", "G0", "vac") in a and ("stress", "G2", "phi") in a:
        out["phi_phi_stress_canonical"] = math.sqrt(15 / 2) * abs(a[("stress", "G2", "phi")]) / abs(a[("phi", "G0", "vac")])
        out["phi_normalization_G0"] = abs(a[("phi", "G0", "vac")])
    return out


def singlet_coefficients(a: dict, sphi, sS) -> dict:
    """Tcc ope3 O_S route (frozen N11 calibration).  Candidates c in ('d','p') = (density^2, pair^2):
    rank-0 operator 'B<c>0', rank-2 (M=0) operator 'B<c>2'.  beta solves
    [p_st * <stress|B2|0>; p_S * a_S <S|B0|0>] beta = [0, 1];  O_S = sum_c beta_c B<c>0;
    lambda_XYS = (<X|O_S|X> - <0|O_S|0>) / Z_S with Z_S = a_S <S|O_S|0> = +-1."""
    keys = [("S", "Bd0", "vac"), ("S", "Bp0", "vac"), ("stress", "Bd2", "vac"), ("stress", "Bp2", "vac")]
    if sS is None or not all(k in a for k in keys):
        return {}
    st = np.array([a[("stress", "Bd2", "vac")], a[("stress", "Bp2", "vac")]])
    Sr = sS * np.array([a[("S", "Bd0", "vac")], a[("S", "Bp0", "vac")]])
    rs = np.sign(st[0]) * st; rS = np.sign(Sr[0]) * Sr
    R = np.array([rs, rS]); beta = np.linalg.solve(R, [0.0, 1.0])
    z = float(Sr @ beta)
    ex = lambda x: beta[0] * a[(x, "Bd0", x)] + beta[1] * a[(x, "Bp0", x)]
    v0 = ex("vac")
    out = {"beta_d": float(beta[0]), "beta_p": float(beta[1]), "Z_S_raw": z, "vacuum_expectation_Os": float(v0),
           "stress_null_residual": float(abs(rs @ beta) / (np.linalg.norm(rs) * np.linalg.norm(beta))), "cond_R": float(np.linalg.cond(R))}
    for name, x in (("phi_phi_S_Os", "phi"), ("SSS", "S"), ("STT_singlet_insertion", "T"), ("stress_S_stress_rank0", "stress")):
        if (x, "Bd0", x) in a and (x, "Bp0", x) in a:
            out[name] = float((ex(x) - v0) / z)
    return out
