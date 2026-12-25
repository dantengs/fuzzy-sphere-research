"""Derive {v,s,t} crossing equations in convention U and compare with autoboot AutoEqu_O5_VST.txt."""
import itertools, sys
import numpy as np
import sympy as sp
from so5_cross import build_cg, DIM
from parse_autoeq import load, to_dict

CANON = [('v', 'v'), ('s', 's'), ('t', 't'), ('s', 't'), ('s', 'v'), ('t', 'v')]
CG = build_cg()
DR = {'1': 1, '5': 5, '10': 10, '14': 14, '30': 30, '35': 35, '35p': 35, '55': 55, '81': 81}


def pair_cg(x, y):
    """returns dict rep -> (C[x,y,e], reversed?)"""
    out = {}
    if (x, y) in CANON:
        for (a, b, r), C in CG.items():
            if (a, b) == (x, y):
                out[r] = (C, False)
    else:
        for (a, b, r), C in CG.items():
            if (a, b) == (y, x):
                out[r] = (np.transpose(C, (1, 0, 2)), True)
    return out


def canon(x, y):
    return (x, y) if (x, y) in CANON else (y, x)


def parities(x, y, C):
    if x == y:
        sw = np.transpose(C, (1, 0, 2))
        return [1] if np.allclose(sw, C) else [-1]
    return [1, -1]


def channel_terms(i, j, k, l):
    """s-channel terms of <i j k l>: list of (key, tensor) with key=(rep,p,beta1,beta2,sign)"""
    terms = []
    A, B = pair_cg(i, j), pair_cg(k, l)
    for r in A:
        if r not in B:
            continue
        C1, rev1 = A[r]; C2, rev2 = B[r]
        for p in set(parities(i, j, C1)) & set(parities(k, l, C2)):
            sgn = (p if rev1 else 1) * (p if rev2 else 1)
            W = sgn * np.einsum('abe,cde->abcd', C1, C2)
            b1 = (canon(i, j), r, p); b2 = (canon(k, l), r, p)
            terms.append(((r, p) + tuple(sorted([b1, b2])), W))
    if i == j and k == l:
        W = np.einsum('ab,cd->abcd', np.eye(DIM[i]), np.eye(DIM[k]))
        terms.append((('Id',), W))
    return terms


def equations(order):
    i, j, k, l = order
    lab_s = ''.join(order); lab_t = ''.join((k, j, i, l))
    s_terms = channel_terms(i, j, k, l)
    t_terms = [(key, np.transpose(W, (2, 1, 0, 3))) for key, W in channel_terms(k, j, i, l)]  # W'[c,b,a,d] -> [a,b,c,d]
    rows = []
    for FH, tsign in (('F', 1), ('H', -1)):
        cols, mats = [], []
        for key, W in s_terms:
            cols.append((FH, lab_s) + key); mats.append(W.ravel())
        for key, W in t_terms:
            cols.append((FH, lab_t) + key); mats.append(tsign * W.ravel())
        M = np.array(mats).T
        # merge duplicate column keys
        uk = sorted(set(cols), key=str)
        Mm = np.zeros((M.shape[0], len(uk)))
        for c, colkey in enumerate(cols):
            Mm[:, uk.index(colkey)] += M[:, c]
        u, s, vt = np.linalg.svd(Mm, full_matrices=False)
        for v in vt[s > 1e-9 * s.max()]:
            rows.append(dict(zip(uk, v)))
    return rows


REPMAP_FIXED = {'S': '1', 'T': '14', 'A': '10', 'V': '5', '175': '81'}


def autoboot_rows(path, repmap):
    d = to_dict(load(path))
    vb = to_dict(d['VBlock']); basis = to_dict(d['VBlock$OPEBasis'])
    ident = d['VBlock$Identity']
    neq = len(ident)
    rows = [dict() for _ in range(neq)]
    for opkey, eqs in vb.items():
        name, p = opkey[2][1], int(opkey[2][3])
        r = repmap[name]
        bl = []
        for b in basis[opkey]:
            args = b[1][2]
            x, y = args[0][2][0], args[1][2][0]
            bl.append((canon(x, y), r, p))
        for e, mat in enumerate(eqs):
            m = mat[0] if (isinstance(mat, list) and len(mat) == 1 and isinstance(mat[0], list)) else mat
            if not isinstance(m[0], list):
                m = [m]
            for a in range(len(m)):
                for b in range(len(m)):
                    ex = sp.nsimplify(m[a][b]) if not isinstance(m[a][b], sp.Basic) else m[a][b]
                    if ex == 0:
                        continue
                    for sym in ex.free_symbols:
                        FH, lab = str(sym).split('|')
                        coef = complex(sp.N(ex.coeff(sym))).real
                        key = (FH, lab, r, p) + tuple(sorted([bl[a], bl[b]]))
                        rows[e][key] = rows[e].get(key, 0) + coef
    for e, it in enumerate(ident):
        ex = it[0]
        if ex == 0:
            continue
        for sym in ex.free_symbols:
            FH, lab, _ = str(sym).split('|')
            rows[e][(FH[0], lab, 'Id')] = float(ex.coeff(sym))
    return rows


def c_hyp(beta):
    (x, y), r, p = beta
    return (DR[r] / (DIM[x] * DIM[y])) ** 0.25


def to_U(row, cfun):
    out = {}
    for k, v in row.items():
        if k[2] == 'Id':
            out[k] = v
        else:
            out[k] = v * cfun(k[4]) * cfun(k[5])
    return out


def mine_all(labels):
    rows = []
    for lab in labels:
        rows += equations(tuple(lab))
    return rows


def residuals(auto, mine):
    keys = sorted(set().union(*[r.keys() for r in mine]) | set().union(*[r.keys() for r in auto]), key=str)
    ix = {k: n for n, k in enumerate(keys)}
    Mm = np.zeros((len(mine), len(keys)))
    for n, r in enumerate(mine):
        for k, v in r.items(): Mm[n, ix[k]] = v
    u, s, vt = np.linalg.svd(Mm, full_matrices=False)
    Q = vt[s > 1e-9 * s.max()]
    res = []
    for r in auto:
        a = np.zeros(len(keys))
        for k, v in r.items(): a[ix[k]] = v
        if not np.any(a):
            res.append(None); continue
        rr = a - Q.T @ (Q @ a)
        missing = [k for k in r if not any(k in m for m in mine)]
        res.append((np.linalg.norm(rr) / np.linalg.norm(a), missing))
    return res, Q, keys


if __name__ == '__main__':
    path = '/mnt/research/inputs/vst_mixing/AutoEqu_O5_VST.txt'
    labels = ['vvvv', 'ssvv', 'vssv', 'vsvs', 'stvv', 'vtsv', 'vsvt', 'ttvv', 'vttv', 'vtvt', 'ssss', 'sstt', 'tsst', 'tsts', 'tstt', 'tttt']
    mine = mine_all(labels)
    print('my equations:', len(mine))
    for a50, a84 in itertools.product([('30', '35'), ('35', '30')], [('35p', '55'), ('55', '35p')]):
        rm = dict(REPMAP_FIXED); rm['50'], rm['64'] = a50; rm['S84'], rm['S105'] = a84
        auto = [to_U(r, c_hyp) for r in autoboot_rows(path, rm)]
        res, Q, keys = residuals(auto, mine)
        print(rm['50'], rm['64'], rm['S84'], rm['S105'], ['%.2e' % x[0] if x else '-' for x in res])
