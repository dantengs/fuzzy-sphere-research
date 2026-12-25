"""FS (blind v0.3.0, lambda_iso canonical-I) -> autoboot AutoEqu_O5_VST convention, independent derivation.

Group factor (verified on all 30 VBlock and 30 VBlock$Single equations, see cross_derive.py / single_check.py):
    lambda_boot = lambda_3j / (d1 d2 d3)^(1/4),   lambda_3j = sqrt(d_Z) lambda_iso(X (x) ins -> Z)
 => G = (d_Z / (d_X d_ins))^(1/4)
Spin factor (scalar_blocks_mod, (4r)^Delta prefactor, diagonal leading z^Delta):  h_l = sqrt(l!/(2l-1)!!)
"""
import csv, math, sys
import numpy as np

D = {'1': 1, '5': 5, '10': 10, '14': 14, '30': 30, '35': 35, '35p': 35, '55': 55, '81': 81}
ROUTE = {'phi': ('v', '5'), 'S': ('s', '1'), 'T': ('t', '14')}
EXT = {'T0041': 'v', 'T0002': 's', 'T0085': 't'}
EXTREP = {'v': '5', 's': '1', 't': '14'}
ABNAME = {'1': 'S', '5': 'V', '10': 'A', '14': 'T', '30': '50', '35': '64', '35p': 'S84', '55': 'S105', '81': '175'}
CANON = [('v', 'v'), ('s', 's'), ('t', 't'), ('s', 't'), ('s', 'v'), ('t', 'v')]


def canon(x, y):
    return (x, y) if (x, y) in CANON else (y, x)


def rep_of(name):
    r = name.split('|')[0]
    return r


def G(dX, dins, dZ):
    return (dZ / (dX * dins)) ** 0.25


def main(curves, tracks, out):
    tr = {r['track_id']: r for r in csv.DictReader(open(tracks))}
    rows = []
    for c in csv.DictReader(open(curves)):
        ins, insrep = ROUTE[c['route']]
        X, Z = c['X_track'], c['Z_track']
        xr, zr = rep_of(c['X_blind_name']), rep_of(c['Z_blind_name'])
        xL, zL = int(c['X_blind_name'].split('|')[1][1:]), int(c['Z_blind_name'].split('|')[1][1:])
        if X in EXT and Z in EXT:
            kind = 'scalar_triple'
            ops = sorted([ins, EXT[X], EXT[Z]])
            beta = 'beta[' + ','.join(ops) + '] (VBlock$Single)'
            ell = 0; O = None
        elif X in EXT or Z in EXT:
            kind = 'exchange'
            ext2 = EXT[X] if X in EXT else EXT[Z]
            O = Z if X in EXT else X
            Oname = c['Z_blind_name'] if X in EXT else c['X_blind_name']
            Orep = rep_of(Oname); ell = zL if X in EXT else xL
            a, b = canon(ins, ext2)
            if Orep not in ABNAME:
                continue
            beta = f'beta[{a},{b},{ABNAME[Orep]}({"+" if ell % 2 == 0 else "-"})] l={ell}'
        else:
            continue
        g = G(D[xr], D[insrep], D[zr])
        s = math.sqrt(math.factorial(ell) / math.prod(range(1, 2 * ell, 2)))
        lam = c['iso_intercept']; err = c['iso_err_main']; errm = c['iso_err_with_model']
        f = lambda v: (float(v) * g * s) if v not in ('', None) else None
        rows.append(dict(route=c['route'], rank=c['rank'], X=c['X_blind_name'], Z=c['Z_blind_name'],
                         X_Delta=tr[X]['fit_intercept'], Z_Delta=tr[Z]['fit_intercept'], kind=kind, beta=beta, ell=ell,
                         group_factor=g, spin_factor=s, total_factor=g * s, phase=c['phase_convention'],
                         lambda_iso=lam, lambda_iso_err=err, lambda_iso_err_with_model=errm,
                         lambda_boot=f(lam), lambda_boot_err=(abs(float(err)) * g * s if err else None),
                         lambda_boot_err_with_model=(abs(float(errm)) * g * s if errm else None),
                         physical_status=c['physical_status'], source=c['source'], Ns=c['Ns']))
    keys = list(rows[0].keys())
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, keys); w.writeheader(); w.writerows(rows)
    print(len(rows), 'rows ->', out)
    return rows


if __name__ == '__main__':
    main(*sys.argv[1:4])
