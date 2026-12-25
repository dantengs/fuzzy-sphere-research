"""Occupancy-basis audit of partial symmetry leakage. N=6, open first stage only."""
import csv
import hashlib
import math
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.sparse import eye

from fsdmrg import ab, checkpoint, ed, verify_state
from fsdmrg.run import op_builders
from labels import impurities, QUANTA
from report import check, load, write
from uncut import expand_uncut
from moments import estimate


def project(op, shift, gap, x):
    """Chebyshev filter with value 1 on the floor and <=1e-15 on [gap, high]."""
    a = op - shift*eye(op.shape[0], format="csr")
    high = float(np.max(np.abs(a).sum(axis=1))) * (1.+1e-12)
    check(high > gap, "unexpected spectral width")
    t = (high+gap)/(high-gap)
    degree = math.ceil(math.acosh(1e15)/math.acosh(t))
    transform = lambda v: t*v - (2./(high-gap))*(a @ v)
    old, now = x, transform(x)
    for _ in range(1, degree):
        old, now = now, 2*transform(now)-old
    print("FILTER", shift, gap, high, degree)
    return now/math.cosh(degree*math.acosh(t))


def stage(d, path, states, source, index, generation=1, keep=None):
    data = load(path/"result.json")
    ident, row = data["identity"], data["records"][generation-1]
    check(ident["source"] == source and ident["config"]["N"] == 6
          and row["M"] == {1:256, 3:1200}[generation], "wrong case")
    src = path/"checkpoints"/f"generation_{generation:08d}"
    with TemporaryDirectory(prefix="probe-gen-") as tmp:
        shutil.copytree(src, Path(tmp)/src.name)
        ket, progress = checkpoint.restore(d, Path(tmp), ident, 1)
        check(progress["records"] == data["records"][:generation], "wrong generation")
        if keep is not None:
            copy = d.copy_mps(ket, tag=f"OV{index}")
            keep.append(d.adjust_mps(copy, dot=1)[0])
        # Compare default movement and the unlimited path used by verify_reduced.
        # Re-associating J across bonds can require more directions than the state held.
        target = (12, *ident["sector"])
        old = verify_state._expand(d, ket, f"OLD{index}", states, target)
        x = expand_uncut(d, ket, f"NEW{index}", states, target)
    norms = dict(norm_old=float(np.linalg.norm(old)), norm_new=float(np.linalg.norm(x)),
                 distance=float(np.linalg.norm(old-x)))
    print("EXPAND", ident["run"], norms, flush=True)
    return x/norms["norm_new"], row, ident, norms, old/norms["norm_old"]


def run(root, role):
    files = sorted(root.glob(f"matched-*-{role}-*"))
    paths = [p for p in files if p.is_dir()]
    source = hashlib.sha256((root/"inputs.sha256").read_bytes()).hexdigest()
    check(len(paths) == (8 if role == "T" else 4), "missing run")
    name = {"J": "current", "T": "stress"}[role]
    ell, c, _ = QUANTA[name]
    sector = (0, 0, 4) if role == "T" else (2, 0, 2)
    basis = ed.sector_states(6, (12, sector[2], sector[0], sector[1]))
    with TemporaryDirectory(prefix="probe-scratch-") as scratch:
        d = ab.make_driver(6, *sector, scratch=scratch, n_threads=2, stack_mem=1 << 30,
                           n_mkl_threads=1)
        data = [stage(d, p, basis, source, i) for i, p in enumerate(paths)]
    g = data[0][2]["config"]["g"]
    check(all(r["config"]["g"] == g and r["target"] == name for _, _, r, _, _ in data),
          "wrong coupling or state")
    with Path("v0.4.0/results_cluster/small_convergence/reference.csv").open() as f:
        ref, = [r for r in csv.DictReader(f) if r["N"] == "6" and float(r["g"]) == g]
    target = float(ref["E_J" if role == "J" else "E_stress"])
    builders = op_builders(6, g)
    h, l2, c2 = (ed.matrix(builders[k](), basis) for k in ("H", "L2", "C2"))
    x = np.column_stack([item[0] for item in data])
    angular = project(l2, ell*(ell+1), 2*(ell+1), x)
    # In the full magnetic sector, J can also see the C2=5 tensor.
    # Use gap 2 for the Fock projection, gap 3 only for the AB bound.
    internal, joint = np.hsplit(project(c2, c, 2., np.column_stack([x, angular])), 2)
    out, diagnostics = [], []
    combined = h + l2
    for i, (v, row, ident, norms, old) in enumerate(data):
        e, z, k = [float(v @ (op @ v)) for op in (h, l2, c2)]
        check(max(abs(e-row["energies"][0]), abs(z-row["L2"][0]), abs(k-row["C2"][0]))
              < 1e-8, "independent expectation mismatch")
        bound = impurities(name, z, k, float(np.linalg.norm(h @ v-e*v)))
        result = dict(run=ident["run"], raw_error=e-target, bound_e=bound["shift"],
                      **norms, old_shift=float(old @ (h @ old))-e,
                      new_shift=e-row["energies"][0])
        for tag, y in (("internal",internal[:,i]), ("angular",angular[:,i]), ("union",joint[:,i])):
            defect = float(np.linalg.norm(v-y)**2)
            check(defect < bound[tag]+1e-10 and abs(float(y @ (v-y))) < 1e-10,
                  "invalid projector or leakage")
            if tag != "internal":
                check(np.linalg.norm(l2 @ y-ell*(ell+1)*y) < 1e-8, "label L")
            if tag != "angular":
                check(np.linalg.norm(c2 @ y-c*y) < 1e-8, "label C")
            ep = float(y @ (h @ y)/(y @ y))
            result.update({tag: defect, tag+"_bound":bound[tag], tag+"_error":ep-target})
        check(abs(ep-e) < bound["shift"]+1e-10 and ep > target-1e-8, "projected energy")
        out.append(result)
        # Verify the moment inequalities against the explicit angular projection.
        hv, lv = h @ v, l2 @ v
        rh = float(np.linalg.norm(hv-e*v))
        rl = float(np.linalg.norm(lv-z*v))
        rs = float(np.linalg.norm(combined @ v - (e+z)*v))
        est = estimate(ell, e, z, rh, rl, rs)
        lo, p, hi = est["lower"], result["angular"], est["upper"]
        check(lo <= p+1e-12 and p <= hi+1e-12, "explicit angular weight outside interval")
        cov = float((hv-e*v) @ (lv-z*v))
        x1 = v - est["mu"]/est["nu"] * (lv-ell*(ell+1)*v)
        direct = float(hv @ x1 / (v @ x1))
        check(max(abs(direct-est["mixed"]), abs(cov-est["covariance"]),
                  abs(v @ x1 - (1.-lo)), abs(x1 @ x1 - (1.-lo))) < 1e-10, "moments")
        exact = result["angular_error"] + target
        smaller_bound = rh * math.sqrt(max(p-lo, 0.)/((1.-p)*(1.-lo)))
        check(abs(est["mixed"]-exact) <= smaller_bound+1e-10
              and smaller_bound <= est["bound"]+1e-10, "mixed error outside bound")
        diagnostics.append(dict(run=ident["run"], raw=e, projected=exact, p=p, **est,
                                r_h=rh, r_l2=rl, r_sum=rs, exact_weight_bound=smaller_bound,
                                raw_shift=e-exact, mixed_shift=est["mixed"]-exact,
                                mixed_error=est["mixed"]-target))
    write(Path("project-"+role+".csv"), out)
    write(Path("moments-"+role+".csv"), diagnostics)
    print("PROJECTED", len(out), role)


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2])
