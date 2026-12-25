"""Read the real two-root measurements from an already constructed sweep boundary."""
import numpy as np
from spin_dmrg import sweep
from spin_dmrg.environment import layout, partner


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _edge(dims, site, n, keep):
    paths, sizes = layout(dims, site, n, keep)
    _require(keep <= sizes.keys(), "incomplete outer basis")
    return tuple({q:table[q] for q in sorted(keep)} for table in (paths, sizes))


def boundary_energies(run):
    """Return diagonal H and L² in the current root order; no solver or full-chain pass."""
    n = run.N
    _require(run.x and len(run.models)==2 and run.strategy=="expand", "missing physical environment")
    aux, h = run.models
    _require(h.N==aux.N==n and h.g==aux.g and h.penalty==0. and aux.penalty>0.,
             "requires H and H + lambda L² at a single g")
    k = n-1 if run.rev else 1
    left, right = run.blocks[k-1], run.blocks[k+1]
    _require(len(left)==len(right)==2 and left[0].dims==left[1].dims
             and right[0].dims==right[1].dims, "mismatched frames")
    sectors = set(run.x)
    al,dl = _edge(left[0].dims,k-1,n,sectors)
    ar,dr = _edge(right[0].dims,k,n,{partner(q,n) for q in sectors})
    for q, x in run.x.items():
        _require(x.shape==(2,dl[q],dr[partner(q,n)]), "wrong two-root block")
    energies = []
    for model,l,r in zip(run.models,left,right):
        l1 = sweep.grow(l,model,k-1,False,al,dl)
        r1 = sweep.grow(r,model,k,True,ar,dr)
        plan,_ = sweep.prepare(model,k,l1,r1,run.threads)
        _require(set(plan.sizes)==sectors, "missing center sector")
        v = sweep.pack(plan,run.x)
        gram = v@v.T
        mat = v @ np.stack([plan.apply(z) for z in v]).T
        _require(np.max(abs(gram-np.eye(2)))<1e-9 and np.max(abs(mat-mat.T))<1e-9,
                 "bad norm or nonsymmetric boundary operator")
        energies.append(np.diag(mat)/np.diag(gram)+model.shift)
        del plan,l1,r1
    aux_energy, physical = energies
    return physical, (aux_energy-physical)/aux.penalty


def measure(run, *, grow=None):
    """Include dE/dg by one density pass. Requires nonzero g and a dual environment."""
    from observe import spin_mean
    e,l2 = boundary_energies(run)
    g = run.models[1].g
    _require(g!=0., "density difference cannot recover a slope at g=0")
    sites = sweep.end_sites(run.N,run.frames,run.x,not run.rev)
    density = spin_mean(sites,0.,grow=grow)
    return e,(e-density)/g,l2


def on_transfer(run, old, *, grow=None, tol=1e-8):
    """Measure an unmodified parent at a new g, using affinity only on that fixed state.

    Call only after verifying the exact source identity and order of the roots.
    This quotient is not an eigenvalue slope between independently optimized states.
    """
    from observe import spin_mean
    g = run.models[1].g
    dg = g-old["g"]
    e, l2 = boundary_energies(run)
    e0 = np.asarray(old["energy"])
    slope0 = np.asarray(old["slope"])
    ell0 = np.asarray(old["L2"])
    _require(e0.shape==slope0.shape==ell0.shape==(2,) and tol>0., "invalid parent row")
    _require(np.max(abs(l2-ell0))<tol and np.max(abs(e-e0-dg*slope0))<tol,
             "angular or physical transfer mismatch")
    guard = 32*np.finfo(float).eps*max(1.,max(abs(e)),max(abs(e0)))
    if abs(dg)*tol>guard:
        slope = (e-e0)/dg
        if np.max(abs(slope-slope0))<tol:
            return e,slope,l2,"fixed_state_quotient"
    _require(g!=0., "density difference cannot recover a slope at g=0")
    sites = sweep.end_sites(run.N,run.frames,run.x,not run.rev)
    slope = (e-spin_mean(sites,0.,grow=grow))/g
    _require(np.max(abs(slope-slope0))<tol, "slope transfer mismatch")
    return e,slope,l2,"density_pass"
