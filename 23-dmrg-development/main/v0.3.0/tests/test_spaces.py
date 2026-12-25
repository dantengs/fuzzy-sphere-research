"""Compute-node QA. Tiny random MPS, no diagonalization or reference levels."""
from collections import defaultdict
from pathlib import Path
import sys
import tempfile

import numpy as np
from scipy.linalg import svdvals

from fsdmrg import ab, ed, model, verify_reduced as qr, verify_state
from residual_spaces import center, recut, decompose, bases
from schmidt_j import analyze
from schmidt_symmetry_gain import schmidt_blocks
from spin5_budget import branches, analyze as budget
from spin5_work import compare
from multiplet_bounds import AB, C2, dimension


def test_budget():
    obs = defaultdict(list)
    for n,a,b,z in [(10,0,0,-50),(9,1,0,-45),(10,1,1,-50),(10,2,0,-50)]:
        for i,j in branches(a,b):
            obs[n,i,j,z].append(.25*dimension(i,j,AB)/dimension(a,b,C2))
    rep, counts = budget(obs, (1e-10,), return_counts=True)
    k = counts[1e-10]
    w = compare(k["ab"], k["ab"], k["spin5_fit"], k["spin5_fit"])
    if (rep["spectral_tv"]>1e-12 or rep["rows"][0]["spin5_fit"]!=4
            or w["measured_AB"] != w["restricted_K"]
            or [w[x]["operator_families"] for x in ("measured_AB","ideal_G")] != [184,93]):
        raise ValueError("branching test failed")
    print("exact 1+4+5+10 multiplets", rep["spectral_tv"])


def test_embedding():
    from itertools import product
    from spin5_intertwine import intertwiners
    # Independent Casimir built from the original ten model generators.
    op = model.casimir_sp4(2)
    err = 0.
    for t in product(range(5), repeat=2):
        basis, proj = intertwiners(t)
        for (a,b), blocks in proj.items():
            c = (a*(a+4)+b*(b+2))/4
            for mu, u in blocks.items():
                err = max(err, np.max(abs(ed.matrix(op,basis[mu]) @ u - c*u)))
    if err > 1e-10:
        raise ValueError("Casimir convention mismatch")
    # Exercise every nontrivial sorted pattern up to the complete N10 half.
    from itertools import combinations_with_replacement
    for n in range(1,6):
        for t in combinations_with_replacement([1,2,3], n):
            intertwiners(t)
    print("branch embedding, C2 error",err)


def test_random(j, scratch, spin=False):
    d = ab.make_driver(4,j,0,j,scratch=str(scratch), n_threads=2)
    d.bw.b.Random.rand_seed(48261+j)
    nr = 1 if j else 2
    target = (8,j,0,j)
    kets = [d.get_random_mps(tag=f"X{r}", bond_dim=128, center=0, dot=1, full_fci=False)
            for r in range(nr)]
    states = [qr._state(d, k, f"Q{r}",target) for r,k in enumerate(kets)]
    st = ed.sector_states(4,(8,j,j,0))
    phi = np.stack([verify_state._expand(d,k,f"F{r}",st,target) for r,k in enumerate(kets)], axis=1)
    _, r = np.linalg.qr(phi)
    coeff = np.linalg.inv(r)
    phi = phi @ coeff
    y = ed.apply_columns(model.hamiltonian(4,.613), st, phi)
    y -= phi*np.sum(phi*y,axis=0)
    mpo = qr._raw_mpo(d,"H",lambda:model.hamiltonian(4,.613))
    data, maps, _, norm = center(states,mpo,coeff,target=target)
    cuts = recut(data,maps)
    spaces = dict(bases(cuts))
    rep = decompose(cuts,maps,norm,spaces,1e-13)
    error = np.max(abs(norm-np.linalg.norm(y,axis=0)))
    if j:
        spectrum = analyze(states[0],target)[4][2]
        full = schmidt_blocks(4,st,phi[:,0],2)
        for n,z,ma,mb in full:
            a = np.sort(full[n,z,ma,mb])[::-1]
            b = spectrum.get((n,ma,mb,z),np.zeros(0))
            s = max(len(a),len(b))
            error = max(error,np.linalg.norm(np.pad(a,(0,s-len(a)))-np.pad(b,(0,s-len(b)))))
    else:
        # Independent magnetic Fock projection at an orbital boundary.
        block = np.zeros((4,256,256))
        block[:,st&255,st>>8] = np.column_stack((phi,y)).T
        us = []
        for m in (block[:2],block[:2].transpose(0,2,1)):
            u,s,_ = np.linalg.svd(np.hstack(m),full_matrices=False)
            us.append(u[:,s>1e-13])
        l,r = (v@v.T for v in us)
        p,q = np.eye(256)-l,np.eye(256)-r
        parts = np.stack([np.linalg.norm(a@block[2:]@b,axis=(1,2))
                          for a,b in ((l,r),(p,r),(l,q),(p,q))], axis=1)
        error = max(error,np.max(abs(parts-rep["cut"][4])))
    if spin:
        from spin5_density import invariant, prefix
        from spin5_suffix import suffix
        from spin5_budget import _distance
        if not j:
            from spin5_singlet import projected
            gram, blocks = projected(states,target,coeff)
            # The only irreps with an AB singlet are (b,b). At N=4,
            # b<=4. Apply the annihilating polynomial on the Fock columns.
            c2 = model.casimir_sp4(4)
            exact = phi.copy()
            for b in range(1,5):
                exact -= ed.apply_columns(c2,st,exact)/(b*(b+3)/2)
            error = max(error,np.max(abs(exact.T @ exact-gram)),
                        np.max(abs(ed.apply_columns(c2,st,exact))))
            w,u = np.linalg.eigh(gram)
            magnetic = np.zeros((2,256,256))
            magnetic[:,st&255,st>>8] = (exact @ (u/np.sqrt(w)) @ u.T).T
            for i in range(2):
                p = svdvals(magnetic[i])**2
                g = [np.repeat(svdvals(x[i])**2/d,d) for (_,a,b,_),x in blocks.items()
                     for d in [dimension(a,b,C2)]]
                error = max(error,2*_distance({0:p},{0:np.sort(np.concatenate(g))[::-1]}))
        for side, fn in enumerate((prefix,suffix)):
            observed, _, _ = invariant(fn(states,target,4,coeff),
                                       [1,3] if side else [-3,-1],nr)
            if j:
                ref = analyze(states[0],target)[4][side]
            else:
                ref = {((8-n,a,b,-z) if side else (n,a,b,z)):s**2/nr
                       for (c,(n,a,b,z),i),(_,s) in spaces.items() if c==4 and i==side}
            error = max(error,2*_distance({q:p.mean(axis=0) for q,p in observed.items()},ref))
    print("random",j,"max error",error,"closure",rep["closure"])
    if not error < 1e-10:
        raise ValueError("full Fock validation failed")


if __name__ == "__main__":
    if sys.argv[1] == "budget":
        test_budget()
    elif sys.argv[1] == "embedding":
        test_embedding()
    else:
        with tempfile.TemporaryDirectory(dir="/tmp") as work:
            test_random(int(sys.argv[1][-1]), Path(work), sys.argv[1].startswith("spin"))
