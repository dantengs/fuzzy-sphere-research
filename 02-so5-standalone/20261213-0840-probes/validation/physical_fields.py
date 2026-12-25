"""Independent PP1 full exterior-power reference on predetermined replayed fields.

The reference uses neither low-rank Wick factors nor frontend operator tables.
It uses normalized sphere quadrature for Y and explicit orbital binomials.
"""
import argparse
from hashlib import sha256
from math import comb, sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse
from scipy.linalg import block_diag

from frontend import archive, protocol
from . import fock


def _pair_matrices(n,g):
    d = 4*n
    i,j = np.triu_indices(d,1)
    # A maps ordered pairs to signed tensor products.
    r = np.arange(len(i))
    a = sparse.csr_matrix((np.r_[np.ones(len(i)),-np.ones(len(i))],
                           (np.r_[d*i+j,d*j+i],np.r_[r,r])),shape=(d*d,len(r)))
    def lift(matrix):
        return (a.T@sparse.kron(sparse.csr_matrix(matrix),sparse.eye(d),format="csr")@a).tocsr()

    def contact(x,y):
        z = sparse.lil_matrix((len(i),2*n-1))
        for k,(p,q) in enumerate(zip(i,j)):
            f1,f2 = 2*(p//(2*n))+p%2,2*(q//(2*n))+q%2
            if {f1,f2}!={x,y}:
                continue
            u,v = (p//2)%n,(q//2)%n
            z[k,u+v] = (1 if f1==x else -1)*sqrt(
                comb(n-1,u)*comb(n-1,v)/comb(2*n-2,u+v))
        return z.tocsr()
    pairs = {(x,y):contact(x,y) for x in range(4) for y in range(x+1,4)}
    sing = pairs[0,3]+pairs[1,2]
    scalar = sing@sing.T
    h = 2*sum(u@u.T for u in pairs.values())-g*scalar
    local = -2*pairs[0,1]@pairs[2,3].T
    y = {(l,m):np.where(abs(mat)<1e-13,0.,mat.real) for l,m,mat in fock.projected(n)}
    plus = np.array([[0,1],[0,0.]])
    def field(l,m,spin=plus):
        return lift(np.kron(spin,np.kron(y[l,m],fock.Z)))
    z = np.zeros((d,d))
    empty = sparse.csr_matrix((len(i),len(i)))
    p,q = field(0,0),field(0,0,fock.Z)
    dip = sum((-1)**(1-m)/sqrt(3)*(field(1,m)@field(1,-m)) for m in (-1,0,1))
    probes = {"tensor_T":[[(z,p@p),(z,dip),(z,local)]],"dJ":[]}
    for m in range(-2,3):
        op = np.kron(plus,np.kron(y[2,m],fock.I))
        j2 = lift(op)
        x = field(2,m)
        t = field(2,m,fock.Z)
        # Ordered products need the +2J contact term.
        wedge = p@t-q@x+2*j2
        probes["dJ"].append([(op,empty),(z,h@j2-j2@h),(z,wedge),(z,scalar@j2-j2@scalar)])

    def prepare(one,two):
        raw = (a@two@a.T).tocoo()
        aa,bb = divmod(raw.row,d)
        cc,dd = divmod(raw.col,d)
        def vertex(density):
            add = np.zeros((d,d),complex)
            np.add.at(add,(aa,cc),raw.data*density[dd,bb])
            return one+add
        return vertex,two
    return {k:[[prepare(*item) for item in group] for group in groups]
            for k,groups in probes.items()}


def reference(probes,green):
    b,a,gu,hu = green
    d = len(a)
    z = np.diag([1.,-1.]*(d//2))
    db,da = (block_diag(t,np.eye(d)-z@t.conj().T@z) for t in (b,a))
    g,h = block_diag(gu,z@hu.conj().T@z),block_diag(hu,z@gu.conj().T@z)
    i,j = np.triu_indices(2*d,1)

    def exterior(x):
        return x[np.ix_(i,i)]*x[np.ix_(j,j)]-x[np.ix_(i,j)]*x[np.ix_(j,i)]
    g2,h2 = exterior(g),exterior(h)
    result = {}
    for name,groups in probes.items():
        rows = []
        for group in groups:
            # Form full antisymmetric pair matrices. The two-body part
            # is Tr[(Z_late^dag G^(2)) (Z_early H^(2))].
            left,right = [],[]
            for vertex,k in group:
                left.append((vertex(db.conj().T).conj().T@g,k.conj().T@g2))
                right.append((vertex(da)@h,k@h2))
            rows.append([[sum(np.einsum("ij,ji",x,y) for x,y in zip(l,r))
                          for r in right] for l in left])
        result[name] = np.array(rows)
    return result


def check(root,pin,seal):
    if (archive.digest(root/"plan.json")!=pin or archive.digest(root/"seal.json")!=seal):
        raise ValueError("wrong PP1 digest")
    plan,lock = (protocol.load(root/k) for k in ("plan.json","seal.json"))
    if lock["plan"]!=pin:
        raise ValueError("plan/seal mismatch")
    paths = plan["paths"]
    for key in ("fields","spot","blas"):
        if archive.digest(paths[key])!=plan["tools"][key]:
            raise ValueError("wrong tool "+key)
    errors = []
    for n in (8,12):
        cfg = plan["points"][str(n)]["config"]
        expected = _pair_matrices(n,cfg["g"])
        tag = f"n{n}-0000"
        chain,probe = root/"runs"/tag,root/"probes"/tag
        record = lock["chains"][str(n)][0]
        receipt,data = archive.generation(chain)
        if (receipt["sha256"]!=record["chain"]["checkpoint_sha256"] or
                archive.digest(chain/"input.bin")!=record["chain"]["input_sha256"] or
                archive.digest(probe/"report.json")!=record["probe"] or
                archive.digest(probe/"matrices.npz")!=protocol.load(probe/"report.json")["sha256"]):
            raise ValueError("changed source")
        indices = np.array([0,144,287],"<i4")
        trace = {k:data[k] for k in ("accepted","collective_accept","slice_steps",
                                      "collective_step","rng_words","field_sha256")}
        with TemporaryDirectory() as tmp, np.load(probe/"matrices.npz",allow_pickle=False) as z:
            work = Path(tmp)
            archive.atomic(work/"traj",archive.pack(dict(trace,indices=indices)))
            subprocess.run([paths["fields"],chain/"input.bin",work/"traj",work/"fields"],check=True)
            fields = np.fromfile(work/"fields",dtype="<f8").reshape(3,cfg["slices"],-1)
            inputs = archive.read(chain/"input.bin")
            matrices = {k:z[k] for k in expected}
            for idx,x in zip(indices,fields):
                if sha256(x.tobytes()).digest()!=z["field_sha256"][idx].tobytes():
                    raise ValueError("field mismatch")
                t = cfg["warmup"]+(idx+1)*cfg["measure_every"]-1
                extra = {k:data[k][t:t+1] for k in ("collective_accept","weight_midpoint")}
                dst = work/str(idx)
                dst.mkdir()
                archive.atomic(dst/"fixed",archive.pack(dict(inputs,fields=x,**extra)))
                subprocess.run([paths["spot"],dst/"fixed",dst,paths["blas"],"--matrices"],check=True)
                info,obs = archive.generation(dst)
                if (info["input_sha256"]!=archive.digest(dst/"fixed") or
                        info["binary_sha256"]!=plan["tools"]["spot"] or
                        info["blas_sha256"]!=plan["tools"]["blas"]):
                    raise ValueError("spot tool mismatch")
                for k in (0,8,16):
                    for name,ref in reference(expected,obs["greens"][k]).items():
                        value = matrices[name][idx,k]
                        error = abs(ref-value)/np.maximum(1.,np.maximum(abs(ref),abs(value)))
                        errors.append(dict(n=n,chain=0,measurement=int(idx),grid=k,channel=name,
                                           entries=ref.size,max_error=float(error.max())))
    return errors


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("pin")
    parser.add_argument("seal")
    rows = check(**vars(parser.parse_args()))
    print(archive.canon(rows).decode())
    if not all(r["max_error"]<=1e-9 for r in rows):
        raise ArithmeticError("unresolved fixed-field matrix discrepancy")
