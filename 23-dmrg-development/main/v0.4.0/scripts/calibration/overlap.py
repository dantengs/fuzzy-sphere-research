"""Check root continuity using identity overlaps, with independent N=6 reconstructions."""
from pathlib import Path
import os
import sys
from tempfile import TemporaryDirectory

import numpy as np

from cases import read, write
from match import digest, need


def load(n, point, role):
    small = n == 6
    pair = role == "pair"
    folder = Path(point)
    measured = folder/"pilot" if small else folder
    solver = measured/"pair" if pair else folder/f"N{n}-{role}"
    file = measured/f"{role}.json"
    resp = read(file)
    result, check = read(solver/"result.json"), read(solver/"checked.json")
    manifest = folder/"inputs.sha256" if small else Path("inputs.sha256")
    fact = result["identity"]
    cfg = fact if pair else fact["config"]
    generation = len(result["records"])
    root = solver/"checkpoints"
    need(fact == check["identity"] and fact["source"] == digest(manifest)
         and resp["N"] == cfg["N"] == n and resp["g"] == cfg["g"]
         and resp["role"] == role and resp["passed"] and generation == resp["generation"]
         and resp["fingerprint"] == digest(root/f"generation_{generation:08d}/manifest.json"),
         "inconsistent state and observation")
    return solver, fact, result["records"], dict(point=point, g=cfg["g"], file=str(file),
                                                sha=digest(file), fingerprint=resp["fingerprint"])


def pair_metric(a,b):
    # Each CG channel is an isometry. Unequal paths have zero cross term.
    from spin_dmrg.environment import VAC
    gram = {VAC:np.ones((1,1))}
    for left,right in zip(a,b):
        nxt = {}
        for key,x in left.items():
            p,_,q,_ = key
            if key in right and p in gram:
                term = x.T @ gram[p] @ right[key]
                if q in nxt:
                    nxt[q] += term
                else:
                    nxt[q] = term
        gram = nxt
    return gram[2*len(a),0,0,0]


def pairs(n, inputs):
    from pair import restore
    from spin_dmrg import verify
    sites = []
    for path, ident, history, _ in inputs:
        rows, chain = restore(path, ident, len(history))
        need(rows == history, "wrong spin history")
        sites.append(chain)
    gram = np.block([[pair_metric(x,y) for y in sites] for x in sites])
    reference = None
    if n == 6:
        raw = [r for s in sites for r in verify.paths(s)]
        a,b = verify.audit._columns(raw,(2*n,0,0,0),None,parity=True,skip_wide=True)
        reference = max(float(np.max(abs(x.T@x-gram))) for x in (a,b))
    return gram, reference


def single(n, inputs, temp):
    from fsdmrg import ab, checkpoint, ed, paired, verify_state
    sector = inputs[0][1]["sector"]
    nt = int(os.environ["SLURM_CPUS_PER_TASK"])
    d = ab.make_driver(n,*sector,scratch=temp,n_threads=nt,n_mkl_threads=1,
                       stack_mem=(1 if n==6 else 6) << 30)
    raw = []
    for i,(path,ident,history,_) in enumerate(inputs):
        need(ident["sector"] == sector, "different AB sectors")
        ket, rec = checkpoint.restore(d,path/"checkpoints",ident,1)
        need(ket is not None and rec["records"] == history and history[-1]["final"], "wrong AB history")
        state = d.copy_mps(ket,tag=f"OV{i}")
        state,_ = d.adjust_mps(state,dot=1)
        raw.append(state)
        del ket
    centers = [(int(s.center),int(s.dot)) for s in raw]
    need(len(set(centers)) == 1 and centers[0][1] == 1, "implicit center transport would be unsafe")
    print("COMMON_CENTER", centers, flush=True)
    gram = paired.matrix(d,raw,d.get_identity_mpo())
    reference = None
    if n == 6:
        a,b,m = sector
        basis = ed.sector_states(n,(2*n,m,a,b))
        x = np.column_stack([verify_state._expand(d,state,f"OCC{i}",basis,(2*n,*sector))
                             for i,state in enumerate(raw)])
        reference = float(np.max(abs(x.T@x-gram)))
    return gram, reference


def main(n, role, phase):
    need(n in (6,10) and role in ("pair","current","stress") and phase in ("ends","all"), "scope")
    labels = ["lo","hi"]
    if phase == "all":
        labels.append("confirm")
        if n == 10 and role == "pair":
            labels.append("wider")
    inputs = [load(n,p,role) for p in labels]
    with TemporaryDirectory(prefix="continuity-") as temp:
        gram, err = pairs(n,inputs) if role=="pair" else single(n,inputs,temp)
    step = 2 if role=="pair" else 1
    diagonal = [gram[i:i+step,i:i+step] for i in range(0,len(gram),step)]
    checks = dict(skew=float(np.max(abs(gram.T-gram))),
                  norm=float(np.max(abs(np.stack(diagonal)-np.eye(step)))),
                  independent_err=err)
    pairs_out = []
    for i, key in enumerate(labels):
        for j in range(i+1,len(labels)):
            cross = gram[i*step:(i+1)*step,j*step:(j+1)*step]
            pairs_out.append(dict(points=[key,labels[j]], diagonal=abs(np.diag(cross)).tolist(),
                                  singular=np.linalg.svd(cross,compute_uv=False).tolist()))
    data = dict(N=n, role=role, job=os.environ["SLURM_JOB_ID"], sources=[s[-1] for s in inputs],
                gram=gram.tolist(), checks=checks, overlaps=pairs_out)
    print("OVERLAP",pairs_out,checks,flush=True)
    write(Path(f"overlap-{phase}-{role}.json"),data)
    need(max(checks["norm"],checks["skew"],err or 0.) < 1e-8, "invalid overlaps")
    need(all(min(row["diagonal"]+row["singular"]) > .95 for row in pairs_out), "possible root flip")


if __name__ == "__main__":
    main(int(sys.argv[1]),sys.argv[2],sys.argv[3])
