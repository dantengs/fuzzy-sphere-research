"""Independent occupation basis for accepted or rejected N6 search points. Never proposes a step."""
from pathlib import Path
import numpy as np

from fsdmrg import ed, model
from fsdmrg.targets import TARGETS_AB
from policy import read, save, need, digest, summary


def evaluate(g):
    result = {}
    for label in ("pair","current","stress"):
        keys = ("vacuum","S") if label=="pair" else (label,)
        t = TARGETS_AB["vacuum" if label=="pair" else label]
        basis = ed.sector_states(6,(12,t["two_lz"],t["twos_a"],t["twos_b"]))
        h,d,l,c = [ed.matrix(op,basis) for op in
                   (model.hamiltonian(6,g),model.pair_interaction(6),model.l_squared(6),model.casimir_sp4(6))]
        aux = h+8*(l+c) if label=="pair" else h+8*c if label=="stress" else h
        _,vectors = ed.lowest(aux,len(keys))
        for k,x in zip(keys,vectors.T):
            energy = float(x@(h@x))
            errors = [float(np.linalg.norm(a@x-m*x)) for a,m in
                      ((h,energy),(l,t["target_L"]*(t["target_L"]+1)),(c,t["target_C2"]))]
            need(max(errors)<1e-8,"incorrect ED state")
            result[k] = dict(E=energy,dE=-float(x@(d@x)),errors=errors,dimension=len(basis))
    return result


def main():
    rows = []
    for phase in ("a","b","c"):
        path = Path("n6")/phase/"report.json"
        if not path.exists():
            need(rows[-1]["accepted"],"unfinished experiment")
            break
        data = read(path)
        need(data["N"]==6 and all(digest(k)==v for k,v in data["inputs"].items()),"unlocked point")
        point = data["point"]
        ref = evaluate(point["g"])
        keys = ("vacuum","current","stress","S")
        exact = summary(point["g"], *[[ref[k][q] for k in keys] for q in ("E","dE")])
        de = {k:point["energy"][k]-ref[k]["E"] for k in keys}
        ds = {k:point["slope"][k]-ref[k]["dE"] for k in keys}
        label = dict(phase=phase,sha=digest(path),accepted=data["accepted"],ref=ref,exact=exact,
                     dE=de,dSlopes=ds,dDelta_S=point["Delta_S"]-exact["Delta_S"],dR=point["R"]-exact["R"])
        rows.append(label)
        print("REFERENCE",phase,max(map(abs,de.values())),max(map(abs,ds.values())),label["dDelta_S"])
        if phase!="a":
            need(max(map(abs,de.values()))<1e-8 and max(map(abs,ds.values()))<1e-7, "N6 warm mismatch")
    need(rows[-1]["accepted"],"no accepted N6 candidate")
    save("n6/ed.json",rows)


if __name__=="__main__":
    main()
