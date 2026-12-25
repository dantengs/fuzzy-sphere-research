"""Compare only sealed extracted quantities and matrices to the previous operator calculation."""
import inspect
import json
from pathlib import Path
import sys

import numpy as np
import moments as E
import expanded
from handoff import curve


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, allow_nan=False, indent=2)


def verify(n, old, previous, folder):
    checks, detail = {}, {}
    expected = inspect.getsource(E._anchor).replace("spectrum[1]", "spectrum[-1]").replace(
        "(lam-vals[0])", "(lam-vals[-2])")
    run = inspect.getsource(E._run).replace('raw._real(c, (12, 3, 3), "c")', "c")
    checks["frozen_E_code"] = (expected == inspect.getsource(expanded._anchor)
        and inspect.getsource(E._singlet) == inspect.getsource(expanded._singlet)
        and run == inspect.getsource(expanded._run) and E.RULES is expanded.RULES)

    def compare(name, x, y):
        if x is None or y is None:
            checks[name] = x is y
            return
        a, b = np.asarray(x), np.asarray(y)
        if a.shape != b.shape:
            checks[name] = False
            return
        e = np.abs(a-b)
        detail[name] = dict(max_abs=float(e.max()), scaled=float(np.max(e/np.maximum(1.,np.abs(b)))))
        checks[name] = max(detail[name].values()) <= 1e-9

    for tag, length in (("a", 200), ("b", 300)):
        src = old/f"curve{length}.npz"
        c = curve(src, "conn", (12,3,3))
        j = curve(src, "j", (12,))
        frozen = read(previous/(tag+".json"))
        replay = json.loads(json.dumps(E.extract(c, j), allow_nan=False))
        checks[tag+"_original_replay"] = (replay == frozen)
        standard = read(folder/"reference"/(tag+".json"))
        full = read(folder/"full"/(tag+".json"))
        with np.load(folder/"inputs"/(tag+".npz"), allow_pickle=False) as z:
            compare(tag+"_raw", z["mirror"][:,:3,:3], c)
            checks[tag+"_current_input"] = np.array_equal(z["j"], j)
        checks[tag+"_unchanged_J"] = (full["J"] == standard["J"] == frozen["J"])
        if n == 5:
            checks[tag+"_same_basis"] = (full == standard)
        for key in ("direction","condition","relative_separation","roots"):
            compare(tag+"_"+key, standard["S"]["anchor"].get(key), frozen["S"]["anchor"].get(key))
        for ch in ("S", "J", "ratio"):
            field = "ratio" if ch == "ratio" else "gap"
            new, ref = standard[ch], frozen[ch]
            checks[f"{tag}_{ch}_decision"] = (new["accepted"] == ref["accepted"]
                                               and new["reasons"] == ref["reasons"])
            for key in E.RULES["shifts"]:
                compare(f"{tag}_{ch}_{key}", new["windows"][key][field], ref["windows"][key][field])
        for basis, obj in (("reference",standard),("full",full)):
            rows = read(folder/basis/"controls.json")["rows"]
            i = 0 if tag == "a" else 2
            anchor = obj["S"]["anchor"]
            checks[f"{tag}_{basis}_fixed_v"] = all(
                rows[k]["direction"] == anchor["direction"] for k in ([0,1,4,5] if i==0 else [2,3]))
            if anchor["direction"] is not None:
                compare(f"{tag}_{basis}_moments", rows[i]["M"][:4], obj["S"]["projected_main"])
                if obj["S"]["candidate_gap"] is not None:
                    compare(f"{tag}_{basis}_primary", rows[i]["shifts"]["0"], obj["S"]["candidate_gap"])
    save(folder/"deviations.json",detail)
    save(folder/"review.json",dict(reproduction_only=True, passed=all(checks.values()), checks=checks))


if __name__=="__main__":
    verify(int(sys.argv[1]), *map(Path, sys.argv[2:]))
