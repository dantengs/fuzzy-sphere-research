"""Reproducible bounded verification; outputs machine-readable evidence."""
from pathlib import Path
import json
import math
import random
from term_action import Term, TermOperator, act_string, apply_terms, load_model

HERE = Path(__file__).parent

def difference(a, b):
    return max((abs(a.get(k,0j)-b.get(k,0j)) for k in a.keys() | b.keys()), default=0.)

def charges(mask, n):
    modes = [i for i in range(6*n) if mask >> i & 1]
    weights1 = (1,-1,0,0,0,0)
    weights2 = (0,0,1,-1,0,0)
    return (len(modes), sum(2*(i//6)-(n-1) for i in modes),
            sum(weights1[i%6] for i in modes), sum(weights2[i%6] for i in modes),
            sum(i%6 != 5 for i in modes)%2)

def main():
    results = {"native": [], "normalization": {}, "random_filling_one": []}
    model = load_model(3)
    for ne in (1,2):
        native = json.loads((HERE/f"native_n3_ne{ne}.json").read_text())
        for name, terms in model.items():
            operator = TermOperator(terms)
            error = 0.
            cache_error = 0.
            for mask, rows in zip(native["masks"],native["columns"][name]):
                expected = {m:complex(re,im) for m,re,im in rows}
                actual = apply_terms({mask:1}, terms)
                error = max(error, difference(actual, expected))
                cache_error = max(cache_error, difference(actual, operator({mask:1})))
            assert error < 2e-12, (name,ne,error)
            assert cache_error < 2e-12, (name,ne,cache_error)
            results["native"].append({"Norb":3,"Ne":ne,"component":name,
                "columns":len(native["masks"]),"max_abs_error":error,"cached_action_error":cache_error})

    # Fock CAR with a true complex coefficient exercises phases separately.
    for mask in range(1 << 5):
        for i in range(5):
            for j in range(5):
                anti = [Term(1,((0,i),(1,j))),Term(1,((1,j),(0,i)))]
                assert difference(apply_terms({mask:1j},anti),{mask:1j} if i==j else {}) < 1e-14
    results["CAR"] = "all 800 anticommutators on five-mode Fock space passed"

    bounded = TermOperator(model["density"], cache_size=4096, cache_mib=0.005)
    for mask in native["masks"]:
        bounded({mask:1})
    bounded({native["masks"][-1]:1})
    assert bounded.cache_stats["hits"] >= 1
    assert bounded.cache_stats["evictions"] > 0
    assert bounded.cache_stats["peak_bytes"] <= bounded.cache_stats["budget_bytes"]
    results["bounded_cache"] = bounded.cache_stats.copy()

    rng = random.Random(20260927)
    for n in (3,4,6):
        operators = {name:TermOperator(ts) for name,ts in load_model(n).items()}
        errors = {}
        for name, eigenvalues in (("C2",[2.]*5+[0.]),("L2",[(n-1)*(n+1)/4]*6),("field",[0.]*5+[1.])):
            error = max(difference(operators[name]({1<<i:1}),{1<<i:eigenvalues[i%6]}) for i in range(6*n))
            assert error < 2e-12
            errors[name] = error
        results["normalization"][str(n)] = errors
        # Sparse random Ne=N state with just four determinants. Apply all five
        # components and test actual conservation and two commutators.
        state = {sum(1<<i for i in rng.sample(range(6*n),n)):complex(rng.random(),rng.random()) for _ in range(4)}
        conservation = True
        for name,op in operators.items():
            for mask in state:
                for dest,val in op({mask:1}).items():
                    if abs(val)>1e-12 and charges(dest,n)!=charges(mask,n):
                        conservation=False
        assert conservation
        for component in ("density","gradient","field"):
            hstate = operators[component](state)
            for casimir in ("L2","C2"):
                left = operators[casimir](hstate)
                right = operators[component](operators[casimir](state))
                error = difference(left,right)
                scale=max(1.,max(map(abs,left.values()),default=0.))
                assert error/scale < 2e-11, (n,component,casimir,error,scale)
                results["random_filling_one"].append({"Norb":n,"component":component,
                    "commutes_with":casimir,"relative_max_error":error/scale,
                    "input_support":len(state),"output_support":len(hstate),"conserves_Ne_M_Q1_Q2_parity":True})
    (HERE/"verification.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))

if __name__ == "__main__":
    main()
