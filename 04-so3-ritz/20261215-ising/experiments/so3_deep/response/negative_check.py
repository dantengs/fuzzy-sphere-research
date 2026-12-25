"""Independent synthetic audit for dispatcher execution with python -I -B.
Source review found no remaining deterministic design-key blocker.
Revision identity relies on the dispatcher. No physical files, archives,
production jobs or Git operations are needed. Synthetic success alone
does not authorize publication. 尚未进行真实数据核验。
"""
import ast
import contextlib
import copy
import inspect
import io
import math
import sys
import warnings
from decimal import Decimal as D, localcontext
from pathlib import Path


def inventory(v):
    assert v.C == "experiments/so3_deep/capped/"
    body = iter(ast.parse(inspect.getsource(v.load)).body[0].body)

    def require(code):
        target = ast.dump(ast.parse(code).body[0])
        assert any(ast.dump(node) == target for node in body)

    require("cap = p == C")
    require("""copy={'plan.json','plan.md','reviews/physics.md',
                     native+'.json'}""")
    require("if cap: copy.add('design.md')")
    require("""core={k for v in mods.values() for k in v} | {
        p+k for k in copy | {'bundle.py','proof.py','campaign.py'}}""")
    branch = next(x for x in body if isinstance(x, ast.If)
                  and ast.unparse(x.test) == "cap")
    pub = branch.body[0]
    assert isinstance(pub, ast.Assign)
    assert ast.unparse(pub.targets[0]) == "pub"
    assert isinstance(pub.value, ast.BinOp)
    assert isinstance(pub.value.op, ast.BitOr)
    assert ast.unparse(pub.value.left) == "core"
    require("assert all(f[k]==pin(p+k) for k in copy)")
    require("assert m['groups']==groups and m['sources']==pins(pub)")


def reject(fn, args, expected):
    try:
        fn(*args)
    except expected as exc:
        if type(exc) is not expected:
            raise
        return 1
    raise AssertionError


def outcome(result, vacuum, count, total):
    a, b, c = result
    assert a is vacuum and type(b) is int and b == count
    if total is None:
        assert c is None
    else:
        assert type(c) is float and math.isfinite(c)
        assert math.isclose(c, total, rel_tol=1e-12, abs_tol=1e-14)


def toy():
    # Independent identity metric with a two-dimensional excited cluster.
    # Centered amplitudes 1 and 2, connected square 10, total weight 1/2.
    def diag(values):
        a = [D(0)] * 64
        for j, x in enumerate(values):
            a[9*j] = D(x)
        return a

    g = diag([1]*4)
    b = diag([0, 1, 1, 4])
    k = diag([.25, 1.25, 1.25, 16.25])
    x = diag([])
    x[1] = x[8] = D(1)
    x[2] = x[16] = D(2)
    data, channels = {}, {}
    row = dict(n=3, depth=4, cut=1e-8, energies={}, all_energies={},
               contact=dict(flags=["S_CLUSTER"], multiplicity=2,
                            cluster_weight=.5))
    full = [5-1/120, 6-1/116, 6-1/116, 9-1/104]
    for key in "SJT":
        data[key] = dict(G=g[:], B=b[:], K=k[:], lengths=[D(1)]*8)
        count = 2 if key == "S" else 1
        roots = [dict(energy=5.+j, low=[0.]*4,
                      coefficients=[float(j == i) for i in range(4)])
                 for j in range(count)]
        step = dict(depth=4, cut=1e-8, rank=4, flags=[],
                    roots=roots, metric=[1.]*4)
        channels[key] = [copy.deepcopy(step) for _ in range(8)]
        row["energies"][key] = full[:count]
        row["all_energies"][key] = full[:]
    data["S"].update(X=x, Q=diag([10, 5, 5, 1]))
    return 3, dict(cut=1e-8, channels=channels), 3, row, data


def audit():
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
        raise RuntimeError
    here = Path(__file__).resolve().parent
    sys.path.insert(0, str(here))
    import test_replay as t
    import verify_release as v
    import replay_spectrum as r

    for mod in (t, v, r):
        assert Path(mod.__file__).resolve() == here/(mod.__name__+".py")
    assert t.test is v and v.replay is r.replay
    inventory(v)
    cases = [
        (3, 1, "missing", False, 0, None),
        (5, 1, "simple", False, 1, .5),
        (5, 1, "zero", False, 1, None),
        (7, 1, "vacuum", True, 0, None),
        (12, 8, "deflate", False, 1, 1/6),
        (7, 1, "cluster", False, 2, 5/6),
    ]
    for n, d, kind, vac, count, total in cases:
        args = t.make(n, d, kind)
        row, _, i, trial, _, data = args
        assert v.check(*args) is None
        outcome(r.replay(n, trial, i, row, data), vac, count, total)

    rejected = 0
    for field, key, value, error in [
        ("all_energies", "S", None, ArithmeticError),
        ("contact", "multiplicity", 1, ArithmeticError),
        ("contact", "cluster_weight", .5, ArithmeticError),
        ("energies", "J", None, ArithmeticError),
        ("fidelity", "T", None, AssertionError),
        ("contact", "weight", .25, AssertionError),
    ]:
        bad = copy.deepcopy(row)
        if field == "contact":
            bad[field][key] = value
        elif field == "all_energies":
            bad[field][key][-1] += .0001
        else:
            bad[field][key][0] -= .25
        assert bad != row
        rejected += reject(v.check, (bad, *args[1:]), error)

    direct = toy()
    outcome(r.replay(*direct), False, 2, .5)
    high = copy.deepcopy(direct)
    z = high[3]["all_energies"]["S"]
    z[-1] += .001
    assert z == sorted(z) and z[-1] < 9
    assert z[:2] == high[3]["energies"]["S"]
    rejected += reject(r.replay, high, ArithmeticError)
    weight = copy.deepcopy(direct)
    weight[3]["contact"]["cluster_weight"] = .375
    rejected += reject(r.replay, weight, ArithmeticError)
    assert rejected == 8
    return len(cases), rejected


if __name__ == "__main__":
    try:
        with contextlib.redirect_stdout(io.StringIO()), \
             contextlib.redirect_stderr(io.StringIO()), \
             warnings.catch_warnings(), localcontext() as ctx:
            ctx.prec = 192
            warnings.simplefilter("error")
            cases, rejected = audit()
    except BaseException as exc:
        tb, lines = exc.__traceback__, []
        while tb:
            lines.append(tb.tb_lineno)
            tb = tb.tb_next
        print("BLOCKED", type(exc).__name__, *lines)
        raise SystemExit(1) from None
    print(f"PASS synthetic={cases} independent_toy=1 rejected={rejected}"
          " high_root=1 aggregate_weight=1 design_pin=1 design_copy=1")
