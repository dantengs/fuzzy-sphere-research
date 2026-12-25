"""Reference comparison for Spin(5) propagation on open N=4,6 only."""
from argparse import ArgumentParser
import cProfile
import json
import pstats
import resource
from time import perf_counter

import numpy as np

from spin_dmrg.channels import Model
from spin_dmrg.environment import Block, layout, partner
from test_action import spaces


def check(N,penalty,fast=None,project=False,model=None):
    if N not in (4,6):
        raise ValueError("small open input required")
    if model is None:
        model = Model(N,.957361,penalty)
    expected = spaces(N)
    rng = np.random.default_rng(7823+N)
    rows = []
    for rev in (False,True):
        block = ref = Block()
        for site in (range(N-1,0,-1) if rev else range(N-1)):
            k = site+int(not rev)
            wanted = {partner(q,N) for q in expected[k]} if rev else expected[k]
            paths,dims = layout(ref.dims,site,N,wanted)
            args = model,site,rev,paths,dims
            begin = perf_counter()
            exact = ref.grow(*args)
            row = dict(site=site,reverse=rev,cold_s=perf_counter()-begin,blocks=len(exact.mat),
                       scalars=sum(m.size for m in exact.mat.values()))
            if fast:
                for name in ("once","warm"):
                    begin = perf_counter()
                    attempt = fast(block,*args)
                    row[name+"_s"] = perf_counter()-begin
                    assert exact.dims==attempt.dims and exact.names==attempt.names
                    assert exact.mat.keys()==attempt.mat.keys()
                    worst = 0.
                    for key,m in exact.mat.items():
                        assert m.shape==attempt.mat[key].shape
                        err = np.max(abs(m-attempt.mat[key]))
                        if not err<=1e-10:
                            raise ArithmeticError((N,penalty,rev,site,key,err))
                        worst = max(worst,float(err))
                    row[name+"_err"] = worst
                begin = perf_counter()
                ref.grow(*args)
                row["reference_s"] = perf_counter()-begin
            else:
                attempt = exact
            if project:
                frames = {q:np.linalg.qr(rng.normal(size=(d,min(d,3))))[0] for q,d in dims.items()}
                ref = exact.project(frames)
                if fast:
                    inputs = {q:frames[q] for q in sorted(frames)[::2]}
                    try:
                        fast(block,*args,frames=frames,inputs=inputs)
                    except ValueError:
                        pass
                    else:
                        raise AssertionError("conflicting projection modes")
                    begin = perf_counter()
                    rect = fast(block,*args,inputs=inputs)
                    row["rect_s"] = perf_counter()-begin
                    keys = {(q,p) for q,p in exact.mat if p in inputs}
                    assert rect.mat.keys()==keys and rect.dims==dims
                    row["rect_err"] = max(float(np.max(abs(rect.mat[q,p]-exact.mat[q,p]@inputs[p])))
                                          for q,p in keys)
                    if not row["rect_err"]<1e-10:
                        raise ArithmeticError(("rect",N,site,row["rect_err"]))
                    del rect
                    begin = perf_counter()
                    block = fast(block,*args,frames=frames)
                    row["fused_s"] = perf_counter()-begin
                    assert ref.dims==block.dims and ref.mat.keys()==block.mat.keys()
                    row["fused_err"] = max(float(np.max(abs(ref.mat[k]-block.mat[k]))) for k in ref.mat)
                    if not row["fused_err"]<1e-10:
                        raise ArithmeticError(("project",N,site,row["fused_err"]))
                else:
                    block = ref
            else:
                block,ref = attempt,exact
            rows.append(row)
    return dict(N=N,penalty=penalty,project=project,rows=rows,
                totals={key:sum(r[key] for r in rows) for key in rows[0] if key.endswith("_s")},
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=="__main__":
    cli = ArgumentParser()
    cli.add_argument("N",type=int)
    cli.add_argument("--profile",action="store_true")
    cli.add_argument("--spill",action="store_true")
    args=cli.parse_args()
    if args.profile:
        pr = cProfile.Profile()
        data = pr.runcall(check,args.N,8.)
        print(json.dumps(data))
        pstats.Stats(pr).sort_stats("cumtime").print_stats(25)
    else:
        from spin_dmrg import fastenv
        if args.spill:
            fastenv._BUDGET = 8192
        for penalty in (0.,8.):
            model = Model(args.N,.957361,penalty)
            for project in (False,True):
                # A new parent basis must never invalidate compiled coefficients.
                data = check(args.N,penalty,fastenv.grow,project,model)
                data["retained_estimate"] = sum(row[-1][0] for row in fastenv._CACHE[model].values())
                print(json.dumps(data,allow_nan=False),flush=True)
            del model
            assert not fastenv._CACHE
