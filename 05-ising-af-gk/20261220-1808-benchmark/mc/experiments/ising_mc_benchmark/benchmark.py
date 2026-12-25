"""Single-size MC benchmark. Prints only point progress. No reference imports."""
import argparse
import csv
import json
from pathlib import Path
import platform
import time
import numpy as np
import scipy
from physics import boundaries, projectors, channels, histories, measure
from estimates import analyze, difference, issues, LABELS, AXES

VERSION = 'ising-finite-r1'
SEED = 2026122606
BLOCKS, PAIRS = 64, 64
BATCH = {5:16, 10:4, 15:1}
GRID = ((.01,.0025),(.01,.00125),(.02,.0025),(.02,.00125))
CHANGES = ((0,1),(2,3),(1,3))
COLUMNS = ('N','point','V0','V1','h','beta','dt','label','energy','energy_se',
           'energy_bias','gap','gap_se','gap_bias','phase','phase_se','G','K',
           'condition','gap_status','mc_issues')


def inputs(n,p):
    return n,p,9.5,(1.8,2.,2.2)[p%3],(2.844,3.160,3.476)[p//3]


def sample(n,p,g,field,h,bare,q,pairs,channel):
    beta,dt = GRID[g]
    steps = round(beta/dt)
    rng = np.random.Generator(np.random.PCG64([SEED,n,p,g]))
    size = BATCH[n]
    blocks = np.zeros((BLOCKS,2,4,4),complex)
    mass = np.zeros((BLOCKS,4))
    for b in range(BLOCKS):
        for _ in range(PAIRS//size):
            l,r,weight = histories(rng,size,bare,channel,h,steps,dt)
            x = weight*measure(l,r,field,pairs,q)
            blocks[b] += x.sum(axis=0)/PAIRS
            mass[b] += abs(x[:,0].diagonal(axis1=1,axis2=2)).sum(axis=0)/PAIRS
    if not np.isfinite(blocks).all():
        raise ArithmeticError('nonfinite')
    return analyze(blocks,mass)


def table(n,p,results,errors,changes):
    for g,(beta,dt) in enumerate(GRID):
        for j,label in enumerate(LABELS):
            row = list(inputs(n,p))+[beta,dt,label]
            if g not in results:
                yield row+[None]*11+['unavailable',errors[g]]
                continue
            r = results[g]
            bad = issues(r,j,n)
            for a,b in CHANGES:
                if g not in (a,b):
                    continue
                if (a,b) not in changes:
                    bad.append(f'missing comparison {a}-{b}')
                    continue
                diff = changes[a,b]
                for k in (j,4+j):
                    if not abs(diff['delta'][k]) <= 4*diff['se'][k]+.05:
                        bad.append(f'change {a}-{b} '+AXES[k])
            gap, err = r['value'][4+j], r['se'][4+j]
            if j == 0:
                status = 'reference'
            elif not (r['support'][0] and r['support'][j] and np.isfinite(gap+err)):
                status = 'unavailable'
            else:
                status = 'unresolved' if abs(gap) <= 4*err else 'resolved'
            yield row+[r[k][i] for i in (j,4+j) for k in ('value','se','bias')]+[
                r['value'][8+j],r['se'][8+j],r['matrices'][0,j,j],r['matrices'][1,j,j],
                r['condition'],status,' | '.join(bad)]


def write_table(path, rows):
    with path.open('x',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(COLUMNS)
        writer.writerows(rows)


def point(n,p,folder,revision):
    start = time.monotonic()
    _,_,v0,v1,h = inputs(n,p)
    results, errors = {}, {}
    stage = 'setup'
    try:
        pairs = projectors(n,v0,v1)
        channel = channels(pairs)
        bare,q = boundaries(n)
        field = -h*np.kron(np.eye(n),[[0,1],[1,0]])
    except Exception as exc:
        errors = {g:stage+' '+type(exc).__name__ for g in range(4)}
    else:
        for g in range(4):
            try:
                results[g] = sample(n,p,g,field,h,bare,q,pairs,channel)
            except Exception as exc:
                errors[g] = 'sample or analysis '+type(exc).__name__
    changes = {(a,b):difference(results[a],results[b]) for a,b in CHANGES
               if a in results and b in results}
    arrays = {f'g{g}_{k}':v for g,r in results.items() for k,v in r.items()}
    arrays.update({f'd{a}{b}_{k}':v for (a,b),r in changes.items() for k,v in r.items()})
    stem = folder/f'p{p}'
    with stem.with_suffix('.npz').open('xb') as out:
        np.savez(out,**arrays)
    write_table(stem.with_suffix('.csv'),table(n,p,results,errors,changes))
    metadata = dict(version=VERSION,source=revision,N=n,point=p,V0=v0,V1=v1,h=h,grid=GRID,
                    seed_tuples=[[SEED,n,p,g] for g in range(4)],blocks=BLOCKS,
                    pairs_per_block=PAIRS,batch=BATCH[n],axes=AXES,errors=errors,
                    python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                    wall_seconds=time.monotonic()-start)
    with stem.with_suffix('.json').open('x') as out:
        json.dump(metadata,out,indent=2)
    print(f'N={n} point={p} recorded',flush=True)


def combine(n,folder):
    def rows():
        for p in range(9):
            path = folder/f'p{p}.csv'
            if path.exists():
                with path.open(newline='') as f:
                    data = list(csv.reader(f))[1:]
            else:
                data = []
            for i,row in enumerate(table(n,p,{},dict.fromkeys(range(4),'no final row'),{})):
                yield data[i] if i < len(data) else row
    write_table(folder/'levels.csv',rows())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('N',type=int,choices=BATCH)
    parser.add_argument('output',type=Path,help='separate fresh directory for this size')
    parser.add_argument('--source',required=True,help='frozen Git revision')
    action = parser.add_mutually_exclusive_group()
    action.add_argument('--point',type=int,choices=range(9))
    action.add_argument('--combine',action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    if args.point is not None:
        point(args.N,args.point,args.output,args.source)
    else:
        if not args.combine:
            for p in range(9):
                point(args.N,p,args.output,args.source)
        combine(args.N,args.output)
