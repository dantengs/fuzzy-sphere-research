"""Exact traces and Weyl projection; no Hamiltonian or numerical eigensolver.
Reuses the existing signed-Fock trace convention, including its PH vacuum phase.
"""
from pathlib import Path
from collections import Counter
import importlib.util
import sys
import json
import time
import hashlib
import tomllib

HERE = Path(__file__).resolve().parent
SOURCE = Path('E:/CodeXFiles/SO5 DQCP fuzzy sphere/optimization/science_first_repo_20260910/dqcp_reproduction/dqcp_analysis/dqcp_exact_census.py')
spec = importlib.util.spec_from_file_location('trace_source', SOURCE)
trace = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = trace
spec.loader.exec_module(trace)

ROOTS = ((1,-1), (0,2), (1,1), (2,0))
denominator = Counter()
for mask in range(16):
    x = sum(ROOTS[k][0] for k in range(4) if mask >> k & 1)
    y = sum(ROOTS[k][1] for k in range(4) if mask >> k & 1)
    denominator[x,y] += (-1)**mask.bit_count()
denominator = {key: value for key,value in denominator.items() if value}

def convolve(a,b):
    result = Counter()
    for x,v in a.items():
        for y,w in b.items():
            result[x+y] += v*w
    return result

def q00_weights(n):
    orbital = [Counter() for _ in range(n+1)]
    orbital[0][0] = 1
    for mode,m in enumerate(range(1-n,n,2)):
        for k in range(mode+1,0,-1):
            for old,v in orbital[k-1].items():
                orbital[k][old+m] += v
    squares = [convolve(row,row) for row in orbital]
    total = Counter()
    for a in range(n+1):
        total.update(convolve(squares[a],squares[n-a]))
    return total

def existing_singlet(n):
    base = HERE.parent/'so5_reduced_20260921'
    folder = 'local_dimensions' if n in (4,6) else 'cluster_dimensions'
    data = tomllib.loads((base/folder/f'dimensions_N{n}.toml').read_text())
    return next(r['multiplicity'] for r in data['targets'] if r['L']==2 and r['irrep']=='singlet')

def compute(n):
    start = time.perf_counter()
    weights = trace.mode_weights(n)
    p,x1,x2,x,ry = trace.dqcp_generators(n)
    c = trace.compose(p,ry)
    m_counts = q00_weights(n)
    traces = []
    for mask in range(16):
        transform = trace.group_transform((c,x1,x2,x),mask)
        magnetic = []
        for m in (4,6):
            target = (2*n,m,0,0)
            if mask == 0:
                value = m_counts[m]
            elif transform.ph:
                value = trace.particle_hole_trace(transform,weights,target,'character_burnside')
            else:
                value = trace.number_trace_recursive(transform,weights,target)
            magnetic.append(value)
        traces.append({'mask':mask,'M2_trace':magnetic[0],'M3_trace':magnetic[1], 'L2_trace':magnetic[0]-magnetic[1]})
    numerator = sum(row['L2_trace'] for row in traces)
    assert numerator % 16 == 0
    compact = numerator//16
    # C commutes with SU(2) and Sp(4), so Weyl coefficient extraction
    # also applies to its inserted character. X1/X2/X lie in Sp(4)
    # and act as +1 on every singlet; they do not divide singlets again.
    c_rows = []
    c_singlet = 0
    for (a,b),sign in denominator.items():
        values = [trace.particle_hole_trace(c,weights,(2*n,m,a,b),'character_burnside') for m in (4,6)]
        c_singlet += sign*(values[0]-values[1])
        c_rows.append({'weight':[a,b], 'weyl_sign':sign, 'M2_trace':values[0], 'M3_trace':values[1]})
    total_singlet = existing_singlet(n)
    assert (total_singlet+c_singlet) % 2 == 0
    positive = (total_singlet+c_singlet)//2
    negative = (total_singlet-c_singlet)//2
    assert min(positive,negative) >= 0
    row = {'N':n,'electrons':2*n,'L':2,'q1':0,'q2':0,'C':1,'X1':1,'X2':1,'X':1,
           'exact_L_q00_before_discrete':m_counts[4]-m_counts[6],
           'stress_compact':compact,'singlet_before_C':total_singlet,'C_trace_in_L2_singlet':c_singlet,
           'stress_singlet':positive,'singlet_C_minus':negative,
           'dimension_ratio':compact/positive,'reduction_percent':100*(1-positive/compact),
           'discrete_traces':traces,'C_weyl_traces':c_rows,'seconds':time.perf_counter()-start}
    (HERE/f'dimensions_N{n}.json').write_text(json.dumps(row,indent=2)+'\n')
    print({k:row[k] for k in ('N','stress_compact','singlet_before_C','C_trace_in_L2_singlet','stress_singlet','dimension_ratio','seconds')},flush=True)
    return row

if __name__ == '__main__':
    rows = [compute(n) for n in (4,6,8,9,10)]
    expected = {4:(9,4),6:(188,43),8:(8189,991)}
    for row in rows:
        if row['N'] in expected:
            assert (row['stress_compact'],row['stress_singlet']) == expected[row['N']]
    assert rows[3]['stress_compact'] == 65342
    (HERE/'results.json').write_text(json.dumps({'method':'integer signed traces and Weyl projection',
        'trace_source':str(SOURCE),'trace_source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        'rows':rows},indent=2)+'\n')
