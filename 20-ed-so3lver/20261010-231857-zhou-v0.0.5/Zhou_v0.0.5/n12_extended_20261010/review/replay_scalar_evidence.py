"""Reviewer replay of raw scalar lowering and level-two diagnostic.

Uses direct and reduced-Hermitian matrix entries only, never primary code imports.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import tomllib

def table(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def matrix(path):
    rows = table(path)
    result = {(int(r['row']), int(r['column'])): complex(float(r['real']), float(r['imag'])) for r in rows}
    assert len(result) == len(rows)
    assert all(math.isfinite(v.real) and math.isfinite(v.imag) for v in result.values())
    return result

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--post', type=Path, required=True)
    p.add_argument('--extended', type=Path)
    p.add_argument('--primary', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    cal = tomllib.loads((a.post/'calibration.toml').read_text(encoding='utf-8'))
    coeff = cal['coefficients']
    base = a.post/'exports/kk_L0_L1'
    scalar = table(base/'source_full_states.csv')
    vector = table(base/'target_full_states.csv')
    known = {}
    full_norm = {}
    def read_gram(folder):
        meta=tomllib.loads((folder/'identity.toml').read_text(encoding='utf-8'))
        contributions={}
        for r in table(folder/'image_gram.csv'):
            j=int(r['source_index']);u=int(r['candidate_p'])-1;v=int(r['candidate_q'])-1
            contributions.setdefault(j,[]).append(3*coeff[u]*coeff[v]*float(r['value']))
        for j,terms in contributions.items():
            assert len(terms)==4
            full_norm[meta['source_selected_indices'][j-1]]=math.fsum(terms)
    read_gram(base)
    def add(i,j,v):
        if (i,j) in known:
            assert abs(known[i,j]-v) < 1e-7
        known[i,j] = v
    for folder,reverse in ((base,False),(a.post/'exports/kk_L1_L0',True)):
        meta=tomllib.loads((folder/'identity.toml').read_text(encoding='utf-8'))
        matrices=[matrix(folder/f'candidate{k}.csv') for k in (1,2)]
        for (i,j) in matrices[0]:
            v=sum(c*m[i,j] for c,m in zip(coeff,matrices))
            ti=meta['target_selected_indices'][i-1];si=meta['source_selected_indices'][j-1]
            if reverse: add(si,ti,-v.conjugate()/math.sqrt(3))
            else: add(ti,si,v)
    if a.extended:
        folder=a.extended/'exports/kk_L0_L1'
        read_gram(folder)
        matrices=[matrix(folder/f'candidate{k}.csv') for k in (1,2)]
        for (i,j) in matrices[0]:
            add(i,j,sum(c*m[i,j] for c,m in zip(coeff,matrices)))
    meta=tomllib.loads((base/'identity.toml').read_text(encoding='utf-8'))
    tol=max(1e-8,10*(meta['source_max_h']+meta['target_max_h']))
    actual=json.loads((a.primary/'raw_state_evidence.json').read_text(encoding='utf-8'))
    actual={r['original_index']:r for r in actual if r['sector']=='00' and r['L']==0 and r['C2']==0}
    rows=[]
    for r in scalar:
        if abs(float(r['C2']))>1e-5: continue
        j=int(r['index']);energy=float(r['energy'])
        targets=[int(t['index']) for t in vector if abs(float(t['C2']))<1e-5 and float(t['energy'])<energy-tol]
        missing=[i for i in targets if (i,j) not in known]
        total=3*sum(abs(known[i,j])**2 for i in targets if (i,j) in known)
        complete=not missing and (meta['target_view_complete'] or float(vector[-1]['energy'])>energy+tol)
        q=actual[j]
        assert q['lowering_complete']==complete
        assert abs(q['known_lowering_norm2_bound']-total)<1e-8
        assert (q['raw_K2'] is None)==(not complete)
        row=dict(index=j,energy=energy,lowering_targets=targets,missing_targets=missing,
                 complete=complete,K2=total if complete else None,known_bound=total)
        if j in full_norm:
            full=full_norm[j]
            assert abs(q['full_Lambda_norm2']-full)<1e-7*max(1,abs(full))
            all_lower=[int(t['index']) for t in vector if float(t['energy'])<energy-tol]
            equal=[int(t['index']) for t in vector if abs(float(t['energy'])-energy)<=tol]
            split_complete=complete and all((i,j) in known for i in all_lower+equal)
            assert q['spectral_split_complete']==split_complete
            if split_complete:
                low=3*sum(abs(known[i,j])**2 for i in all_lower)
                eq=3*sum(abs(known[i,j])**2 for i in equal)
                trace=full-eq-2*low
                assert abs(q['inferred_P_norm2_minus_K_norm2']-trace)<1e-7*max(1,abs(trace))
                row['spectral_norm_asymmetry']=trace
            row['full_Lambda_norm2']=full
        rows.append(row)
    delta=cal['delta_s'];prediction=4*(delta-.5)
    ratio=abs(delta*(delta-1))/math.sqrt(24*delta*(delta-.5))
    for c in json.loads((a.primary/'scalar_chains.json').read_text(encoding='utf-8')):
        assert abs(c['level2_scalar_K2_prediction']-prediction)<1e-10
        assert abs(c['predicted_Gamma0_ratio_to_S']-ratio)<1e-10
    result=dict(status='PASS',scope='independent raw scalar lowering and formula replay, no CFT certification',
                N=cal['N'],g=cal['g'],extended=bool(a.extended),rows=rows,
                level2_K2_prediction=prediction,level2_Gamma_ratio_prediction=ratio,
                primary_summary_sha256=hashlib.sha256((a.primary/'summary.json').read_bytes()).hexdigest())
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
