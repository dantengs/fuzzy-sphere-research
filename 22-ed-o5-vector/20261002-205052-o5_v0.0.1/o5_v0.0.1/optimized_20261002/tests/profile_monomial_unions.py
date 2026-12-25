"""Count exact opportunities before evaluating any inserted Gram matrices."""
from pathlib import Path
import sys,json
import numpy as np
BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE))
from contractions.coupled_basis import build_contracted_basis
from contractions.hamiltonian import density_mode,vector_flavour_modes,insert_onebody

def pair_nv(kernel,pair):
    a=sum(np.kron(k,f) for k,f in kernel.factors(pair))
    return frozenset(int(i%6<5)+int(j%6<5) for i,j in zip(*np.nonzero(a)))

def word_nv(kernel,word,cache):
    result={0}
    for p in word:
        if p not in cache:cache[p]=pair_nv(kernel,p)
        result={a+b for a in result for b in cache[p]}
    return frozenset(result)

def main():
    canonical='--canonical' in sys.argv
    if canonical:
        from optimized_20261002.fast_kernel import FastPairKernel
        from optimized_20261002.canonical_pairs import CanonicalSingletInsertions
        options={'kernel_factory':FastPairKernel}
    else:options={}
    results=[]
    for n in (4,6):
        b=build_contracted_basis(n,0,'singlet',max_seconds=60,**options)
        inserter=CanonicalSingletInsertions(b) if canonical else None
        cache={}
        for l in range(n):
            for name,g in [('density',np.eye(6))]+([('gradient',vector_flavour_modes()[-1])] if l else []):
                replacements={}
                if canonical:
                    polys=[inserter.insert(p,density_mode(n,l,0),g,name,l,0) for p in b.polynomials]
                else:
                    polys=[insert_onebody(b.engine.kernel,p,density_mode(n,l,0),g,replacement_cache=replacements)
                           for p in b.polynomials]
                words=sorted(set().union(*(set(p) for p in polys)))
                counts=[len(p) for p in polys]
                before=sum(counts[i]*counts[j] for i in range(len(counts)) for j in range(i,len(counts)))
                sectors=[word_nv(b.engine.kernel,w,cache) for w in words]
                eligible=sum(bool(sectors[i]&sectors[j]) for i in range(len(words)) for j in range(i,len(words)))
                results.append(dict(n=n,l=l,component=name,before=before,unique_words=len(words),
                                    unique_upper=len(words)*(len(words)+1)//2,eligible_upper=eligible))
    name='union_profile_canonical.json' if canonical else 'union_profile.json'
    (Path(__file__).parent/name).write_text(json.dumps(results,indent=2)+'\n')
    for n in (4,6):
        rr=[r for r in results if r['n']==n]
        print(n,{k:sum(r[k] for r in rr) for k in ('before','unique_upper','eligible_upper')})

if __name__=='__main__':main()
