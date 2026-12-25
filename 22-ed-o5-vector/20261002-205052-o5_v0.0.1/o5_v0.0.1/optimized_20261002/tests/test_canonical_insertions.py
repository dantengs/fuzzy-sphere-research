"""Independent sparse-Fock insertion oracle; test-only occupation expansions."""
from pathlib import Path
import sys,json
import numpy as np
BASE=Path(__file__).resolve().parents[2];sys.path.insert(0,str(BASE))
from contractions.coupled_basis import build_contracted_basis
from contractions.hamiltonian import density_mode,vector_flavour_modes
from optimized_20261002.canonical_pairs import CanonicalSingletInsertions
from optimized_20261002.fast_kernel import FastPairKernel
from direct_basis import PairCache,evaluate,apply_one_body,wedge_sign

def expand(poly,kernel):
    pairs={};out={}
    for word,coefficient in poly.items():
        state={0:coefficient}
        for pair in word:
            if pair not in pairs:
                a=sum(np.kron(k,f) for k,f in kernel.factors(pair))
                pairs[pair]={(1<<i)|(1<<j):a[i,j] for i in range(len(a)) for j in range(i+1,len(a)) if a[i,j]!=0}
            new={}
            for x,v in state.items():
                for y,w in pairs[pair].items():
                    if not x&y:new[x|y]=new.get(x|y,0j)+v*w*wedge_sign(x,y)
            state=new
        for x,v in state.items():out[x]=out.get(x,0j)+v
    return out

def main():
    basis=build_contracted_basis(4,0,'singlet',kernel_factory=FastPairKernel)
    helper=CanonicalSingletInsertions(basis);legacy=PairCache(4)
    focks=[{k:v/z for k,v in evaluate(label,0,legacy,{}).items()} for label,z in zip(basis.labels,basis.norms)]
    error=0.;cases=0
    for l in range(4):
        for component,g in [('density',np.eye(6))]+([('gradient',vector_flavour_modes()[-1])] if l else []):
            o=density_mode(4,l,0);h=np.kron(o,g)
            entries=[(int(i),int(j),h[i,j]) for i,j in zip(*np.nonzero(h))]
            for poly,fock in zip(basis.polynomials,focks):
                inserted=helper.insert(poly,o,g,component,l,0)
                actual=expand(inserted,basis.engine.kernel)
                expected=apply_one_body(fock,entries)
                err=max((abs(actual.get(k,0j)-expected.get(k,0j)) for k in actual.keys()|expected.keys()),default=0.)
                error=max(error,err);cases+=1
    assert error<1e-12
    result={'cases':cases,'max_sparse_fock_amplitude_error':error,'canonical':helper.stats()}
    (Path(__file__).parent/'canonical_insertions_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
