# Algebraic, low-N operator checks, independent of any saved eigenspectrum.
include("/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
using .Tcc, LinearAlgebra
function term_error(a,b)
    da=Dict(Tuple(t.cstr)=>t.coeff for t in Tcc.SimplifyTerms(a))
    db=Dict(Tuple(t.cstr)=>t.coeff for t in Tcc.SimplifyTerms(b))
    maximum((abs(get(da,k,0im)-get(db,k,0im)) for k in union(keys(da),keys(db)));init=0.)
end
for N in (4,5)
    q=Tcc.qg_terms_gate(N)
    println("QG_FIERZ N=",N," error=",q.error," terms=",q.n_direct,"/",q.n_expanded)
    @assert q.error<1e-11 && q.n_direct==q.n_expanded
    nn,dd,c2=Tcc.build_terms(N)
    c2full=Tcc._expanded_coupling_terms(N,c2)
    c2direct=Tcc.GetC2Terms(N,4,:Sp)
    println("C2_DIRECT_SP N=",N," error=",term_error(c2full,c2direct))
    hfull=Tcc._expanded_coupling_terms(N,nn)
    hdirect=Tcc.GetDenIntTerms(N,4)
    println("H_DENSITY_DIRECT N=",N," error=",term_error(hfull,hdirect))
    omega=[0 0 1 0;0 0 0 1;0 0 0 0;0 0 0 0]
    pfull=Tcc._expanded_coupling_terms(N,dd)
    pdirect=Tcc.GetPairIntTerms(N,4,omega)
    println("H_PAIR_DIRECT N=",N," error=",term_error(pfull,pdirect))
end
