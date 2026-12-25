module VectorSeed
using LinearAlgebra
include("angular_coefficients.jl")
export seed_data, seed_matrix, two_particle_seed

"""Orbital wavefunction of a normalized two-particle highest-weight seed.

For vector R=(1,0) the state is sum(S[a,b] c†[a,1] c†[b,2])|vac>,
with Sp4 weight (1,1). Symmetric orbital S gives the antisymmetric,
symplectic-traceless flavour pair. For adjoint R=(1,1), S is antisymmetric
and the state is sum(S[a,b] c†[a,1] c†[b,1])|vac>/sqrt(2), of Sp4 weight
(2,0). Every allowed ell is required for completeness.
This is an N-by-N two-particle coefficient, never a many-body embedding.
"""
function seed_matrix(N::Int,ell::Int,M::Int;R=(1,0))
    N>0 || throw(ArgumentError("N must be positive"))
    R in ((1,0),(1,1)) || throw(ArgumentError("two-particle seeds support vector/adjoint only"))
    parity=R==(1,0) ? 0 : 1
    0<=ell<N && mod(N-1-ell,2)==parity && abs(M)<=ell ||
        throw(ArgumentError("invalid orbital two-particle multiplet"))
    [cg2(N-1,2a-N+1,N-1,2b-N+1,2ell,2M) for a=0:N-1,b=0:N-1]
end

"""Lowest-particle-number primitive vector module, including all L.

External SO5 row-length labels: vector R=(1,0), Sp4 weight=(1,1);
adjoint R=(1,1), Sp4 weight=(2,0). The adjoint uses antisymmetric orbital
S and the normalized seed sum(S[a,b] c†[a,1] c†[b,1])/sqrt(2).

p counts ADDED invariant pairs: physicalNe = 2 + 2p, and p=0 here.
D is empty because invariant-pair annihilation kills this whole seed module.
E uses <Lo Mo|T[k,q]|Li Mi> = CG(Li Mi,k q|Lo Mo) E[(Lo,Li,k)].
The seed multiplicity is one for each ell in Sym² (vector) or wedge²
(adjoint) of orbital spin (N-1)/2.
General nontrivial R requires its own complete primitive module.
"""
function seed_data(N::Int;R=(1,0))
    N>0 || throw(ArgumentError("N must be positive"))
    R in ((1,0),(1,1)) || throw(ArgumentError("two-particle seeds support vector/adjoint only"))
    allowed=collect((N-1+(R==(1,1)))%2:2:N-1)
    isempty(allowed) && throw(ArgumentError("empty two-particle seed at this N and R"))
    dims=Dict(ell=>1 for ell in allowed)
    E=Dict{NTuple{3,Int},Matrix{Float64}}()
    for Lo in allowed,Li in allowed,k=abs(Lo-Li):min(N-1,Lo+Li)
        Mo=Lo;Mi=Li;q=Mo-Mi
        angular=cg2(2Li,2Mi,2k,2q,2Lo,2Mo)
        abs(angular)>1e-14 || error("vanishing stretched seed CG")
        So=seed_matrix(N,Lo,Mo;R);Si=seed_matrix(N,Li,Mi;R)
        t=orbital_tensor(N,k,q)
        rme=dot(So,t*Si+Si*transpose(t))/angular
        E[(Lo,Li,k)]=reshape([rme],1,1)
    end
    scalar_error=maximum(abs(E[(L,L,0)][1,1]-2/sqrt(N)) for L in allowed)
    scalar_error<2e-11 || error("two-particle seed number operator failed")
    (;R,sp4_weight=R==(1,0) ? (1,1) : (2,0),p=0,seed_particles=2,physicalNe=2,dims,
      D=Dict{NTuple{3,Int},Matrix{Float64}}(),E,
      checks=Dict("seed_particle_number"=>2,"seed_L"=>allowed,
          "seed_dimension_sum_multiplicities"=>length(allowed),
          "number_operator_error"=>scalar_error,
          "scope"=>"Complete two-particle primitive module; higher layers require independent character-rank and CAR verification"))
end
two_particle_seed(N::Int;R=(1,0))=seed_data(N;R)
end
