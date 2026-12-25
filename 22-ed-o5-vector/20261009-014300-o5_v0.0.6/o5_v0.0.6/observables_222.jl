module O5Observables222

using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra
include(joinpath(@__DIR__,"..","o5_v0.0.2","model_222.jl"))
const Model=O5Model222

export build_casimir, build_vector_plus, build_vector_minus, build_observable_operator

"""Unitary U taking weight coordinates to Cartesian coordinates: cart=U*weight."""
function weight_unitary()
    u=Matrix{ComplexF64}(I,6,6)
    for (a,b) in ((1,2),(3,4))
        u[a,a]=u[a,b]=1/sqrt(2)
        u[b,a]=im/sqrt(2);u[b,b]=-im/sqrt(2)
    end
    return u
end

function casimir_generators()
    u=weight_unitary();generators=Matrix{ComplexF64}[]
    for a in 1:5,b in a+1:5
        q=zeros(ComplexF64,6,6);q[a,b]=-im;q[b,a]=im
        push!(generators,u'*q*u)
    end
    single=sum(q*q for q in generators)/2
    norm(single-Diagonal([2.,2.,2.,2.,2.,0.]))<1e-13 || error("wrong Casimir normalization")
    return generators
end

function _c2_cross_channels(n,p,q)
    identities=(Matrix{Float64}(I,2,2),Matrix{Float64}(I,2,2),[1. 0.;0. 0.])
    metrics=([0. 1.;1. 0.],[0. 1.;1. 0.],[1. 0.;0. 0.])
    density_p=GetDensityMod(n,2,identities[p];mom_incr=true)
    density_q=GetDensityMod(n,2,identities[q];mom_incr=true)
    pair_p=GetPairingMod(n,2,metrics[p];mom_incr=true)
    pair_q=GetPairingMod(n,2,metrics[q];mom_incr=true)
    transfer=zeros(Int64,5,2)
    transfer[1,:]=[2,-2];transfer[5,:]=[2,-2]
    modes=((density_p,density_q,zeros(Int64,5,2)),
           (pair_p',pair_q,transfer),(pair_p,pair_q',-transfer))
    result=CoupleDecomp[]
    for (a,b,shift) in modes,rank in 0:n-1
        l2=2rank
        two=CoupleDecomps([a,b],[[l2 l2;l2 0]],[1.],shift)
        append!(result,InsertSegment(3,[p,q],two))
    end
    return result
end

function _project_channels(full,candidates)
    target=Model.coefficient_map(full);residual=copy(target)
    selected=CoupleDecomp[]
    for base in candidates
        expansion=Model.coefficient_map(Model.expand_couplings([base]))
        norm2=sum(abs2,values(expansion))
        norm2<1e-25 && continue
        coefficient=sum(conj(value)*get(target,key,0im) for (key,value) in expansion)/norm2
        abs(coefficient)<1e-14 && continue
        base.coeff*=coefficient
        push!(selected,base)
        for (key,value) in expansion
            residual[key]=get(residual,key,0im)-coefficient*value
        end
    end
    residual_error=maximum(abs,values(residual);init=0.)
    residual_error<2e-11 || error("observable tensor family incomplete: $residual_error")
    return selected
end

"""Global SO(5) C2 = 1/2 sum_{a<b} E(Q_ab)^2, vector eigenvalue 2.

Q_ab=-i(|a><b|-|b><a|), transformed to (+e1,-e1,+e2,-e2,z,s).
Scalar flavour is inert. One-body contractions are retained by full normal
ordering before decomposition. Production uses only Terms and small orbital
tensor expansions; no many-body Fock basis is generated here.
"""
function build_casimir(n::Int)
    n>=3 || throw(ArgumentError("Norb>=3 required"))
    generators=casimir_generators()
    full=SimplifyTerms(sum(GetPolTerms(n,6,q)^2 for q in generators)/2)
    intra,cross=Model.split_support(full)
    couplings=CoupleDecomp[]
    for p in 1:3
        isempty(intra[p]) || append!(couplings,SingleSegCouple(3,p,intra[p],zeros(Int64,5)))
    end
    for p in 1:3,q in p+1:3
        isempty(cross[(p,q)]) && continue
        append!(couplings,_project_channels(cross[(p,q)],_c2_cross_channels(n,p,q)))
    end
    reconstruction=Model.coefficient_error(Model.expand_couplings(couplings),full)
    reconstruction<2e-11 || error("Casimir reconstruction failed: $reconstruction")
    return (couplings=couplings,full_terms=full,
            diagnostics=(name="SO5_C2",single_particle_vector_C2=2.,scalar_C2=0.,
                coefficient_reconstruction_error=reconstruction,channels=length(couplings),
                orbital_rank=0,total_quantum_shift=[0,0,0,0,0],normal_order_contractions_retained=true))
end

"""O_+ = normalization * sum_m(c†_{m,+e1}c_{m,s}+c†_{m,s}c_{m,-e1}).

The default 1/(n*sqrt(4pi)) matches the historical spatial-l=0 vector density.
There is no extra O(5) CG correction here: the old tensor OPE ratio's 1/sqrt(2)
belongs to postprocessing, not this microscopic operator.

Both A/C factors are odd. The coefficient projection includes their operator
ordering signs, while CompOperator must still apply its graded tensor-product
sign from the actual source particle-number sectors. Never treat them as the
all-even factors used in the Hamiltonian.
"""
function _build_vector(n::Int,direction::Int;normalization::Real=1/(n*sqrt(4pi)))
    n>=3 || throw(ArgumentError("Norb>=3 required"))
    isfinite(normalization) || throw(ArgumentError("normalization must be finite"))
    direction in (-1,1) || throw(ArgumentError("vector weight must be +1 or -1"))
    created,removed=direction==1 ? (1,2) : (2,1)
    mplus=zeros(Float64,6,6);mplus[created,6]=1;mplus[6,removed]=1
    full=normalization*GetPolTerms(n,6,mplus)
    aplus=GetElectronMod(n,2,created;mom_incr=true)
    aminus=GetElectronMod(n,2,removed;mom_incr=true)
    scalar=GetElectronMod(n,2,2;mom_incr=true)
    forward=zeros(Int64,5,2);forward[1,:]=[1,-1]
    forward[3,:]=[direction,0];forward[5,:]=[1,0]
    backward=zeros(Int64,5,2);backward[1,:]=[-1,1]
    backward[3,:]=[direction,0];backward[5,:]=[-1,0]
    rank2=n-1
    candidates=CoupleDecomp[]
    for (a,c,shift) in ((aplus',scalar,forward),(aminus,scalar',backward))
        two=CoupleDecomps([a,c],[[rank2 rank2;rank2 0]],[1.],shift)
        append!(candidates,InsertSegment(3,[1,3],two))
    end
    couplings=_project_channels(full,candidates)
    reconstruction=Model.coefficient_error(Model.expand_couplings(couplings),full)
    reconstruction<2e-11 || error("vector insertion reconstruction failed: $reconstruction")
    return (couplings=couplings,full_terms=full,
            diagnostics=(name=direction==1 ? "O_plus_spatial_l0" : "O_minus_spatial_l0",normalization=Float64(normalization),
                coefficient_reconstruction_error=reconstruction,channels=length(couplings),
                orbital_rank=0,total_quantum_shift=[0,0,direction,0,1],
                odd_local_fermion_factors=true,requires_vendor_graded_sign=true))
end

build_vector_plus(n::Int;normalization::Real=1/(n*sqrt(4pi)))=_build_vector(n,1;normalization)
"""The independent minus-weight construction, equal to O_plus† for real normalization."""
build_vector_minus(n::Int;normalization::Real=1/(n*sqrt(4pi)))=_build_vector(n,-1;normalization)

"""Build same-space or rectangular observable using authoritative vendor paths.

Do not copy a source-only ident_seg into a rectangular build: A and B can be
identical in the source but distinct in the target. We conservatively keep all
three parts distinct; within-part decomposition reuse remains available.
"""
function build_observable_operator(source_segments,source_space,target_segments,target_space,observable;num_th::Int=1)
    source_segments.n==target_segments.n || throw(ArgumentError("source/target Norb mismatch"))
    source_space.np==target_space.np==3 || throw(ArgumentError("three segments required"))
    source_space.ltot==target_space.ltot || throw(ArgumentError("current observables have orbital rank zero"))
    num_th>=1 || throw(ArgumentError("num_th>=1 required"))
    cpd=observable.couplings
    operators=BuildSegOperators(source_segments.spaces,target_segments.spaces,cpd;
                 ident_seg=[1,2,3],num_th,disp_std=false)
    operator=BuildCompOperator(source_space,target_space,cpd,operators,0;num_th,disp_std=false)
    return (operator=operator,segment_operators=operators,
            diagnostics=(source_dimension=source_space.dim,target_dimension=target_space.dim,
                         ident_seg=[1,2,3],spatial_rank=0,graded_signs="vendor CompOperator"))
end

end # module
