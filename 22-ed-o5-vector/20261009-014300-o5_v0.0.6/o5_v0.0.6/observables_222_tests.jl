using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Test, TOML
include(joinpath(@__DIR__,"..","o5_v0.0.2","model_222.jl"))
include(joinpath(@__DIR__,"..","o5_v0.0.4","basis_pruned.jl"))
include(joinpath(@__DIR__,"observables_222.jl"))
using .O5Model222, .O5PrunedBasis, .O5Observables222
FuzzifiED.ElementType=Float64
FuzzifiED.NumThreads=1
FuzzifiED.SilentStd=true
FuzzifiED.ObsMomIncr=true
BLAS.set_num_threads(1)

native_matrix(source,target,terms)=Matrix(OpMat(Operator(source,target,terms);num_th=1,disp_std=false))

"""Independent six-flavour fixed-M Fock construction, exclusively tiny tests."""
function native_block(n,q1,parity,model,casimir)
    qns=[GetNeQNDiag(6n),GetLz2QNDiag(n,6),
         GetFlavQNDiag(n,6,[1,-1,0,0,0,0],1),
         GetFlavQNDiag(n,6,[0,0,1,-1,0,0],2),
         GetFlavQNDiag(n,6,[1,1,1,1,1,0],0,2)]
    basis=Basis(Confs(6n,Int64[n,0,q1,0,parity],qns;num_th=1,disp_std=false))
    l2=native_matrix(basis,basis,GetL2Terms(GetLzLpTerms(n,6)))
    spectrum=eigen(Hermitian(l2))
    q=spectrum.vectors[:,abs.(spectrum.values).<1e-9]
    h=q'*native_matrix(basis,basis,model.full_hamiltonian)*q
    c=q'*native_matrix(basis,basis,casimir.full_terms)*q
    return (;basis,q,h,c,dimension=size(q,2))
end

function coupled_block(n,q1,parity,model,casimir)
    segments=build_pruned_segments(n;L=0,q1,q2=0,parity,num_th=1,collect_after_segment=false)
    space=build_pruned_space(segments)
    h=Matrix(build_observable_operator(segments,space,segments,space,
             (couplings=model.hamiltonian,);num_th=1).operator;num_th=1,disp_std=false)
    c=Matrix(build_observable_operator(segments,space,segments,space,casimir;
             num_th=1).operator;num_th=1,disp_std=false)
    return (;segments,space,h,c,dimension=space.dim)
end

function low_irrep_clusters(block,cvalue;levels=2)
    ce=eigen(Hermitian(block.c))
    selected=findall(x->abs(x-cvalue)<1e-7,ce.values)
    isempty(selected) && error("required C2=$cvalue subspace missing")
    sub=ce.vectors[:,selected]
    h=eigen(Hermitian(sub'*block.h*sub))
    result=Matrix{eltype(sub)}[]
    first=1
    while first<=length(h.values) && length(result)<levels
        last=first
        while last<length(h.values) && abs(h.values[last+1]-h.values[first])<1e-8
            last+=1
        end
        push!(result,sub*h.vectors[:,first:last])
        first=last+1
    end
    return result
end

function invariant_amplitudes(blocks,transitions)
    singlets=low_irrep_clusters(blocks[1],0.;levels=2)
    length(singlets)>=2 || error("two singlet energy clusters required for test")
    phi=only(low_irrep_clusters(blocks[2],2.;levels=1))
    tensor=only(low_irrep_clusters(blocks[3],5.;levels=1))
    dimensions=[size(singlets[1],2),size(singlets[2],2),size(phi,2),size(tensor,2)]
    all(==(1),dimensions) || error("cluster norm is not an individual OPE coefficient: dimensions=$dimensions")
    denominator=norm(phi'*transitions[1]*singlets[1])^2
    denominator>1e-20 || error("vacuum/vector amplitude vanishes")
    scalar=norm(phi'*transitions[1]*singlets[2])^2
    st=norm(tensor'*transitions[2]*phi)^2
    return Dict("vacuum_vector_squared_norm"=>denominator,
                "S_vector_squared_norm"=>scalar,"vector_T2_squared_norm"=>st,
                "vacuum_cluster_dimension"=>dimensions[1],"S_cluster_dimension"=>dimensions[2],
                "phi_cluster_dimension"=>dimensions[3],"T2_cluster_dimension"=>dimensions[4],
                "lambda_S_cluster_norm_ratio"=>sqrt(scalar/denominator),
                "lambda_T2_bootstrap_cluster_norm_ratio"=>sqrt(st/denominator)/sqrt(2))
end

function run_case(n)
    model=build_model(n);casimir=build_casimir(n);insertion=build_vector_plus(n)
    minus=build_vector_minus(n)
    legacy_c2=2*GetC2Terms(n,6,O5Observables222.casimir_generators())
    legacy_c2_error=coefficient_error(casimir.full_terms,legacy_c2)
    @test legacy_c2_error<2e-11
    mplus=zeros(Float64,6,6);mplus[1,6]=1;mplus[6,2]=1
    legacy_vector=GetComponent(GetDensityObs(n,6,mplus;norm_r2=Float64(n),mom_incr=true),0,0)
    density_normalization_error=coefficient_error(insertion.full_terms,legacy_vector)
    @test density_normalization_error<2e-11
    @test coefficient_error(minus.full_terms,insertion.full_terms')<2e-11
    @test coefficient_error(expand_couplings(casimir.couplings),casimir.full_terms)<2e-11
    @test coefficient_error(expand_couplings(insertion.couplings),insertion.full_terms)<2e-11
    @test coefficient_error(casimir.full_terms,casimir.full_terms')<2e-11
    native=[native_block(n,q,p,model,casimir) for (q,p) in ((0,0),(1,1),(2,0))]
    coupled=[coupled_block(n,q,p,model,casimir) for (q,p) in ((0,0),(1,1),(2,0))]
    sector_results=Dict{String,Any}[]
    for (q,a,b) in zip(0:2,native,coupled)
        @test a.dimension==b.dimension
        h_error=maximum(abs.(eigvals(Hermitian(a.h))-eigvals(Hermitian(b.h)));init=0.)
        c_error=maximum(abs.(eigvals(Hermitian(a.c))-eigvals(Hermitian(b.c)));init=0.)
        @test h_error<1e-10
        @test c_error<1e-9
        herm=norm(b.c-b.c')/max(1,norm(b.c))
        comm=norm(b.h*b.c-b.c*b.h)/max(1,norm(b.h)*norm(b.c))
        @test herm<1e-11
        @test comm<1e-10
        push!(sector_results,Dict("Q1"=>q,"dimension"=>a.dimension,"H_spectrum_error"=>h_error,
                                  "C2_spectrum_error"=>c_error,"C2_hermiticity_error"=>herm,
                                  "H_C2_commutator_relative_error"=>comm))
    end
    native_transitions=Matrix{Float64}[];coupled_transitions=Matrix{Float64}[]
    transition_errors=Float64[];adjoint_errors=Float64[]
    for i in 1:2
        a,b=native[i],native[i+1]
        push!(native_transitions,b.q'*native_matrix(a.basis,b.basis,insertion.full_terms)*a.q)
        x,y=coupled[i],coupled[i+1]
        rect=build_observable_operator(x.segments,x.space,y.segments,y.space,insertion;num_th=1)
        matrix=Matrix(rect.operator;num_th=1,disp_std=false)
        push!(coupled_transitions,matrix)
        error=maximum(abs.(svdvals(native_transitions[end])-svdvals(matrix));init=0.)
        @test error<1e-10
        # An independently generated reverse native operator is the adjoint.
        reverse=a.q'*native_matrix(b.basis,a.basis,insertion.full_terms')*b.q
        @test norm(reverse-native_transitions[end]')<1e-11
        coupled_reverse=Matrix(build_observable_operator(y.segments,y.space,x.segments,x.space,minus;
                    num_th=1).operator;num_th=1,disp_std=false)
        adjoint_error=norm(coupled_reverse-matrix')/max(1,norm(matrix))
        @test adjoint_error<1e-11
        push!(adjoint_errors,adjoint_error)
        push!(transition_errors,error)
    end
    na=invariant_amplitudes(native,native_transitions)
    ca=invariant_amplitudes(coupled,coupled_transitions)
    amplitude_error=maximum(abs(na[k]-ca[k])/max(1,abs(na[k])) for k in keys(na))
    @test amplitude_error<1e-9
    report=Dict("Norb"=>n,"status"=>"passed","C2_vector_normalization"=>2.,
                "Oplus_normalization"=>insertion.diagnostics.normalization,
                "legacy_density_absolute_normalization_error"=>density_normalization_error,
                "legacy_2GetC2Terms_error"=>legacy_c2_error,
                "casimir_coefficient_error"=>casimir.diagnostics.coefficient_reconstruction_error,
                "Oplus_coefficient_error"=>insertion.diagnostics.coefficient_reconstruction_error,
                "sectors"=>sector_results,"transition_singular_value_errors"=>transition_errors,
                "coupled_forward_reverse_adjoint_errors"=>adjoint_errors,
                "gauge_invariant_amplitude_error"=>amplitude_error,
                "native_amplitudes"=>na,"coupled_amplitudes"=>ca,
                "validation_scope"=>"tiny native six-flavour Fock oracle; no Fock embedding in production")
    println("OBSERVABLE_222_PASS N=",n," rectangular_errors=",transition_errors,
            " invariant_amplitude_error=",amplitude_error)
    return report
end

# Run explicitly only after the coordinating task grants the Julia test slot.
cases=[run_case(n) for n in (isempty(ARGS) ? [3,4] : parse.(Int,ARGS))]
open(joinpath(@__DIR__,"observables_222_tests.toml"),"w") do io
    TOML.print(io,Dict("status"=>"passed","cases"=>cases))
end
