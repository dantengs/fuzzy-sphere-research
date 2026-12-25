using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Test, TOML
include(joinpath(@__DIR__,"..","o5_v0.0.2","basis_222.jl"))
include(joinpath(@__DIR__,"..","o5_v0.0.2","model_222.jl"))
include(joinpath(@__DIR__,"..","o5_v0.0.2","prepared_action.jl"))
include(joinpath(@__DIR__,"basis_pruned.jl"))
using .O5Basis222, .O5Model222, .O5PreparedAction, .O5PrunedBasis

FuzzifiED.ElementType=Float64
FuzzifiED.NumThreads=1
FuzzifiED.SilentStd=true
FuzzifiED.ObsMomIncr=true
BLAS.set_num_threads(1)
Random.seed!(20261004)

function make_operator(segments,space,model)
    operators=BuildSegOperators(segments.spaces,model.hamiltonian;
                  ident_seg=segments.ident_seg,num_th=1,disp_std=false)
    return BuildCompOperator(space,model.hamiltonian,operators;num_th=1)
end

function channel_coordinates(space)
    labels=Tuple[]
    for sector in axes(space.idsec,2), channel in eachindex(space.chs[sector])
        charges=Tuple(Tuple(space.sgsp[p].sec[:,space.idsec[p,sector]]) for p in 1:3)
        push!(labels,(charges,Tuple(vec(space.chs[sector][channel])),
                      space.ptr_st[sector][channel+1]-space.ptr_st[sector][channel]))
    end
    return labels
end

function plain(x)
    if x isa NamedTuple || x isa AbstractDict
        return Dict(string(k)=>plain(v) for (k,v) in pairs(x))
    elseif x isa AbstractVector || x isa Tuple
        return plain.(collect(x))
    end
    return x
end

function check_metadata(segments)
    n=segments.n;L=segments.target_L
    @test all(k->mod(k,2)==mod(n-segments.q1-segments.q2,2),segments.spaces[3].sec[1,:])
    for space in segments.spaces
        offset=1
        for i in axes(space.sec,2)
            @test first(space.ptr_st[i])==offset
            @test last(space.ptr_st[i])-first(space.ptr_st[i])==size(space.sts[i],2)
            @test size(space.sts[i],1)==space.bs[i].dim
            @test all(j2->j2<=2L+(n-space.sec[1,i])*(n-1),space.l_rng[i])
            for (j,j2) in enumerate(space.l_rng[i])
                @test space.l_lookup[i][j2]==j
            end
            if space.sec[2,i]==0
                @test size(space.sts1[i],2)==size(space.sts[i],2)
                @test size(space.sts1[i],1)==space.bs1[i].dim
            end
            @test norm(space.sts[i]'*space.sts[i]-I)<1e-10
            offset=last(space.ptr_st[i])
        end
    end
    @test_throws ArgumentError build_pruned_space(segments,L+1)
end

function test_sector(n,L,q1,q2,parity)
    started=time_ns()
    model=build_model(n)
    original=build_segments(n;q1,q2,parity,num_th=1)
    original_space=build_space(original,L)
    @test original_space.dim>0
    # Exact same local vectors: direct matrix/action comparison is meaningful.
    original_snapshot=[(copy(s.sec),[copy(a) for a in s.sts]) for s in original.spaces]
    pruned=prune_existing_segments(original;L)
    check_metadata(pruned)
    pruned_space=build_pruned_space(pruned)
    @test original_space.dim==pruned_space.dim
    @test channel_coordinates(original_space)==channel_coordinates(pruned_space)
    for p in 1:3
        @test original.spaces[p].sec==original_snapshot[p][1]
        @test original.spaces[p].sts==original_snapshot[p][2]
    end
    legacy=make_operator(original,original_space,model)
    reduced=make_operator(pruned,pruned_space,model)
    a=prepare_action(legacy);b=prepare_action(reduced)
    action_error=0.0
    for _ in 1:5
        x=normalize(randn(original_space.dim))
        action_error=max(action_error,norm(a*x-b*x)/max(1,norm(a*x)))
    end
    @test action_error<1e-12
    h0=Matrix(legacy;num_th=1,disp_std=false)
    h1=Matrix(reduced;num_th=1,disp_std=false)
    matrix_error=norm(h0-h1)/max(1,norm(h0))
    @test matrix_error<1e-12
    energies=eigvals(Symmetric(h0))
    spectrum_error=maximum(abs.(energies-eigvals(Symmetric(h1)));init=0.)
    @test spectrum_error<1e-10
    # Production path filters impossible Ne BEFORE local diagonalization.
    # Recomputed degenerate local eigenvectors may rotate, so compare all
    # eigenvalues rather than demanding equal raw coordinates in this check.
    production=build_pruned_segments(n;L,q1,q2,parity,num_th=1)
    check_metadata(production)
    production_space=build_pruned_space(production)
    @test production_space.dim==original_space.dim
    hp=Matrix(make_operator(production,production_space,model);num_th=1,disp_std=false)
    production_spectrum_error=maximum(abs.(energies-eigvals(Symmetric(hp)));init=0.)
    @test production_spectrum_error<1e-10
    result=Dict("Norb"=>n,"L"=>L,"Q1"=>q1,"Q2"=>q2,"Nv_mod2"=>parity,
        "status"=>"passed","dimension"=>original_space.dim,
        "random_action_relative_error"=>action_error,"matrix_relative_error"=>matrix_error,
        "complete_spectrum_error"=>spectrum_error,"production_complete_spectrum_error"=>production_spectrum_error,
        "seconds"=>(time_ns()-started)/1e9,"production_pruning"=>plain(production.pruning),
        "prune_existing_diagnostics"=>plain(pruned.pruning))
    println("PRUNING_TEST_PASS N=",n," L=",L," Q=",(q1,q2)," p=",parity,
            " dim=",original_space.dim," action_error=",action_error,
            " spectrum_error=",production_spectrum_error)
    return result
end

# Explicit invocation only. Do not start alongside another scale benchmark.
cases=[test_sector(4,0,0,0,0),test_sector(6,0,0,0,0),
       test_sector(4,0,1,0,1),test_sector(4,1,0,0,0)]
open(joinpath(@__DIR__,"pruning_tests.toml"),"w") do io
    TOML.print(io,Dict("status"=>"passed","cases"=>cases))
end
