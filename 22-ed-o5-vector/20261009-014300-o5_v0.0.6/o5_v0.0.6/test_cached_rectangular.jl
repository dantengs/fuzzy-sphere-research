using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Test, TOML
include(joinpath(@__DIR__,"..","o5_v0.0.2","model_222.jl"))
include(joinpath(@__DIR__,"..","o5_v0.0.4","basis_pruned.jl"))
include(joinpath(@__DIR__,"observables_222.jl"))
include(joinpath(@__DIR__,"cached_rectangular.jl"))
using .O5Model222, .O5PrunedBasis, .O5Observables222, .O5CachedRectangular
FuzzifiED.ElementType=Float64
FuzzifiED.NumThreads=1
FuzzifiED.SilentStd=true
FuzzifiED.ObsMomIncr=true
BLAS.set_num_threads(1)
Random.seed!(20261005)

const BLOCKS=Dict{NTuple{4,Int},Any}()
function block(n,L,q,p)
    get!(BLOCKS,(n,L,q,p)) do
        segments=build_pruned_segments(n;L,q1=q,q2=0,parity=p,num_th=1,collect_after_segment=false)
        (;segments,space=build_pruned_space(segments))
    end
end

function compare_case(source,target,cpd,name;rank2=0,max_cache_entries=20000)
    operators=BuildSegOperators(source.segments.spaces,target.segments.spaces,cpd;
                  ident_seg=[1,2,3],num_th=1,disp_std=false)
    reference=BuildCompOperator(source.space,target.space,cpd,operators,rank2;num_th=1,disp_std=false)
    cached,diagnostics=build_cached_rectangular(source.space,target.space,cpd,operators;
                         rank2,max_cache_entries,num_th=1)
    @test cached.cpspd===source.space
    @test cached.cpspf===target.space
    @test cached.ltot==reference.ltot==rank2
    @test cached.colptr==reference.colptr
    @test cached.rowid==reference.rowid
    @test cached.idel==reference.idel
    @test cached.coeff==reference.coeff
    @test cached.wklist==reference.wklist
    entries=negative_zeros=0
    for d in 1:cached.nd,e in eachindex(cached.mat9j[d])
        a=cached.mat9j[d][e];b=reference.mat9j[d][e]
        @test size(a)==size(b)
        bits=reinterpret(UInt64,vec(a));reference_bits=reinterpret(UInt64,vec(b))
        @test bits==reference_bits
        entries+=length(bits)
        negative_zeros+=count(==(UInt64(0x8000000000000000)),bits)
    end
    error=0.0
    for _ in 1:4
        x=normalize(randn(source.space.dim))
        a=*(cached,x;num_th=1);b=*(reference,x;num_th=1)
        @test length(a)==target.space.dim
        error=max(error,norm(a-b)/max(1,norm(b)))
    end
    @test error<1e-12
    cm=Matrix(cached;num_th=1,disp_std=false)
    rm=Matrix(reference;num_th=1,disp_std=false)
    @test size(cm)==(target.space.dim,source.space.dim)
    matrix_error=norm(cm-rm)/max(1,norm(rm))
    @test matrix_error<1e-12
    @test diagnostics["cache_entries"]<=max_cache_entries
    @test !diagnostics["cache_retained_in_operator"]
    if source.space===target.space
        wrapped,_=build_cached_rectangular(source.space,cpd,operators;rank2,max_cache_entries)
        @test wrapped.rowid==cached.rowid
    end
    result=Dict("name"=>name,"status"=>"passed","rank2"=>rank2,
                "source_dimension"=>source.space.dim,"target_dimension"=>target.space.dim,
                "angular_matrices_UInt64_bitwise_equal"=>true,"angular_entries_checked"=>entries,
                "negative_zero_entries_checked"=>negative_zeros,
                "random_action_relative_error"=>error,"matrix_relative_error"=>matrix_error,
                "diagnostics"=>diagnostics)
    println("CACHED_RECTANGULAR_PASS ",name," dims=",size(cm)," entries=",entries," error=",error)
    return result,cm
end

cases=Dict{String,Any}[]
for n in (isempty(ARGS) ? [3,4] : parse.(Int,ARGS))
    model=build_model(n);c2=build_casimir(n);plus=build_vector_plus(n);minus=build_vector_minus(n)
    blocks=[block(n,0,q,p) for (q,p) in ((0,0),(1,1),(2,0))]
    for (label,cpd) in (("H",model.hamiltonian),("C2",c2.couplings)),q in 0:2
        result,_=compare_case(blocks[q+1],blocks[q+1],cpd,"n$(n)_L0_q$(q)_$(label)")
        push!(cases,result)
    end
    for q in 0:1
        result,p=compare_case(blocks[q+1],blocks[q+2],plus.couplings,"n$(n)_Oplus_$(q)_to_$(q+1)")
        push!(cases,result)
        reverse,m=compare_case(blocks[q+2],blocks[q+1],minus.couplings,"n$(n)_Ominus_$(q+1)_to_$(q)")
        push!(cases,reverse)
        @test norm(m-p')<1e-11
        if q==1
            @test result["diagnostics"]["negative_source_fermion_sign_blocks"]>0
        end
    end
end

# Same-space L=1 and an actual L=0 -> L=1 rank-one operator exercise the
# independent source/target ltot and nonzero total operator rank paths.
n=4;model=build_model(n);c2=build_casimir(n)
l0=block(n,0,0,0);l1=block(n,1,0,0)
for (label,cpd) in (("H",model.hamiltonian),("C2",c2.couplings))
    result,_=compare_case(l1,l1,cpd,"n4_L1_$(label)")
    push!(cases,result)
end
mode=(im)^(n-1)*GetDensityMod(n,2,Matrix{Float64}(I,2,2);mom_incr=true)
rank_one=SingleSegCouple(3,1,mode,2,zeros(Int64,5))
result,_=compare_case(l0,l1,rank_one,"n4_rank1_L0_to_L1";rank2=2,max_cache_entries=0)
push!(cases,result)
@test result["diagnostics"]["cache_entries"]==0
setprecision(BigFloat,160) do
    result,_=compare_case(l0,l1,rank_one,"n4_rank1_precision160";rank2=2,max_cache_entries=3)
    @test result["diagnostics"]["cache_BigFloat_precision_bits"]==160
    push!(cases,result)
end

open(joinpath(@__DIR__,"test_cached_rectangular.toml"),"w") do io
    TOML.print(io,Dict("status"=>"passed","cases"=>cases,
                      "scope"=>"small native correctness only; timings are not performance benchmarks"))
end
