using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Test, TOML
include(joinpath(@__DIR__,"model_222.jl"))
include(joinpath(@__DIR__,"basis_222.jl"))
include(joinpath(@__DIR__,"prepared_action.jl"))
using .O5Model222, .O5Basis222, .O5PreparedAction
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
FuzzifiED.NumThreads=1
FuzzifiED.ObsMomIncr=true
BLAS.set_num_threads(1)
Random.seed!(20261003)

function synthetic_tests()
    maximum_error=0.0
    for T in (Float64,ComplexF64), number in 1:3
        mats=[randn(T,2,3),randn(T,3,2),randn(T,2,2)][1:number]
        input=randn(T,prod(size(a,2) for a in mats))
        output=zeros(T,prod(size(a,1) for a in mats))
        empty=zeros(T,0,0);coefficient=T(0.73)
        task=O5PreparedAction.TensorTask{T}(1:length(output),1:length(input),coefficient,
                 UInt8(number),mats[1],number>=2 ? mats[2] : empty,number==3 ? mats[3] : empty)
        # Generously sized tiny test scratch, unrelated to production sizing.
        O5PreparedAction.apply_tensor!(output,task,input,zeros(T,100),zeros(T,100),zeros(T,100))
        expected=coefficient*(number==1 ? mats[1] : kron(mats...))*input
        error=norm(output-expected)/max(1,norm(expected))
        maximum_error=max(maximum_error,error)
        @test error<1e-12
    end
    return maximum_error
end

function native_test(n)
    model=build_model(n)
    segments=build_segments(n;num_th=1)
    space=build_space(segments,0)
    sgop=BuildSegOperators(segments.spaces,model.hamiltonian;ident_seg=segments.ident_seg,num_th=1,disp_std=false)
    op=BuildCompOperator(space,model.hamiltonian,sgop;num_th=1)
    preparation=@timed action=prepare_action(op)
    error=hermiticity=0.0
    for _ in 1:6
        x=normalize(randn(space.dim));y=normalize(randn(space.dim))
        legacy=*(op,x;num_th=1);prepared=action*x
        error=max(error,norm(prepared-legacy)/max(1,norm(legacy)))
        hermiticity=max(hermiticity,abs(dot(y,prepared)-dot(action*y,x)))
    end
    @test error<1e-12
    @test hermiticity<1e-12
    uncoalesced=prepare_action(op;coalesce_scalars=false)
    x=normalize(randn(space.dim));y=similar(x)
    @test norm(uncoalesced*x-action*x)<1e-12
    # Warm every exact expression measured below before allocation accounting.
    for _ in 1:2
        *(op,x;num_th=1);action*x;mul!(y,action,x)
    end
    GC.gc()
    repetitions=5
    baseline=@timed for _ in 1:repetitions;*(op,x;num_th=1);end
    allocating=@timed for _ in 1:repetitions;action*x;end
    inplace=@timed for _ in 1:repetitions;mul!(y,action,x);end
    result=action_stats(action;original=op)
    merge!(result,Dict("Norb"=>n,"status"=>"passed","random_vector_relative_error"=>error,
        "bilinear_hermiticity_error"=>hermiticity,"prepare_seconds"=>preparation.time,
        "prepare_allocated_bytes"=>preparation.bytes,
        "legacy_bytes_per_call"=>baseline.bytes/repetitions,
        "prepared_allocating_bytes_per_call"=>allocating.bytes/repetitions,
        "prepared_inplace_bytes_per_call"=>inplace.bytes/repetitions,
        "legacy_seconds_per_call"=>baseline.time/repetitions,
        "prepared_allocating_seconds_per_call"=>allocating.time/repetitions,
        "prepared_inplace_seconds_per_call"=>inplace.time/repetitions,
        "timing_scope"=>"local correctness/allocation diagnostic, not isolated final benchmark"))
    println("PREPARED_ACTION_TEST N=",n," dim=",space.dim," error=",error,
            " legacy_bytes=",result["legacy_bytes_per_call"],
            " prepared_inplace_bytes=",result["prepared_inplace_bytes_per_call"],
            " joint_increment=",result["incremental_joint_summarysize_bytes"])
    return result
end

report=Dict("synthetic_max_relative_error"=>synthetic_tests(),
            "cases"=>[native_test(n) for n in (isempty(ARGS) ? [4,6] : parse.(Int,ARGS))])
open(joinpath(@__DIR__,"prepared_action_tests.toml"),"w") do io
    TOML.print(io,report)
end
