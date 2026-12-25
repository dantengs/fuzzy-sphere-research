#!/usr/bin/env julia
# One local process/configuration per invocation. Input checkpoint is read-only.
# Usage: julia --threads=T --project=. bench_dmrg_threads.jl OUTPUT.toml [BLAS_THREADS] [BLOCK_THREADS]
using DQCPDMRG, FuzzifiED, ITensors, ITensorMPS, LinearAlgebra
using Serialization, SHA, TOML, Dates, Random
const ROOT = normpath(joinpath(@__DIR__,".."))

function process_cpu_seconds()
    Sys.iswindows() || error("This bounded benchmark uses Windows process CPU accounting")
    created=Ref{UInt64}(0); exited=Ref{UInt64}(0)
    kernel=Ref{UInt64}(0); user=Ref{UInt64}(0)
    handle=ccall((:GetCurrentProcess,"kernel32"),stdcall,Ptr{Cvoid},())
    ok=ccall((:GetProcessTimes,"kernel32"),stdcall,Cint,
        (Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),
        handle,created,exited,kernel,user)
    ok!=0||error("GetProcessTimes failed")
    (kernel[]+user[])*1e-7
end

function main()
    isempty(ARGS)&&error("Provide OUTPUT.toml [BLAS_THREADS] [BLOCK_THREADS]")
    out=abspath(ARGS[1])
    blas=length(ARGS)>=2 ? parse(Int,ARGS[2]) : parse(Int,get(ENV,"DQCP_BENCH_BLAS","1"))
    block_mode=length(ARGS)>=3 ? ARGS[3] : get(ENV,"DQCP_BENCH_BLOCKS","default")
    block_mode in ("default","true","false")||error("BLOCK_THREADS must be default/true/false")
    BLAS.set_num_threads(blas)
    block_mode=="true" && ITensors.enable_threaded_blocksparse()
    block_mode=="false" && ITensors.disable_threaded_blocksparse()
    input=get(ENV,"DQCP_BENCH_CHECKPOINT",joinpath(ROOT,"results","N6_g090","vacuum.mps.jls"))
    input_sha=open(io->bytes2hex(sha256(io)),input)
    original=open(deserialize,input)
    length(original)==24||error("Expected N6 four-flavour MPS")
    input_chi=maxlinkdim(original)
    sites=siteinds(original)
    tbuild=time()
    model=build_model_terms(6,0.9)
    aux_terms=SimplifyTerms(model.H+5.0*model.L2+5.0*model.C2)
    aux=MPO(DQCPDMRG.terms_to_opsum(aux_terms),sites)
    build_seconds=time()-tbuild
    kwargs=(maxdim=384,cutoff=1e-11,noise=0.0,outputlevel=1,
            eigsolve_tol=1e-12,eigsolve_krylovdim=8)
    println("THREAD_BENCH_START julia=$(Threads.nthreads()) blas=$blas block_threads=$(ITensors.using_threaded_blocksparse()) input_chi=$input_chi")
    flush(stdout)
    Random.seed!(3141)
    twarm=time()
    warm_energy,warm=dmrg(aux,deepcopy(original);nsweeps=1,kwargs...)
    warm_seconds=time()-twarm
    warm=nothing
    trial=deepcopy(original)
    GC.gc(true)
    Random.seed!(3141)
    cpu0=process_cpu_seconds();t0=time_ns()
    measured=@timed dmrg(aux,trial;nsweeps=2,kwargs...)
    wall=(time_ns()-t0)*1e-9
    cpu=process_cpu_seconds()-cpu0
    energy,psi=measured.value
    expectation=real(inner(psi',aux,psi))/real(inner(psi,psi))
    open(io->bytes2hex(sha256(io)),input)==input_sha||error("Input checkpoint changed")
    report=Dict{String,Any}(
        "created_utc"=>string(Dates.now(Dates.UTC)),"julia_version"=>string(VERSION),
        "N"=>6,"g"=>0.9,"lambda_L"=>5.0,"lambda_C"=>5.0,
        "checkpoint"=>abspath(input),"checkpoint_sha256"=>input_sha,"input_chi"=>input_chi,
        "chi_cap"=>384,"chi_used"=>maxlinkdim(psi),"cutoff"=>1e-11,
        "eigsolve_tol"=>1e-12,"eigsolve_krylovdim"=>8,"noise"=>0.0,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "threaded_blocksparse"=>ITensors.using_threaded_blocksparse(),"block_thread_mode"=>block_mode,
        "build_seconds_excluded"=>build_seconds,"warm_sweeps"=>1,"warm_seconds_excluded"=>warm_seconds,
        "warm_aux_energy"=>warm_energy,"timed_sweeps"=>2,"timed_wall_seconds"=>wall,
        "timed_cpu_seconds"=>cpu,"timed_average_cpu_cores"=>cpu/wall,
        "timed_gc_seconds"=>measured.gctime,"timed_allocated_bytes"=>measured.bytes,
        "aux_energy"=>energy,"aux_expectation"=>expectation,
        "energy_expectation_error"=>abs(energy-expectation),
        "ITensors_version"=>string(pkgversion(ITensors)),"ITensorMPS_version"=>string(pkgversion(ITensorMPS)),
        "script_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "timing_scope"=>"Two noisefree sweeps from the identical unmodified input MPS; excludes loading, MPO build, one-sweep warmup, input copy, GC before timing and final expectation diagnostic")
    mkpath(dirname(out))
    open(out,"w") do io;TOML.print(io,report;sorted=true);end
    println("THREAD_BENCH_DONE wall=$wall cpu=$cpu cores=$(cpu/wall) energy=$energy output=$out")
end

main()
