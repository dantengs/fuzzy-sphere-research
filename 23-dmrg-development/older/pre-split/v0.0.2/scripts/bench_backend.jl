#!/usr/bin/env julia
# Read-only backend benchmark for one fixed checkpoint (v0.0.2).
# Never writes into results/ run directories and never touches STOP/CANCEL markers.
# Usage:
#   julia --threads=T --project=. scripts/bench_backend.jl CHECKPOINT N CHI OUT.toml
# Environment switches (defaults in brackets):
#   DQCP_COMBINE [false]  DQCP_SPLITBLOCKS [true]  DQCP_BLAS [1]
#   DQCP_LAMBDA_L [5]     DQCP_LAMBDA_C [5]        DQCP_G [0.9]
#   DQCP_WARM [1]         DQCP_SWEEPS [2]          DQCP_HEFF_REPS [3]
using DQCPDMRG, FuzzifiED, ITensors, ITensorMPS, LinearAlgebra
using Serialization, SHA, TOML, Dates, Random
const D = DQCPDMRG
envbool(k,d)=lowercase(get(ENV,k,string(d))) in ("1","true","yes")
envnum(T,k,d)=parse(T,get(ENV,k,string(d)))

function process_cpu_seconds()
    Sys.iswindows() || return NaN
    created=Ref{UInt64}(0); exited=Ref{UInt64}(0); kernel=Ref{UInt64}(0); user=Ref{UInt64}(0)
    handle=ccall((:GetCurrentProcess,"kernel32"),stdcall,Ptr{Cvoid},())
    ok=ccall((:GetProcessTimes,"kernel32"),stdcall,Cint,
        (Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),handle,created,exited,kernel,user)
    ok!=0 || return NaN
    (kernel[]+user[])*1e-7
end

stored(A::ITensor)=try length(ITensors.data(ITensors.storage(A))) catch; -1 end
nblk(A::ITensor)=try length(ITensors.nzblocks(A)) catch; try ITensors.nnzblocks(A) catch; -1 end end
sectors(l)=try [ITensors.blockdim(l,i) for i in 1:ITensors.nblocks(l)] catch; [dim(l)] end

"QN fragmentation of the MPS bonds: the quantity that controls per-block overhead."
function mps_block_stats(psi)
    rows=Any[]
    for b in 1:length(psi)-1
        s=sectors(linkind(psi,b))
        push!(rows,Dict("bond"=>b,"dim"=>sum(s),"sectors"=>length(s),"max_sector"=>maximum(s),
                        "mean_sector"=>sum(s)/length(s),"tensor_blocks"=>nblk(psi[b]),"tensor_stored"=>stored(psi[b])))
    end
    c=argmax([r["dim"] for r in rows])
    Dict("total_stored_numbers"=>sum(stored,psi),"total_blocks"=>sum(nblk,psi),
         "center_bond"=>rows[c],"bonds"=>rows)
end
function mpo_block_stats(W)
    Dict("maxlinkdim"=>maxlinkdim(W),
         "max_link_sectors"=>maximum(length(sectors(linkind(W,b))) for b in 1:length(W)-1),
         "total_blocks"=>sum(nblk,W),"total_stored_numbers"=>sum(stored,W))
end

function main()
    length(ARGS)==4 || error("Usage: bench_backend.jl CHECKPOINT N CHI OUT.toml")
    input=abspath(ARGS[1]); N=parse(Int,ARGS[2]); chi=parse(Int,ARGS[3]); out=abspath(ARGS[4])
    combine=envbool("DQCP_COMBINE",false); split=envbool("DQCP_SPLITBLOCKS",true)
    blas=envnum(Int,"DQCP_BLAS",1); λ=envnum(Float64,"DQCP_LAMBDA_L",5.0); κ=envnum(Float64,"DQCP_LAMBDA_C",5.0)
    g=envnum(Float64,"DQCP_G",0.9); warm=envnum(Int,"DQCP_WARM",1); nsw=envnum(Int,"DQCP_SWEEPS",2)
    reps=envnum(Int,"DQCP_HEFF_REPS",3)
    BLAS.set_num_threads(blas)
    backend=D.configure_backend!(Dict{String,Any}("combine_contract"=>combine,"mpo_splitblocks"=>split))
    input_sha=open(io->bytes2hex(sha256(io)),input)
    original=open(deserialize,input)
    length(original)==4N || error("checkpoint length $(length(original)) is not 4N=$(4N)")
    sites=siteinds(original)
    model=D.build_model_terms(N,g)
    t0=time()
    buildmpo(terms)=MPO(D.terms_to_opsum(terms),sites;splitblocks=split)
    H=buildmpo(model.H)
    aux=(λ==0 && κ==0) ? H : buildmpo(SimplifyTerms(model.H+λ*model.L2+κ*model.C2))
    build_seconds=time()-t0
    println("BENCH N=$N chi=$chi backend=$backend lambda=($λ,$κ) input_chi=$(maxlinkdim(original))"); flush(stdout)
    report=Dict{String,Any}("created_utc"=>string(Dates.now(Dates.UTC)),"version"=>D.VERSION_STRING,
        "checkpoint"=>input,"checkpoint_sha256"=>input_sha,"N"=>N,"g"=>g,"chi_cap"=>chi,
        "lambda_L"=>λ,"lambda_C"=>κ,"backend"=>backend,"mpo_build_seconds"=>build_seconds,
        "mps_blocks"=>mps_block_stats(original),"aux_mpo_blocks"=>mpo_block_stats(aux),
        "ITensors_version"=>string(pkgversion(ITensors)),"ITensorMPS_version"=>string(pkgversion(ITensorMPS)),
        "script_sha256"=>bytes2hex(sha256(read(@__FILE__))))

    # (1) Isolated effective-Hamiltonian application at the largest bond.
    psi=deepcopy(original); c=report["mps_blocks"]["center_bond"]["bond"]
    orthogonalize!(psi,c)
    P=ProjMPO(aux); tenv=@elapsed position!(P,psi,c)
    v=psi[c]*psi[c+1]
    P(v)  # compile / warm
    GC.gc(true)
    heff=@timed (for _ in 1:reps; P(v); end)
    report["heff"]=Dict("bond"=>c,"environment_build_seconds"=>tenv,"reps"=>reps,
        "seconds_per_application"=>heff.time/reps,"gc_fraction"=>heff.gctime/max(heff.time,eps()),
        "allocated_bytes_per_application"=>heff.bytes/reps,"theta_stored_numbers"=>stored(v),"theta_blocks"=>nblk(v))
    println("HEFF $(report["heff"])"); flush(stdout)
    P=nothing; psi=nothing; GC.gc(true)

    # (2) Production-like sweeps (same kwargs as v0.0.1 production, noise 0).
    kwargs=(maxdim=chi,cutoff=1e-12,noise=0.0,outputlevel=1,eigsolve_tol=1e-12,eigsolve_krylovdim=8)
    Random.seed!(3141)
    trial=deepcopy(original)
    if warm>0
        tw=@elapsed (_,trial)=dmrg(aux,trial;nsweeps=warm,kwargs...)
        report["warm_seconds_excluded"]=tw
    end
    GC.gc(true)
    cpu0=process_cpu_seconds(); t1=time_ns()
    m=@timed dmrg(aux,trial;nsweeps=nsw,kwargs...)
    wall=(time_ns()-t1)*1e-9; cpu=process_cpu_seconds()-cpu0
    e,psi=m.value; normalize!(psi)
    report["sweeps"]=Dict("timed_sweeps"=>nsw,"wall_seconds"=>wall,"seconds_per_sweep"=>wall/nsw,
        "cpu_seconds"=>cpu,"average_cores"=>cpu/wall,"gc_seconds"=>m.gctime,"allocated_bytes"=>m.bytes,
        "aux_energy"=>e,"physical_H_energy"=>real(inner(psi',H,psi)),"chi_used"=>maxlinkdim(psi))
    open(io->bytes2hex(sha256(io)),input)==input_sha || error("input checkpoint changed")
    mkpath(dirname(out)); open(io->TOML.print(io,report;sorted=true),out,"w")
    println("BENCH_DONE $(report["sweeps"]) -> $out")
end
main()
