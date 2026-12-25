using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra,Random,SHA,TOML
using KrylovKit

include(joinpath(@__DIR__,"model_222.jl"))
include(joinpath(@__DIR__,"basis_222.jl"))
using .O5Model222,.O5Basis222
include(joinpath(@__DIR__,"prepared_action.jl"))
using .O5PreparedAction

struct WinMemoryCounters
    cb::UInt32
    faults::UInt32
    peak_working::UInt
    working::UInt
    peak_paged::UInt
    paged::UInt
    peak_nonpaged::UInt
    nonpaged::UInt
    pagefile::UInt
    peak_pagefile::UInt
end

function memory()
    if Sys.iswindows()
        value=Ref(WinMemoryCounters(UInt32(sizeof(WinMemoryCounters)),0,0,0,0,0,0,0,0,0))
        process=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
        ok=ccall((:GetProcessMemoryInfo,"psapi"),Cint,
                 (Ptr{Cvoid},Ref{WinMemoryCounters},UInt32),process,value,UInt32(sizeof(WinMemoryCounters)))
        ok!=0 || error("GetProcessMemoryInfo failed")
        return Dict("peak_rss_bytes"=>Int(value[].peak_working),"current_rss_bytes"=>Int(value[].working))
    end
    Dict("peak_rss_bytes"=>Int(Sys.maxrss()))
end

function save_atomic(path,data)
    mkpath(dirname(abspath(path)))
    temp=path*".tmp"
    open(temp,"w") do io;TOML.print(io,data);end
    mv(temp,path;force=true)
    open(path*".sha256","w") do io;println(io,bytes2hex(sha256(read(path))));end
end

function stage(f,result,label)
    value,seconds,allocated,gc_seconds,_=@timed f()
    result["stages"][label]=merge(memory(),Dict("seconds"=>seconds,"allocated_bytes"=>allocated,"gc_seconds"=>gc_seconds))
    println("stage ",label," ",seconds,"s");flush(stdout)
    return value
end

function main(args)
    length(args)>=2 || error("usage: run_so3lver.jl output.toml Norb [L=0] [q1=0] [q2=0] [Pvmod2=0] [nev=8] [mode=auto|krylov|dense|operator] [num_th=1] [blocksize=16] [backend=prepared|legacy] [ncv=0(auto)]")
    output=args[1];n=parse(Int,args[2]);L=length(args)>=3 ? parse(Int,args[3]) : 0
    q1=length(args)>=4 ? parse(Int,args[4]) : 0;q2=length(args)>=5 ? parse(Int,args[5]) : 0
    parity=length(args)>=6 ? parse(Int,args[6]) : 0;nev=length(args)>=7 ? parse(Int,args[7]) : 8
    mode=length(args)>=8 ? args[8] : "auto";num_th=length(args)>=9 ? parse(Int,args[9]) : 1
    blocksize=length(args)>=10 ? parse(Int,args[10]) : 16
    backend=length(args)>=11 ? args[11] : "prepared"
    ncv=length(args)>=12 ? parse(Int,args[12]) : 0
    3<=n<=8 || error("v0.0.2 local runner is bounded to3<=Norb<=8")
    mode in ("auto","krylov","dense","operator") || error("unknown mode")
    backend in ("prepared","legacy") || error("unknown action backend")
    backend=="prepared" && num_th!=1 && error("prepared action is serial; use num_th=1")
    ncv>=0 || error("ncv must be nonnegative")
    1<=num_th<=Threads.nthreads() || error("invalid worker count")
    nev>=1 || error("nev must bepositive")
    blocksize>=1 || error("blocksize must bepositive")
    FuzzifiED.ElementType=Float64;FuzzifiED.NumThreads=num_th;FuzzifiED.SilentStd=true
    FuzzifiED.ObsMomIncr=true;BLAS.set_num_threads(1);Random.seed!(20261003)
    U1=0.197;h1=-0.0985
    result=Dict{String,Any}("version"=>"o5_v0.0.2","Norb"=>n,"Ne"=>n,"L"=>L,
        "q1"=>q1,"q2"=>q2,"Pv_mod2"=>parity,"U1"=>U1,"h1"=>h1,
        "coupling_status"=>"benchmark_only_not_criticality_claim","mode"=>mode,"num_th"=>num_th,"backend"=>backend,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "julia_version"=>string(VERSION),"fuzzified_version"=>string(pkgversion(FuzzifiED)),
        "fuzzified_source"=>pathof(FuzzifiED),"status"=>"running","stages"=>Dict{String,Any}(),
        "scope"=>"Exact totalL,Cartan,internalparity; NOT full O5 irrep preblocking",
        "baseline_memory"=>memory(),
        "source_sha256"=>Dict(file=>bytes2hex(sha256(read(joinpath(@__DIR__,file)))) for file in
             ("run_so3lver.jl","model_222.jl","basis_222.jl","prepared_action.jl",
              "runtime/vendor/KrylovKit/src/eigsolve/blocklanczos.jl")))
    started=time_ns()
    try
        model=stage(result,"model") do;build_model(n;U1,h1);end
        result["coupling_channels"]=length(model.hamiltonian)
        segments=stage(result,"segment_basis") do;build_segments(n;q1,q2,parity,num_th);end
        result["segment_max_parent_dims"]=[maximum(bs.dim for bs in space.bs) for space in segments.spaces]
        result["segment_reduced_dims"]=[space.ptr_st[end][end]-1 for space in segments.spaces]
        space=stage(result,"composite_basis") do;build_space(segments,L);end
        result["dimension"]=space.dim;result["composite_channels"]=space.nch
        expected_path=joinpath(@__DIR__,"expected_dimensions.toml")
        expected_key="n$(n)_L$(L)_q$(q1)_$(q2)_p$(parity)"
        if isfile(expected_path)
            counts=TOML.parsefile(expected_path)
            if haskey(counts,expected_key)
                result["expected_dimension"]=counts[expected_key]
                space.dim==counts[expected_key] || error("composite dimension differs from independent integer count")
            end
        end
        space.dim>0 || error("empty target block")
        sgop=stage(result,"segment_operators") do
            BuildSegOperators(segments.spaces,model.hamiltonian;ident_seg=segments.ident_seg,num_th,disp_std=false)
        end
        op=stage(result,"composite_operator") do
            BuildCompOperator(space,model.hamiltonian,sgop;num_th)
        end
        action=if backend=="prepared"
            prepared=stage(result,"prepare_action") do;prepare_action(op);end
            result["prepared_action"]=action_stats(prepared;original=op)
            x->prepared*x
        else
            x->*(op,x;num_th)
        end
        effective_mode=mode=="auto" ? (space.dim<=1000 ? "dense" : "krylov") : mode
        result["effective_mode"]=effective_mode
        x=randn(space.dim);y=randn(space.dim);x./=norm(x);y./=norm(y)
        hx=action(x);hy=action(y)
        reference=*(op,x;num_th)
        result["action_reference_error"]=norm(hx-reference)/max(1,norm(reference))
        result["action_reference_error"]<1e-11 || error("action differs from frozen reference")
        result["bilinear_hermiticity_error"]=abs(dot(y,hx)-dot(hy,x))
        result["bilinear_hermiticity_error"]<1e-9 || error("Hermiticity check failed")
        reps=20
        elapsed=@elapsed for _ in 1:reps;action(x);end
        result["matvec_mean_seconds"]=elapsed/reps
        result["operator_graph_summarysize_bytes"]=Base.summarysize(op)
        if effective_mode!="operator"
            count=min(nev,space.dim)
            energies,vectors=stage(result,"eigensolve") do
                if effective_mode=="dense"
                    space.dim<=1000 || error("dense validation limited to1000 dimensions")
                    matrix=Matrix(op;num_th,disp_std=false)
                    result["matrix_hermiticity_error"]=norm(matrix-matrix')/max(1,norm(matrix))
                    spectrum=eigen(Symmetric(matrix))
                    spectrum.values,spectrum.vectors
                else
                    p=min(space.dim,blocksize)
                    initial=KrylovKit.Block([randn(space.dim) for _ in 1:p])
                    krylovdim=min(space.dim,ncv==0 ? max(4count,4p) : ncv)
                    krylovdim>=max(count,p) || error("ncv must be >= nev and blocksize")
                    result["krylov_dimension"]=krylovdim
                    alg=KrylovKit.BlockLanczos(tol=1e-10,krylovdim=krylovdim,
                                               maxiter=1000,verbosity=0)
                    vals,vecs,info=KrylovKit.eigsolve(action,initial,count,:SR,alg)
                    result["solver"]="KrylovKit.BlockLanczos";result["blocksize"]=p
                    result["solver_converged"]=info.converged;result["solver_numops"]=info.numops
                    info.converged>=count || error("BlockLanczos did not converge enough eigenpairs")
                    vals,hcat(vecs...)
                end
            end
            residuals=[norm(action(vectors[:,i])-energies[i]*vectors[:,i])/max(1,abs(energies[i])) for i in eachindex(energies)]
            result["energies"]=real.(energies);result["residuals"]=residuals
            result["states_returned"]=length(energies)
            result["orthogonality_error"]=norm(vectors'*vectors-I)
            length(energies)>=count || error("eigensolver returned too few states")
            maximum(residuals)<1e-8 || error("eigen residual failed")
            result["orthogonality_error"]<1e-8 || error("eigenvectors not orthonormal")
        end
        result["status"]="complete"
    catch error
        result["status"]="failed";result["error"]=sprint(showerror,error)
        rethrow()
    finally
        result["total_seconds_after_imports"]=(time_ns()-started)/1e9
        result["final_memory"]=memory();save_atomic(output,result)
    end
    println("RESULT ",output," dim=",result["dimension"]," status=",result["status"])
end

if abspath(PROGRAM_FILE)==@__FILE__;main(ARGS);end
