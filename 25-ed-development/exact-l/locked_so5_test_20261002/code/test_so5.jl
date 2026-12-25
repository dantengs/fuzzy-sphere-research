using FuzzifiED,FuzzifiED.SO3lver,KrylovKit,LinearAlgebra,Random,Serialization,SHA,TOML
include(joinpath(@__DIR__,"half_model.jl"))
const REPAIR_SHA="7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad"
sha(p)=open(io->bytes2hex(sha256(io)),p)
const KLFILE=joinpath(dirname(pathof(KrylovKit)),"eigsolve","lockedlanczos.jl")
sha(KLFILE)==REPAIR_SHA||error("Unreviewed solver source")
sha(joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl"))==
    "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"||error("Wrong physical operator backend")
struct CPUTimeSpec; sec::Int64; nsec::Int64;end
function cpu_seconds()
    if Sys.iswindows()
        # Windows GetProcessTimes gives 100ns units; use only for functional local gate.
        times=zeros(UInt64,4)
        handle=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
        ok=ccall((:GetProcessTimes,"kernel32"),Int32,(Ptr{Cvoid},Ptr{UInt64},Ptr{UInt64},Ptr{UInt64},Ptr{UInt64}),
            handle,pointer(times,1),pointer(times,2),pointer(times,3),pointer(times,4))
        ok!=0||error("CPU clock failed");return (times[3]+times[4])*1e-7
    end
    t=Ref(CPUTimeSpec(0,0));ccall(:clock_gettime,Cint,(Cint,Ref{CPUTimeSpec}),2,t)==0||error("CPU clock failed")
    t[].sec+t[].nsec*1e-9
end
function rss()
    Sys.islinux()||return -1
    m=match(r"(?m)^VmHWM:\s*(\d+)",read("/proc/self/status",String));parse(Int,m[1])
end
function ck(path)
    p=joinpath(path,"payload.jls");sha(p)==strip(read(joinpath(path,"sha256.txt"),String))||error("Checkpoint checksum")
    open(deserialize,p)
end
function save(out,data)
    mkpath(dirname(out));tmp=out*".pending"
    open(tmp,"w") do io;TOML.print(io,data;sorted=true);end
    mv(tmp,out;force=true)
end
function run(N,out,source)
    mkpath(out);nth=Threads.nthreads();FuzzifiED.NumThreads=nth;BLAS.set_num_threads(4)
    meta=Dict{String,Any}("N"=>N,"g"=>0.9437,"sA"=>1,"sB"=>1,"L"=>2,
        "julia"=>string(VERSION),"threads"=>nth,"repair_sha256"=>sha(KLFILE),
        "KrylovKit_path"=>pathof(KrylovKit),"FuzzifiED_path"=>pathof(FuzzifiED),
        "energy_shift"=>0.0,"cases"=>Any[],"status"=>"building")
    save(joinpath(out,"results.toml"),meta)
    t0=time()
    spaces=if N==10
        z=ck(joinpath(source,"segment_spaces.ckpt"))
        z.meta.nm==10||error("N10 basis required")
        z.meta.package_sha=="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"||error("Wrong basis source")
        sha(joinpath(source,"segment_spaces.ckpt","payload.jls"))=="9b7b4b991619f800011743b60053e22bac11deea28df424e0c5bf875dba10728"||error("Unexpected N10 basis")
        meta["basis_sha256"]=sha(joinpath(source,"segment_spaces.ckpt","payload.jls"))
        z.spaces
    else
        sec=stack([[n,((N+1)*n)%2,0] for n in 0:2N])
        BuildSegSpaces(2N,sec,[GetNeQNDiag(2N),GetLz2QNDiag(N,2),GetFlavQNDiag(N,2,[1,-1])],
            GetLzLpTerms(N,2),GetC2Terms(N,2,:SU),[Float64[s*(s+1)] for s in 0:2])
    end
    space=BuildCompSpace([spaces[2],spaces[2]],[2N,0,0],4)
    expected=N==6 ? 551 : N==10 ? 1934848 : error("Supported N6 and N10 only")
    space.dim==expected||error("Unexpected physical space dimension")
    ht,ct=build_half_terms(N,0.9437)
    H=BuildCompOperator(space,ht);C=BuildCompOperator(space,ct)
    meta["dimension"]=space.dim;meta["build_seconds"]=time()-t0
    coeffsha=bytes2hex(sha256(reinterpret(UInt8,H.coeff)))
    meta["operator_coefficient_sha256"]=coeffsha
    x=normalize(randn(MersenneTwister(1002+N),space.dim))
    meta["input_sha256"]=bytes2hex(sha256(reinterpret(UInt8,x)))
    oracle=N==6 ? eigvals(Hermitian(Matrix(H))) : nothing
    archived=N==10 ? ck(joinpath(source,"blocks","s1_s1_L2","result_h.ckpt")) : nothing
    if N==10
        archived.meta.run.nm==10&&archived.meta.run.g==0.9437||error("Wrong archived physical point")
        meta["archived_reference_energies"]=[r.energy for r in archived.rows]
    end
    BLAS.set_num_threads(1)
    # Warm both code paths before comparative timing. This is NOT timed data.
    for alg in (Lanczos(krylovdim=16,tol=1e-6,maxiter=2,verbosity=0),
                LockedLanczos(krylovdim=8,tol=1e-6,maxiter=2,verbosity=0))
        eigsolve(v->H*v,copy(x),4,:SR,alg)
    end
    base=Dict{Int,Any}();passed=true
    for k in (32,64),pass in (1,2),name in (pass==1 ? ("ordinary","locked") : ("locked","ordinary"))
        m=name=="ordinary" ? 2k+8 : (k==32 ? 24 : 32)
        alg=name=="ordinary" ? Lanczos(krylovdim=m,tol=1e-8,maxiter=300,verbosity=0) :
             LockedLanczos(krylovdim=m,tol=1e-8,tol_lock=1e-11,maxiter=300,verbosity=0)
        calls=Ref(0); action=v->(calls[]+=1;H*v)
        GC.gc(true);c0=cpu_seconds();timed=@timed eigsolve(action,copy(x),k,:SR,alg);used=cpu_seconds()-c0
        D,V,info=timed.value;W=hcat(V...)
        residual=[norm(H*v-d*v) for (d,v) in zip(D,V)]
        orth=norm(W'*W-I)
        # Casimir residual is diagnostic: exact energy degeneracies can allow rotations.
        cr=Float64[]
        for v in V
            cv=C*v;c=dot(v,cv);push!(cr,norm(cv-c*v))
        end
        if name=="ordinary"&&pass==1;base[k]=(D=copy(D),V=copy(W));end
        ref=base[k];q=min(k,length(D),length(ref.D))
        agreement=maximum(abs.(D[1:q]-ref.D[1:q]))
        cutoff=min(D[q],ref.D[q])-1e-6
        ia=findall(<(cutoff),D);ib=findall(<(cutoff),ref.D)
        overlap=length(ia)==length(ib) ? norm(W[:,ia]-ref.V[:,ib]*(ref.V[:,ib]'*W[:,ia]))/sqrt(max(length(ia),1)) : Inf
        oracle_error=oracle===nothing ? 0.0 : maximum(abs.(D-oracle[1:length(D)]))
        archive_error=if archived===nothing
            0.0
        else
            ev=[r.energy for r in archived.rows];cnt=min(length(ev),length(D),k)
            maximum(abs.(D[1:cnt]-ev[1:cnt]))
        end
        ok=length(D)>=k&&info.converged>=k&&maximum(residual)<1e-7&&orth<1e-7&&
            agreement<1e-6&&overlap<1e-5&&oracle_error<1e-6&&archive_error<1e-6&&calls[]==info.numops
        passed &= ok
        row=Dict("solver"=>name,"pass"=>pass,"requested"=>k,"active_dimension"=>m,
            "returned"=>length(D),"reported_converged"=>info.converged,"actual_H_residual_max"=>maximum(residual),
            "orthogonality_frobenius"=>orth,"energy_difference_vs_ordinary"=>agreement,
            "closed_common_subspace_error"=>overlap,"dense_oracle_error"=>oracle_error,
            "archive_low_energy_error"=>archive_error,"C2_residual_max_diagnostic"=>maximum(cr),
            "wall_seconds"=>timed.time,"CPU_seconds"=>used,"average_busy_cores"=>used/timed.time,
            "average_CPU_percent_of_physical_cores"=>100used/timed.time/nth,
            "allocated_bytes"=>timed.bytes,"GC_seconds"=>timed.gctime,"process_HWM_kib"=>rss(),
            "operator_calls"=>calls[],"reported_numops"=>info.numops,"iterations"=>info.numiter,
            "energies"=>D,"actual_residuals"=>residual,"status"=>ok ? "PASS" : "FAIL")
        push!(meta["cases"],row);save(joinpath(out,"results.toml"),meta)
        println("CASE N=$N k=$k $name pass=$pass wall=$(timed.time) ops=$(calls[]) residual=$(maximum(residual)) orth=$orth status=$(row["status"])");flush(stdout)
    end
    bytes2hex(sha256(reinterpret(UInt8,H.coeff)))==coeffsha||error("Operator coefficients mutated")
    meta["status"]=passed ? "PASS" : "FAILED_CASES_RETAINED"
    meta["limits"]="same model/input and warmed code; per-solve allocations not peak memory; memory high-water cumulative; no N12 production claim"
    save(joinpath(out,"results.toml"),meta)
    passed||exit(2)
end
run(parse(Int,ARGS[1]),abspath(ARGS[2]),length(ARGS)>=3 ? abspath(ARGS[3]) : "")
