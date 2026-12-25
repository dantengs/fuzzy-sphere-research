mutable struct _PrimmeActionContext{H}
    H::H
    n::Int
    failure::Any
    matvecs::Int
    seconds::Float64
end

# PRIMME calls this synchronously on the Julia calling thread. Each block column
# uses the same action sequentially, respecting its mutable scratch ownership.
function _primme_action_callback(user::Ptr{Cvoid},xp::Ptr{Cdouble},ldx::Int64,
                                 yp::Ptr{Cdouble},ldy::Int64,columns::Cint)::Cint
    ctx=unsafe_pointer_to_objref(user)
    try
        ldx>=ctx.n && ldy>=ctx.n && columns>=0 || error("invalid PRIMME block layout")
        t=time_ns()
        for j in 0:Int(columns)-1
            x=unsafe_wrap(Vector{Float64},xp+j*ldx*sizeof(Float64),ctx.n;own=false)
            y=unsafe_wrap(Vector{Float64},yp+j*ldy*sizeof(Float64),ctx.n;own=false)
            mul!(y,ctx.H,x)
        end
        ctx.matvecs+=Int(columns)
        ctx.seconds+=(time_ns()-t)*1e-9
        return Cint(0)
    catch err
        ctx.failure=(err,catch_backtrace())
        return Cint(1) # Never unwind a Julia exception through the C library.
    end
end

function _lowest_states_primme(H;nev,tol,atol,blocksize,maxspace,maxiter,seed,rng)
    promote_type(eltype(H),Float64)==Float64 ||
        throw(ArgumentError("PRIMME backend requires a real Float64 action"))
    n=size(H,1)
    all(x->x isa Integer && 0<x<=typemax(Cint),(nev,blocksize,maxspace,maxiter)) ||
        throw(ArgumentError("PRIMME dimensions/iteration limits must be positive Cint values"))
    library=get(ENV,"FSC_PRIMME_SHIM",joinpath(@__DIR__,"..","deps","libfsc_primme.so"))
    isfile(library) || error("PRIMME shim missing: build deps/build_primme.sh or set FSC_PRIMME_SHIM")
    t=time_ns()
    seeds=isnothing(seed) ? nothing : seed isa StateSet ? seed.V :
        seed isa AbstractVector ? reshape(seed,:,1) : seed
    if !isnothing(seeds)
        size(seeds,1)==n || throw(DimensionMismatch("seed dimension"))
        eltype(seeds)<:Complex && (seeds=hcat(real.(seeds),imag.(seeds)))
        all(isfinite,seeds) || throw(ArgumentError("seed must be finite"))
    end
    seed_width=isnothing(seeds) ? 0 : min(nev,size(seeds,2))
    random_width=min(n,max(blocksize,nev+2))
    width=min(n,seed_width+random_width)
    V=zeros(Float64,n,max(nev,width)); scratch=zeros(Float64,n)
    k=seed_width==0 ? 0 : _append_orthogonal!(view(V,:,1:seed_width),scratch,0,
                                            view(seeds,:,1:seed_width))
    for attempt in 1:3
        k=_append_orthogonal!(view(V,:,1:width),scratch,k,randn(rng,n,random_width))
        k==width && break
    end
    k==width || error("could not construct full-rank PRIMME starting block")
    setup_seconds=(time_ns()-t)*1e-9
    capacity=min(n,max(maxspace,2width,nev+2))
    library_tol=isnothing(atol) ? tol : min(tol,atol)
    E=zeros(Float64,nev); library_residuals=fill(Inf,nev)
    counts=zeros(Int64,7); times=zeros(Float64,4)
    ctx=_PrimmeActionContext(H,n,nothing,0,0.0)
    callback=@cfunction(_primme_action_callback,Cint,
                       (Ptr{Cvoid},Ptr{Cdouble},Int64,Ptr{Cdouble},Int64,Cint))
    handle=Libdl.dlopen(library,Libdl.RTLD_NOW|Libdl.RTLD_LOCAL)
    result=try
        ccall(Libdl.dlsym(handle,:fsc_primme_abi),Cint,())==1 || error("PRIMME shim ABI mismatch")
        solve=Libdl.dlsym(handle,:fsc_primme_solve)
        GC.@preserve ctx callback E V library_residuals counts times begin
            ccall(solve,Cint,
                (Int64,Cint,Cint,Cint,Cint,Int64,Cdouble,Ptr{Cvoid},Ptr{Cvoid},
                 Ptr{Cdouble},Ptr{Cdouble},Ptr{Cdouble},Ptr{Int64},Ptr{Cdouble}),
                n,nev,width,capacity,min(blocksize,n),maxiter,library_tol,
                pointer_from_objref(ctx),callback,E,V,library_residuals,counts,times)
        end
    finally
        Libdl.dlclose(handle)
    end
    isnothing(ctx.failure) || error("PRIMME action callback failed: "*sprint(showerror,ctx.failure[1]))
    result==0 && counts[1]>=nev ||
        error("PRIMME failed: code=$result converged=$(counts[1]) requested=$nev")
    order=sortperm(E); E=E[order]; V=V[:,order]
    all(isfinite,E) && all(isfinite,V) || error("PRIMME returned non-finite eigenpairs")
    t=time_ns()
    residuals,absolute=_residuals(H,E,V)
    verification_seconds=(time_ns()-t)*1e-9
    absolute_tol=isnothing(atol) ? Inf : atol
    all(isfinite,residuals) && all(isfinite,absolute) &&
        maximum(residuals)<=tol && maximum(absolute)<=absolute_tol ||
        error("PRIMME original-H residual exceeds tol=$tol or atol=$absolute_tol")
    StateSet(E,V,residuals;info=(method=:primme,backend=:primme,complete=false,
        multiplicity_evidence=:block_residual_only,iterations=counts[2],restarts=counts[3],
        matvecs=ctx.matvecs+nev,library_numops=counts[4],absolute_residuals=absolute,
        orthogonalization=:primme,requested_blocksize=blocksize,actual_blocksize=counts[6],
        initial_blocksize=width,krylovdim=counts[5],library_tol,library_version="3.2.3",
        library_method=:PRIMME_DEFAULT_MIN_MATVECS,locking=counts[7],
        library_converged=counts[1],library_residuals=library_residuals[order],
        phase_seconds=(matvec=ctx.seconds,orthogonal=times[3],dense_updates=times[4],
            library_elapsed=times[1],library_matvec=times[2],setup_orthogonal=setup_seconds,
            residual_verification=verification_seconds)))
end
