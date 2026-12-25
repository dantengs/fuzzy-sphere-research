# Optional iterative backend; the model action and scientific acceptance remain
# owned by FuzzySphereCore. KrylovKit must never retain a shared output buffer.
function _lowest_states_krylovkit(H;nev,tol,atol,blocksize,maxspace,maxiter,seed,rng)
    n=size(H,1)
    T=promote_type(eltype(H),Float64)
    T==Float64 || throw(ArgumentError("KrylovKit candidate backend currently requires a real Float64 action"))
    blocksize isa Integer && blocksize>0 || throw(ArgumentError("blocksize must be positive"))
    maxspace isa Integer && maxspace>0 || throw(ArgumentError("maxspace must be positive"))
    maxiter isa Integer && maxiter>0 || throw(ArgumentError("maxiter must be positive"))
    random_width=min(n,max(blocksize,nev+2))
    started=time_ns()
    seeds=isnothing(seed) ? nothing : seed isa StateSet ? seed.V :
        seed isa AbstractVector ? reshape(seed,:,1) : seed
    if !isnothing(seeds)
        size(seeds,1)==n || throw(DimensionMismatch("seed dimension"))
        eltype(seeds)<:Complex && (seeds=hcat(real.(seeds),imag.(seeds)))
        all(isfinite,seeds) || throw(ArgumentError("seed must be finite"))
    end
    seed_width=isnothing(seeds) ? 0 : min(nev,size(seeds,2))
    width=min(n,random_width+seed_width)
    Q=zeros(Float64,n,width)
    scratch=zeros(Float64,n)
    k=0
    if seed_width>0
        k=_append_orthogonal!(view(Q,:,1:seed_width),scratch,k,view(seeds,:,1:seed_width))
    end
    # Append a full independent random block, not just two guard directions:
    # an exact excited-state warm start can miss an entire degenerate low space.
    for attempt in 1:3
        k=_append_orthogonal!(Q,scratch,k,randn(rng,Float64,n,random_width))
        k==width && break
    end
    k==width || error("could not construct a full-rank KrylovKit starting block")
    setup_seconds=(time_ns()-started)*1e-9
    krylovdim=min(n,max(maxspace,2width,nev+2))
    # The library uses absolute residuals. This conservative mapping implies
    # both project criteria since their relative denominator is at least one.
    library_tol=isnothing(atol) ? tol : min(tol,atol)
    matvec_seconds=Ref(0.0)
    matvecs=Ref(0)
    function action(x)
        t=time_ns()
        y=Vector{Float64}(undef,n)
        mul!(y,H,x)
        matvec_seconds[]+=(time_ns()-t)*1e-9
        matvecs[]+=1
        y
    end
    initial=KrylovKit.Block([copy(view(Q,:,j)) for j in 1:width])
    alg=KrylovKit.BlockLanczos(;krylovdim,maxiter,tol=library_tol,
        orth=KrylovKit.ModifiedGramSchmidt2(),qr_tol=min(1e-12,library_tol),
        eager=false,verbosity=0)
    started=time_ns()
    values,vectors,info=KrylovKit.eigsolve(action,initial,nev,:SR,alg)
    solver_seconds=(time_ns()-started)*1e-9
    info.converged>=nev && length(values)>=nev ||
        error("KrylovKit BlockLanczos converged $(info.converged) of $nev requested states")
    order=sortperm(values)[1:nev]
    E=Float64.(values[order])
    V=hcat(vectors[order]...)
    all(isfinite,E) && all(isfinite,V) || error("KrylovKit returned non-finite eigenpairs")
    started=time_ns()
    residuals,absolute=_residuals(H,E,V)
    verification_seconds=(time_ns()-started)*1e-9
    absolute_tol=isnothing(atol) ? Inf : atol
    all(isfinite,residuals) && all(isfinite,absolute) &&
        maximum(residuals)<=tol && maximum(absolute)<=absolute_tol ||
        error("KrylovKit original-H residual exceeds tol=$tol or atol=$absolute_tol")
    StateSet(E,V,residuals;info=(method=:krylovkit_block_lanczos,backend=:krylovkit,
        complete=false,multiplicity_evidence=:block_residual_only,
        iterations=info.numiter,restarts=max(info.numiter-1,0),
        matvecs=matvecs[]+nev,library_numops=info.numops,
        absolute_residuals=absolute,orthogonalization=:krylovkit_mgs2,
        requested_blocksize=blocksize,actual_blocksize=width,random_blocksize=random_width,
        seed_columns=seed_width,krylovdim,library_tol,
        library_version=string(Base.pkgversion(KrylovKit)),library_converged=info.converged,
        library_residuals=info.normres[order],
        phase_seconds=(matvec=matvec_seconds[],setup_orthogonal=setup_seconds,
            solver_other=max(0.0,solver_seconds-matvec_seconds[]),
            residual_verification=verification_seconds)))
end
