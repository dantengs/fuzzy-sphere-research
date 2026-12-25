isdefined(@__MODULE__,:PairContext)||include(joinpath(@__DIR__,"common.jl"))

# Complete each numerically degenerate cluster by resolving C2 inside it.
function resolve_c2!(E,V,C;tol=1e-7)
    first=1
    while first<=length(E)
        last=first
        while last<length(E)&&E[last+1]-E[first]<=tol;last+=1;end
        if last>first
            W=V[:,first:last];CW=hcat([C*W[:,j] for j in axes(W,2)]...)
            U=eigen(Hermitian(W'*CW)).vectors;V[:,first:last]=W*U
        end
        first=last+1
    end
end
function solve_window(H,C,dim,k,seed;policy=nothing)
    policy===nothing||threads(policy,:orthog)
    if dim<=512
        A=hcat([H*[Float64(i==j) for i in 1:dim] for j in 1:dim]...)
        norm(A-A')<=1e-7*max(1,norm(A))||error("Dense H Hermiticity")
        D=eigen(Hermitian(A));E=D.values;V=D.vectors;converged=dim
        provenance="exact_dense_all_eigenvalues"
    else
        k<dim||error("Full large-block dense solve forbidden; cap reached")
        init=randn(MersenneTwister(seed),dim)
        E,vs,info=KrylovKit.eigsolve(x->H*x,init,k,:SR;issymmetric=true,tol=1e-10,krylovdim=min(dim,max(2k+20,80)),maxiter=500)
        info.converged>=k||error("Solver did not converge requested lowest window")
        order=sortperm(E);E=Float64.(E[order]);V=Matrix{Float64}(hcat(vs...))[:,order]
        converged=info.converged;provenance="unfiltered_SR_random_full_basis"
    end
    resolve_c2!(E,V,C);d=diagnostics(H,C,E,V;policy)
    (;E,V,d,converged,provenance)
end
function extend_pair(profile,a,b;context=nothing)
    p=load_profile(profile);out=p["output_root"]
    pair=context
    windows=Dict(l=>frozen_window(p,a,b,l;vectors=false) for l in 0:2)
    # Every saved source survives; this conservative global frontier covers every C2.
    # Same-L components for L=1,2 are required as well as L±1.
    required=Dict(l=>maximum(maximum(windows[s].E) for s in 0:2 if l in (s==0 ? [1] : [s-1,s,s+1])) for l in 0:3)
    for l in 0:3
        needed=required[l]
        dest=joinpath(out,"targets",key(a,b,l)*".ckpt")
        if isdir(dest)
            old=checked_checkpoint_metadata(dest)
            verify_target_identity(dest,old,p,profile;kind="target")
            (old.a,old.b,old.l)==(a,b,l)&&frontier_status(old.E,old.dim,needed)||error("Resumed target does not cover actual requested frontier")
            if l<=2
                if pair===nothing;pair=PairContext(p,a,b;profile_path=profile);end
                ensure_source_compatibility(pair,l)
            end
            continue
        end
        if pair===nothing;pair=PairContext(p,a,b;profile_path=profile);end
        assemble_pair(p,a,b;context=pair)
        ops=block_ops(p,pair,l)
        if l<=2
            w=phase(p,"source_vectors";detail=key(a,b,l)) do;frozen_window(p,a,b,l;context=pair);end
            w.dim==ops.space.dim||error("Frozen basis dimension differs")
            d=phase(p,"source_H_C2_validation";detail=key(a,b,l)) do
                diagnostics(ops.H,ops.C,w.E,w.V;policy=p,known_orthogonality=w.orthogonality)
            end
            c2_difference=maximum(abs.(d.C2-w.C2))
            c2_difference<=1e-6||error("Frozen C2 labels differ from fresh action")
            # Action/residual witness on every original vector before any source reuse.
            witness=joinpath(out,"compatibility",key(a,b,l)*".toml")
            if !isfile(witness)
                write_toml(witness,Dict("source_sha"=>w.sha,"basis_sha"=>p["basis_sha256"],"package_sha"=>PACKAGE_SHA,"code_sha"=>code_sha(),"semantic_sha"=>semantic_digest(p),"max_H_residual"=>maximum(d.rh),"max_C2_residual"=>maximum(d.rc),"max_C2_label_difference"=>c2_difference,"orthogonality"=>d.orthogonality,"all_original_states_checked"=>length(w.E)))
            else
                prior=TOML.parsefile(witness)
                prior["code_sha"]==code_sha()&&prior["source_sha"]==w.sha||error("Existing compatibility receipt differs")
            end
            if frontier_status(w.E,w.dim,needed)
                # Reuse the authenticated complete lowest prefix when it already
                # exceeds every required source energy. Original states stay intact.
                # This is inherited producer provenance, not a new independent solve.
                q=(E=w.E,V=w.V,d=d,dim=w.dim,requested=length(w.E),required_energy=needed,
                   profile_sha=hashfile(profile),runner_sha=hashfile(@__FILE__),code_sha=code_sha(),package_sha=PACKAGE_SHA,semantic_sha=semantic_digest(p),execution_policy=execution_policy(p),source_run_sha=p["source_run_sha256"],basis_sha=p["basis_sha256"],
                   a=a,b=b,l=l,status="guarded_lowest_window",guard_energy=needed,
                   provenance="frozen_hash_pinned_unfiltered_lowest_prefix_with_fresh_H_C2_action_check",original_eig_sha=w.sha)
                save_indexed_checkpoint(dest,q);continue
            end
        end
        # Fresh unfiltered solve establishes lowest-window provenance independently
        # and avoids asserting that a saved frozen terminal gap proves closure.
        closed=false
        for k in requests(p["initial_nev"],p["maximum_nev"],ops.space.dim)
            # Bound Krylov+two-result-vector workspaces before allocating them.
            # The root job also guards aggregate RSS (operator caches are additional).
            estimated_vectors_gib=8.0*ops.space.dim*(4k+50)/2.0^30
            estimated_vectors_gib<=get(p,"vector_budget_gib",200.)||error("INCOMPLETE_MEMORY_BUDGET: requested k=$k needs estimated vector workspace $estimated_vectors_gib GiB")
            # RSS already contains live pair cache and operators; do not add cache
            # again. Non-Linux fallback accounts for at least the bounded cache.
            rss_bytes=process_metrics().rss
            base_gib=max(rss_bytes,pair.cache_bytes)/2.0^30
            base_gib+estimated_vectors_gib<=get(p,"worker_memory_budget_gib",330.)||error("INCOMPLETE_WORKER_MEMORY_BUDGET: RSS/cache $base_gib GiB plus estimated workspace $estimated_vectors_gib GiB")
            trial=joinpath(out,"attempts",key(a,b,l),"k$k.ckpt")
            q=if isdir(trial)
                x=checked_checkpoint_cached(trial)
                verify_target_identity(trial,x,p,profile;kind="attempt")
                (x.a,x.b,x.l)==(a,b,l)&&x.dim==ops.space.dim&&x.requested==k||error("Attempt block/request differs")
                x
            else
                x=phase(p,"solve_primary";detail="$(key(a,b,l)) k=$k") do
                    solve_window(ops.H,ops.C,ops.space.dim,k,71231+100a+10b+l;policy=p)
                end
                x=merge(x,(profile_sha=hashfile(profile),runner_sha=hashfile(@__FILE__),code_sha=code_sha(),package_sha=PACKAGE_SHA,semantic_sha=semantic_digest(p),execution_policy=execution_policy(p),dim=ops.space.dim,requested=k,required_energy=needed,source_run_sha=p["source_run_sha256"],basis_sha=p["basis_sha256"],a=a,b=b,l=l))
                save_indexed_checkpoint(trial,x);x
            end
            if frontier_status(q.E,q.dim,needed)
                # Independent deterministic seed compares the complete accepted prefix.
                # Residuals alone do not certify that lower states were not skipped.
                v=phase(p,"solve_independent";detail="$(key(a,b,l)) k=$(length(q.E))") do
                    solve_window(ops.H,ops.C,q.dim,length(q.E),99871+100a+10b+l;policy=p)
                end
                length(v.E)>=length(q.E)&&maximum(abs.(v.E[1:length(q.E)]-q.E))<=1e-7||error("Independent lowest-window mismatch")
                # Require equal subspace, robust under signs and degenerate rotations.
                threads(p,:orthog)
                minimum_overlap=minimum(svdvals(view(v.V,:,1:length(q.E))'*q.V))
                minimum_overlap>=1-1e-5||error("Independent lowest-window subspace mismatch")
                save_indexed_checkpoint(dest,merge(q,(status="guarded_lowest_window",profile_sha=hashfile(profile),runner_sha=hashfile(@__FILE__),code_sha=code_sha(),package_sha=PACKAGE_SHA,semantic_sha=semantic_digest(p),execution_policy=execution_policy(p),primary_attempt_sha=hashfile(joinpath(trial,"payload.jls")),primary_attempt_producer_code=q.code_sha,independent_seed=99871+100a+10b+l,independent_max_energy_error=maximum(abs.(v.E[1:length(q.E)]-q.E)),independent_min_subspace_singular_value=minimum_overlap,independent_converged=v.converged,independent_provenance=v.provenance,independent_max_H_residual=maximum(v.d.rh),independent_max_C2_residual=maximum(v.d.rc),independent_orthogonality=v.d.orthogonality,guard_energy=needed)))
                closed=true;break
            end
        end
        closed||error("INCOMPLETE_TARGET_WINDOW $(key(a,b,l)): finite state cap reached; raise cap explicitly, retain attempts")
    end
    context===nothing&&pair!==nothing&&context_release!(pair)
    nothing
end
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==3||error("usage: extend_targets.jl PROFILE sA sB")
    extend_pair(ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3]))
end
