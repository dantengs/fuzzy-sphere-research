include(joinpath(@__DIR__,"common.jl"))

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
function solve_window(H,C,dim,k,seed)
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
    resolve_c2!(E,V,C);d=diagnostics(H,C,E,V)
    (;E,V,d,converged,provenance)
end
function extend_pair(profile,a,b)
    p=load_profile(profile);out=p["output_root"];pair=assemble_pair(p,a,b)
    windows=Dict(l=>frozen_window(p,a,b,l;vectors=false) for l in 0:2)
    # Every saved source survives; this conservative global frontier covers every C2.
    # Same-L components for L=1,2 are required as well as L±1.
    required=Dict(l=>maximum(maximum(windows[s].E) for s in 0:2 if l in (s==0 ? [1] : [s-1,s,s+1])) for l in 0:3)
    for l in 0:3
        ops=block_ops(p,pair,l);needed=required[l]
        dest=joinpath(out,"targets",key(a,b,l)*".ckpt")
        if isdir(dest)
            old=checked_checkpoint(dest)
            old.profile_sha==hashfile(profile)&&old.runner_sha==hashfile(@__FILE__)&&old.code_sha==code_sha()&&old.package_sha==PACKAGE_SHA||error("Resume identity changed")
            continue
        end
        if l<=2
            w=frozen_window(p,a,b,l);w.dim==ops.space.dim||error("Frozen basis dimension differs")
            d=diagnostics(ops.H,ops.C,w.E,w.V)
            c2_difference=maximum(abs.(d.C2-w.C2))
            c2_difference<=1e-6||error("Frozen C2 labels differ from fresh action")
            # Action/residual witness on every original vector before any source reuse.
            witness=joinpath(out,"compatibility",key(a,b,l)*".toml")
            if !isfile(witness)
                write_toml(witness,Dict("source_sha"=>w.sha,"basis_sha"=>p["basis_sha256"],"package_sha"=>PACKAGE_SHA,"code_sha"=>code_sha(),"max_H_residual"=>maximum(d.rh),"max_C2_residual"=>maximum(d.rc),"max_C2_label_difference"=>c2_difference,"orthogonality"=>d.orthogonality,"all_original_states_checked"=>length(w.E)))
            end
            if frontier_status(w.E,w.dim,needed)
                # Reuse the authenticated complete lowest prefix when it already
                # exceeds every required source energy. Original states stay intact.
                # This is inherited producer provenance, not a new independent solve.
                q=(E=w.E,V=w.V,d=d,dim=w.dim,requested=length(w.E),required_energy=needed,
                   profile_sha=hashfile(profile),runner_sha=hashfile(@__FILE__),code_sha=code_sha(),package_sha=PACKAGE_SHA,source_run_sha=p["source_run_sha256"],basis_sha=p["basis_sha256"],
                   a=a,b=b,l=l,status="guarded_lowest_window",guard_energy=needed,
                   provenance="frozen_hash_pinned_unfiltered_lowest_prefix_with_fresh_H_C2_action_check",original_eig_sha=w.sha)
                save_checkpoint(dest,q);GC.gc();continue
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
            trial=joinpath(out,"attempts",key(a,b,l),"k$k.ckpt")
            q=if isdir(trial)
                x=checked_checkpoint(trial)
                x.profile_sha==hashfile(profile)&&x.runner_sha==hashfile(@__FILE__)&&x.code_sha==code_sha()&&x.package_sha==PACKAGE_SHA||error("Stale attempt")
                x
            else
                x=solve_window(ops.H,ops.C,ops.space.dim,k,71231+100a+10b+l)
                x=merge(x,(profile_sha=hashfile(profile),runner_sha=hashfile(@__FILE__),code_sha=code_sha(),package_sha=PACKAGE_SHA,dim=ops.space.dim,requested=k,required_energy=needed,source_run_sha=p["source_run_sha256"],basis_sha=p["basis_sha256"],a=a,b=b,l=l))
                save_checkpoint(trial,x);x
            end
            if frontier_status(q.E,q.dim,needed)
                # Independent deterministic seed compares the complete accepted prefix.
                # Residuals alone do not certify that lower states were not skipped.
                v=solve_window(ops.H,ops.C,q.dim,length(q.E),99871+100a+10b+l)
                length(v.E)>=length(q.E)&&maximum(abs.(v.E[1:length(q.E)]-q.E))<=1e-7||error("Independent lowest-window mismatch")
                # Require equal subspace, robust under signs and degenerate rotations.
                minimum_overlap=minimum(svdvals(v.V[:,1:length(q.E)]'*q.V))
                minimum_overlap>=1-1e-5||error("Independent lowest-window subspace mismatch")
                save_checkpoint(dest,merge(q,(status="guarded_lowest_window",independent_seed=99871+100a+10b+l,independent_max_energy_error=maximum(abs.(v.E[1:length(q.E)]-q.E)),independent_min_subspace_singular_value=minimum_overlap,independent_converged=v.converged,independent_provenance=v.provenance,independent_max_H_residual=maximum(v.d.rh),independent_max_C2_residual=maximum(v.d.rc),independent_orthogonality=v.d.orthogonality,guard_energy=needed)))
                closed=true;break
            end
        end
        closed||error("INCOMPLETE_TARGET_WINDOW $(key(a,b,l)): finite state cap reached; raise cap explicitly, retain attempts")
        GC.gc()
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==3||error("usage: extend_targets.jl PROFILE sA sB")
    extend_pair(ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3]))
end
