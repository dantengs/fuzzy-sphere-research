isdefined(@__MODULE__,:PairContext)||include(joinpath(@__DIR__,"common.jl"))
isdefined(@__MODULE__,:ZhouGenerator)||include(joinpath(@__DIR__,"ZhouGenerator.jl"))
using .ZhouGenerator
# Tcc_v0.0.1: shared segment-operator library and block action (same arrays, see Tcc RESULTS.md B7).
isdefined(@__MODULE__,:Tcc)||include(joinpath(@__DIR__,"..","src","Tcc.jl"))
const TCC_LIB=Ref{Any}(nothing)
function tcc_library(p)
    TCC_LIB[]===nothing&&(TCC_LIB[]=Tcc.SegLibrary(builder=:tiled,tile_width=get(p,"tcc_tile",64),
        workers=get(p,"tcc_build_workers",min(64,Threads.nthreads())),opmat_threads=p["build_native"]))
    TCC_LIB[]
end
"""Drop library operators of a pair's spaces (called when its PairContext is released)."""
function tcc_release!(ctx)
    TCC_LIB[]===nothing&&return
    ctx.sp===nothing&&return
    for s in ctx.sp;Tcc.release!(TCC_LIB[],s);end
end

kk_timed(f,p,label)=phase(f,p,label)

function shared_kk_segments(ctx)
    p=ctx.p
    cachekey=(:kk_generator_segments,p["N"],p["g"],ctx.a,ctx.b,p["basis_sha256"],
        p["source_run_sha256"],PACKAGE_SHA,string(FuzzifiED.ElementType),hashfile(joinpath(@__DIR__,"ZhouGenerator.jl")))
    shared=context_get!(ctx,cachekey;pin=true) do
        threads(p,:build)
        terms=kk_timed(p,"s$(ctx.a)_s$(ctx.b)_generator_terms") do
            c=generator_candidates(p["N"]);[c.density_squared,c.symplectic_pair_squared]
        end
        sg=[kk_timed(p,"s$(ctx.a)_s$(ctx.b)_generator_SG_$i") do
            Tcc.segops!(tcc_library(p),ctx.sp,terms[i])
        end for i in eachindex(terms)]
        (key=cachekey,spaces=(ctx.sp[1],ctx.sp[2]),terms=terms,sg=sg)
    end
    shared.key==cachekey&&shared.spaces[1]===ctx.sp[1]&&shared.spaces[2]===ctx.sp[2]||error("Shared generator SG ordered-space identity changed")
    shared
end

function target_window(p,a,b,l,profile;context=nothing,vectors=true)
    path=joinpath(p["output_root"],"targets",key(a,b,l)*".ckpt")
    isdir(path)||return nothing
    t=if !vectors
        checked_checkpoint_metadata(path)
    else
        context===nothing ? checked_checkpoint_cached(path) : context_checkpoint(context,path)
    end
    verify_target_identity(path,t,p,profile;kind="target")
    (t.a,t.b,t.l)==(a,b,l)&&t.status=="guarded_lowest_window"||error("Wrong target")
    t.basis_sha==p["basis_sha256"]&&t.source_run_sha==p["source_run_sha256"]||error("Target physical basis differs")
    # The authenticated loader above hashes the payload; reading its checked receipt
    # does not trigger another full multi-gigabyte pass.
    merge(t,(sha=strip(read(joinpath(path,"sha256.txt"),String)),C2=t.d.C2,max_h=maximum(t.d.rh)))
end

function verify_kk_edge(path,e,p,profile,expected)
    e.identity.source_sha==expected.source_sha&&e.identity.target_sha==expected.target_sha||error("KK source/target gauge differs")
    if e.identity==expected
        return true
    end
    if hasproperty(e,:semantic_sha)&&e.semantic_sha==semantic_digest(p)&&
       e.identity.runner_sha==expected.runner_sha&&e.identity.code_sha==expected.code_sha&&
       e.identity.package_sha==expected.package_sha&&e.identity.generator_sha==expected.generator_sha
        # Execution policy changes do not rewrite authenticated raw physical arrays.
        return true
    end
    isdefined(@__MODULE__,:CheckpointImport)||error("KK edge requires independent physics/performance import acceptance")
    CheckpointImport.verify_import_receipt(path,e,p,profile;kind="kk_edge",
        semantic_identity=semantic_identity(p),execution_policy=execution_policy(p),code_sha=code_sha(),
        verified_payload_sha=strip(read(joinpath(path,"sha256.txt"),String)))
    true
end

function kk_operators(ctx,li,lf)
    p=ctx.p;ss=context_space(ctx,li);ts=context_space(ctx,lf);shared=shared_kk_segments(ctx)
    threads(p,:build)
    ops=kk_timed(p,"$(key(ctx.a,ctx.b,li))_to_L$(lf)_composite_build") do
        [begin
            op=BuildCompOperator(ss,ts,t,shared.sg[i],2;disp_std=false,num_th=p["build_native"])
            op.sgop===shared.sg[i]||error("Composite constructor replaced shared SG")
            op
        end for (i,t) in enumerate(shared.terms)]
    end
    ops[1]!==ops[2]||error("Distinct generator candidates share mutable composite operator")
    ops
end

function kk_overlaps(p,ops,source_vectors,target_vectors;label="KK",capture_images=false)
    nS=size(source_vectors,2);Ms=[zeros(size(target_vectors,2),nS) for _ in ops];G=zeros(2,2,nS)
    Y=capture_images ? [zeros(size(target_vectors,1),nS) for _ in ops] : nothing
    chunk=get(p,"tcc_block",nS);workers=p["action_threads"]
    plans=[Tcc.matvec_plan(op;workers=workers,granularity=1) for op in ops]
    for c0 in 1:chunk:nS
        cols=c0:min(c0+chunk-1,nS);X=Matrix(view(source_vectors,:,cols))
        threads(p,:action)
        images=kk_timed(p,"$(label)_block_action_$(first(cols))") do
            [Tcc.tcc_mul_block!(zeros(size(target_vectors,1),length(cols)),op,X,pl;workers=workers) for (op,pl) in zip(ops,plans)]
        end
        if capture_images;for x in 1:2;Y[x][:,cols]=images[x];end;end
        threads(p,:projection)
        kk_timed(p,"$(label)_block_projection_$(first(cols))") do
            for x in 1:2
                mul!(view(Ms[x],:,cols),adjoint(target_vectors),images[x])
                for y in 1:2,(k,j) in enumerate(cols);G[x,y,j]=dot(view(images[x],:,k),view(images[y],:,k));end
                for (k,j) in enumerate(cols)
                    sum(abs2,view(Ms[x],:,j))<=G[x,x,j]+1e-7*max(1,G[x,x,j])||error("Capture exceeds image norm")
                end
            end
        end
    end
    capture_images ? (;overlaps=Ms,image_gram=G,images=Y) : (;overlaps=Ms,image_gram=G)
end

function make_edge(p,profile,a,b,li,lf;context=nothing)
    if context===nothing
        ctx=PairContext(p,a,b;profile_path=profile)
        try;return make_edge(p,profile,a,b,li,lf;context=ctx)
        finally;tcc_release!(ctx);context_release!(ctx);end
    end
    ctx=context
    (ctx.a,ctx.b)==(a,b)&&ctx.p==p||error("KK PairContext differs")
    ensure_source_compatibility(ctx,li)
    path=joinpath(p["output_root"],"kk/edges",key(a,b,li)*"_to_L$(lf).ckpt")
    S=frozen_window(p,a,b,li;vectors=false,context=ctx);T=target_window(p,a,b,lf,profile;vectors=false,context=ctx)
    T===nothing&&return nothing
    identity=(source_sha=S.sha,target_sha=T.sha,profile_sha=hashfile(profile),runner_sha=hashfile(@__FILE__),code_sha=code_sha(),package_sha=PACKAGE_SHA,generator_sha=hashfile(joinpath(@__DIR__,"ZhouGenerator.jl")))
    if isdir(path)
        old=checked_checkpoint_cached(path);verify_kk_edge(path,old,p,profile,identity);return old
    end
    S=frozen_window(p,a,b,li;context=ctx);T=target_window(p,a,b,lf,profile;context=ctx)
    # Frozen-vector validation is mandatory even when a target cache is reused.
    witness=joinpath(p["output_root"],"compatibility",key(a,b,li)*".toml")
    w=TOML.parsefile(witness)
    w["source_sha"]==S.sha&&w["basis_sha"]==p["basis_sha256"]&&w["package_sha"]==PACKAGE_SHA&&w["code_sha"]==code_sha()||error("Source action witness differs")
    threads(p,:build)
    ss=context_space(ctx,li);ts=context_space(ctx,lf)
    ss.dim==S.dim&&ts.dim==T.dim||error("Source/target basis dimensions differ")
    # Each angular direction owns its composite connectivity and action workspace.
    # Only immutable segment-operator arrays are shared across the seven directions.
    ops=kk_operators(ctx,li,lf)
    arrays=kk_overlaps(p,ops,S.V,T.V;label="$(key(a,b,li))_to_L$(lf)")
    Ms,G=arrays.overlaps,arrays.image_gram
    mask=[abs(t-s)>1e-5 for t in T.C2,s in S.C2]
    all(norm(M.*mask)<=1e-6*max(1,norm(M)) for M in Ms)||error("Generator changes C2")
    e=(identity=identity,semantic_sha=semantic_digest(p),execution_policy=execution_policy(p),a=a,b=b,li=li,lf=lf,source_E=S.E,source_C2=S.C2,target_E=T.E,target_C2=T.C2,
       source_dim=S.dim,target_dim=T.dim,overlaps=Ms,image_gram=G,energy_atol=max(1e-8,10(S.max_h+T.max_h)),
       target_full=length(T.E)==T.dim,target_frontier=length(T.E)==T.dim ? Inf : maximum(T.E),
       basis_overlap=li==lf ? T.V'*S.V : zeros(0,0))
    save_checkpoint(path,e);e
end
ids(C,c)=findall(x->abs(x-c)<1e-5,C)
function calibration(p,profile;context=nothing)
    path=joinpath(p["output_root"],"kk/calibration.ckpt")
    if isdir(path)
        old=checked_checkpoint_cached(path)
        edge=checked_checkpoint_cached(joinpath(p["output_root"],"kk/edges",key(0,0,0)*"_to_L1.ckpt"))
        expected=(source_sha=strip(read(joinpath(p["source_root"],"blocks",key(0,0,0),"eig.ckpt/sha256.txt"),String)),
            target_sha=strip(read(joinpath(p["output_root"],"targets",key(0,0,1)*".ckpt/sha256.txt"),String)),
            profile_sha=hashfile(profile),runner_sha=hashfile(@__FILE__),code_sha=code_sha(),package_sha=PACKAGE_SHA,generator_sha=hashfile(joinpath(@__DIR__,"ZhouGenerator.jl")))
        old.edge_identity==edge.identity&&old.profile_sha==hashfile(profile)||error("Cached calibration identity changed")
        verify_kk_edge(joinpath(p["output_root"],"kk/edges",key(0,0,0)*"_to_L1.ckpt"),edge,p,profile,expected)
        # Authenticate the referenced target/source payload receipts without loading vectors.
        checked_checkpoint_cached(joinpath(p["source_root"],"blocks",key(0,0,0),"eig.ckpt");load=false)
        checked_checkpoint_cached(joinpath(p["output_root"],"targets",key(0,0,1)*".ckpt");load=false)
        J=frozen_window(p,0,1,1;vectors=false)
        old.current_sha==J.sha||error("Cached calibration current gauge differs")
        return old
    end
    cctx=context!==nothing&&(context.a,context.b)==(0,0) ? context : nothing
    e=make_edge(p,profile,0,0,0,1;context=cctx);e===nothing&&error("Missing L1 calibration target")
    J=frozen_window(p,0,1,1;vectors=false)
    threads(p,:orthog)
    sing=ids(e.source_C2,0);length(sing)>=2||error("Missing S")
    v,s=sing[1:2];js=ids(J.C2,3);isempty(js)&&error("Missing current")
    current=js[argmin(J.E[js])];alpha=2/(J.E[current]-e.source_E[v]);alpha>0||error("Invalid energy scale")
    delta=alpha*(e.source_E[s]-e.source_E[v]);ds=ids(e.target_C2,0);isempty(ds)&&error("Missing descendant")
    descendant=ds[argmin(abs.(e.target_E[ds].-e.source_E[s].-1/alpha))]
    amplitudes=[M[descendant,s] for M in e.overlaps];sgn=sign(amplitudes[argmax(abs.(amplitudes))]);sgn!=0||error("Zero calibration")
    D=eigen(Hermitian(e.image_gram[:,:,v]));factor=Diagonal(sqrt.(max.(D.values,0)))*D.vectors'
    fit=fit_vacuum_generator(factor,amplitudes*sgn,sqrt(2delta))
    coefficients=fit.coefficients
    if p["N"]==11
        legacy=p["legacy_calibration"]
        norm(coefficients-legacy["coefficients"])<=1e-5||error("Frozen generator coefficient regression failed")
        abs(alpha-legacy["alpha"])<=1e-10||error("Frozen energy scale regression failed")
        abs(fit.leakage-legacy["vacuum_leakage"])<=1e-7||error("Frozen vacuum Gram regression failed")
        coefficients=legacy["coefficients"]
    end
    r=(coefficients=coefficients,alpha=alpha,E0=e.source_E[v],current_sha=J.sha,
       edge_identity=e.identity,profile_sha=hashfile(profile),vacuum=v,singlet=s,current=current,descendant=descendant,
       descendant_gap_error=alpha*(e.target_E[descendant]-e.source_E[s])-1,leakage=fit.leakage,calibration_error=fit.calibration_error)
    if isdir(path);checked_checkpoint(path)==r||error("Calibration changed");else;save_checkpoint(path,r);end
    r
end
function classify_edges(edges,S,li,coeff;threshold=.25)
    required=li==0 ? [1] : [li-1,li,li+1]
    missing=setdiff(required,[e.lf for e in edges]);result=Any[]
    for c in sort(unique(round.(Int,S.C2)))
        allids=ids(S.C2,c)
        # Unavailable angular terms produce explicit missing records, never zeros.
        guarded=isempty(missing) ? [i for i in allids if all(S.E[i]<e.target_frontier-e.energy_atol for e in edges)] : Int[]
        excluded=setdiff(allids,guarded)
        if isempty(guarded)
            push!(result,(C2=c,source_ids=guarded,excluded_ids=excluded,missing_L=missing,status="incomplete",K2=nothing,Q=nothing,energies=nothing));continue
        end
        K2=zeros(length(guarded),length(guarded));emptychannels=Int[]
        for e in edges
            ti=ids(e.target_C2,c);isempty(ti)&&push!(emptychannels,e.lf)
            M=coeff[1]*e.overlaps[1][ti,guarded]+coeff[2]*e.overlaps[2][ti,guarded]
            K=M.*[e.target_E[t]<S.E[s]-e.energy_atol for t in ti,s in guarded]
            K2 .+= (2e.lf+1)/(2li+1)*(K'*K)
        end
        F=eigen(Hermitian(K2));minimum(F.values)>=-1e-8||error("Negative K2")
        keep=findall(<=(threshold),F.values);Q=F.vectors[:,keep]
        D=eigen(Hermitian(Q'*Diagonal(S.E[guarded])*Q));Q=Q*D.vectors
        residual=[norm(Diagonal(S.E[guarded])*Q[:,i]-D.values[i]*Q[:,i]) for i in eachindex(D.values)]
        push!(result,(C2=c,source_ids=guarded,excluded_ids=excluded,missing_L=missing,status=isempty(excluded) ? "finite_saved_window_complete_K_action" : "partial_source_coverage",
                      K2=K2,k2_values=F.values,Q=Q,energies=D.values,energy_mixing_residual=residual,globally_guarded_empty_target_L=emptychannels,
                      source_boundary_multiplet_status="original_saved_frontier_not_certified_complete",CFT_primary_certified=false))
    end
    result
end
function export_csv(path,header,rows)
    io=IOBuffer();println(io,join(header,","))
    for row in rows
        println(io,join(("\""*replace(string(x),'"'=>"\"\"")*"\"" for x in row),","))
    end
    content=String(take!(io))
    if isfile(path);read(path,String)==content||error("Export changed: $path")
    else;mkpath(dirname(path));write(path,content);end
end
function state_key(p,a,b,l,sha,i)
    join((p["source_run_sha256"],p["N"],@sprintf("%.17g",p["g"]),a,b,l,sha,i),"|")
end
function export_pair(p,profile,a,b,all_results,all_edges)
    root=joinpath(p["output_root"],"kk/exports","s$(a)_s$(b)")
    states=Any[];coefficients=Any[];links=Any[];targets=Any[];coverage=Any[];complete=true
    for r in all_results, (threshold,channels) in r.threshold_channels, ch in channels
        complete &= isempty(ch.excluded_ids)&&isempty(ch.missing_L)
        push!(coverage,(a,b,r.L,ch.C2,threshold,join(ch.source_ids,";"),join(ch.excluded_ids,";"),join(ch.missing_L,";"),ch.status))
        ch.Q===nothing&&continue
        for j in axes(ch.Q,2)
            id="s$(a)_s$(b)_L$(r.L)_C2$(ch.C2)_t$(threshold)_m$(j)"
            kexpect=dot(ch.Q[:,j],ch.K2*ch.Q[:,j])
            push!(states,(id,"s$(a)_s$(b)",r.L,ch.C2,j,threshold,ch.energies[j],r.calibration.alpha*(ch.energies[j]-r.calibration.E0),ch.energy_mixing_residual[j],kexpect,"projected_saved_window_only",r.source_sha))
            for (x,source_index) in enumerate(ch.source_ids)
                push!(coefficients,(id,"s$(a)_s$(b)",r.L,ch.C2,j,source_index,state_key(p,a,b,r.L,r.source_sha,source_index),ch.Q[x,j],0.))
            end
        end
    end
    for e in all_edges
        c=all_results[1].calibration.coefficients;M=c[1]*e.overlaps[1]+c[2]*e.overlaps[2]
        for s in eachindex(e.source_E), t in eachindex(e.target_E)
            push!(links,("s$(a)_s$(b)",e.li,e.lf,s,t,e.identity.source_sha,e.identity.target_sha,M[t,s],(2*e.lf+1)/(2*e.li+1),abs(e.source_C2[s]-e.target_C2[t])<1e-5,e.target_E[t]<e.source_E[s]-e.energy_atol))
        end
        for t in eachindex(e.target_E)
            push!(targets,("s$(a)_s$(b)",e.lf,e.identity.target_sha,t,e.target_E[t],e.target_C2[t],e.target_dim,e.target_frontier))
        end
    end
    export_csv(joinpath(root,"projected_states.csv"),["projection_id","pair","L","C2","mode","threshold","energy","delta","Hmixres","K2_expectation","status","source_eig_sha"],states)
    export_csv(joinpath(root,"projection_coefficients.csv"),["projection_id","pair","L","C2","mode","source_index","source_state_key","real","imag"],coefficients)
    export_csv(joinpath(root,"generator_links.csv"),["pair","source_L","target_L","source_index","target_index","source_eig_sha","target_eig_sha","amplitude","weight","same_C2","strictly_lowering"],links)
    export_csv(joinpath(root,"target_states.csv"),["pair","L","eig_sha","index","energy","C2","dimension","global_frontier"],unique(targets))
    export_csv(joinpath(root,"channel_coverage.csv"),["sA","sB","L","C2","threshold","source_indices","excluded_indices","missing_L","status"],coverage)
    receipt=joinpath(root,"validation.toml")
    if !isfile(receipt)
        write_toml(receipt,Dict("status"=>complete ? "numerical_pass_finite_window" : "incomplete","pair"=>"s$(a)_s$(b)","N"=>p["N"],"g"=>p["g"],"profile_sha"=>hashfile(profile),"code_sha"=>code_sha(),"package_sha"=>PACKAGE_SHA,"run_payload_sha256"=>p["source_run_sha256"],"basis_payload_sha256"=>p["basis_sha256"],"output_sha256"=>Dict(f=>hashfile(joinpath(root,f)) for f in ("projected_states.csv","projection_coefficients.csv","generator_links.csv","target_states.csv","channel_coverage.csv"))))
    end
end
function kk_pair(profile,a,b;context=nothing)
    p=context===nothing ? load_profile(profile) : context.p
    ctx=context===nothing ? PairContext(p,a,b;profile_path=profile) : context
    (ctx.a,ctx.b)==(a,b)&&hashfile(profile)==hashfile(ctx.profile_path)||error("KK pair context/profile differs")
    try
        return kk_pair_context(profile,ctx)
    finally
        context===nothing&&(tcc_release!(ctx);context_release!(ctx))
    end
end

function kk_pair_context(profile,ctx)
    p,a,b=ctx.p,ctx.a,ctx.b;fit=calibration(p,profile;context=ctx)
    all_results=Any[];all_edges=Any[]
    for li in 0:2
        path=joinpath(p["output_root"],"kk/projections",key(a,b,li)*".ckpt")
        edges=Any[]
        for lf in (li==0 ? [1] : [li-1,li,li+1])
            e=make_edge(p,profile,a,b,li,lf;context=ctx);e===nothing||push!(edges,e)
        end
        S=frozen_window(p,a,b,li;vectors=false,context=ctx)
        threads(p,:orthog)
        threshold_channels=[(t,classify_edges(edges,S,li,fit.coefficients;threshold=t)) for t in (.05,.1,.25,.5)]
        r=(profile_sha=hashfile(profile),runner_sha=hashfile(@__FILE__),source_sha=S.sha,source_indices=collect(eachindex(S.E)),a=a,b=b,L=li,source_E=S.E,source_C2=S.C2,
           calibration=fit,channels=threshold_channels[3][2],threshold_channels=threshold_channels,edge_identities=[e.identity for e in edges])
        if isdir(path);checked_checkpoint(path)==r||error("Projection changed");else;save_checkpoint(path,r);end
        push!(all_results,r);append!(all_edges,edges)
    end
    export_pair(p,profile,a,b,all_results,all_edges)
end
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==3||error("usage: run_kk.jl PROFILE sA sB")
    kk_pair(ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3]))
end
