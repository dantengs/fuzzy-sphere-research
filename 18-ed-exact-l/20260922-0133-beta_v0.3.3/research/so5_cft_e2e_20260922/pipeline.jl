# Selected SO(5) targets, assembled target Hamiltonians and the original K/OPE tail.
# No production entrypoint is replaced by including this file.
const DQCP_ONLY_E2E=true
include(joinpath(@__DIR__,"../N10_arpack_target_20260922/pipeline.jl"))
include(joinpath(@__DIR__,"../../experiments/dqcp_sector_pipeline.jl"))
if !isdefined(@__MODULE__,:ReducedArpackSolver)
    include(joinpath(@__DIR__,"../so5_exactl_reduction_20260921/arpack_adapter.jl"))
end

const TARGET_C2=Dict("scalar"=>0.,"descendant"=>0.,"stress"=>0.,"vector"=>2.)
const TARGET_RANK_N10=Dict("scalar"=>8270,"descendant"=>23138,"stress"=>38579,"vector"=>22242)
file_sha(path)=bytes2hex(open(sha256,path))
toml_safe(x::NamedTuple)=Dict(string(k)=>toml_safe(v) for (k,v) in pairs(x))
toml_safe(x::AbstractDict)=Dict(string(k)=>toml_safe(v) for (k,v) in x)
toml_safe(x::AbstractArray)=map(toml_safe,x)
toml_safe(x::Symbol)=string(x)
toml_safe(x::Nothing)="nothing"
toml_safe(x)=x

"""Merge dense target components before ARPACK, including injected RBM calls."""
function target_merged(H)
    if H isa FuzzySphereCore.AffineAction
        all(A->A isa Matrix{Float64},H.terms) || error("Target solver accepts assembled components only")
        M=zeros(Float64,size(H))
        for (a,A) in zip(H.coefficients,H.terms);@. M=M+a*A;end
        norm(M-M')<2e-8 || error("Target Hamiltonian is not Hermitian")
        return Hermitian(M)
    end
    H isa Hermitian{Float64,Matrix{Float64}} || error("Unexpected physical eigensolver operator")
    H
end

function target_solve(H;nev=8,tol=1e-10,atol=2e-8,maxiter=1200,maxspace=160,
                      seed=nothing,rng=MersenneTwister(42),ncv=nothing,kwargs...)
    isempty(kwargs) || error("Unsupported target solver controls: $(keys(kwargs))")
    began=time();M=target_merged(H);merge_seconds=time()-began;n=size(M,1)
    1<=nev<=n || error("Invalid target state request")
    if n<=10 || nev>=n-1
        e=eigen(M);E=e.values[1:nev];V=e.vectors[:,1:nev]
        absolute=[norm(M*view(V,:,j)-E[j]*view(V,:,j)) for j in eachindex(E)]
        relative=absolute./max.(abs.(E),1.)
        maximum(absolute)<=atol && maximum(relative)<=tol || error("Dense target residual failure")
        return StateSet(E,V,relative;copy_vectors=false,info=(method=:dense_target_near_full,
            complete=nev==n,absolute_residuals=absolute,merge_seconds,orthogonality_error=norm(V'V-I)))
    end
    # maxspace controls the ARPACK subspace here; it is never a block-Ritz call.
    actual_ncv=min(n,max(nev+2,isnothing(ncv) ? max(maxspace,2nev+1) : ncv))
    s=Base.invokelatest(ReducedArpackSolver.lowest_arpack,M;nev,tol,atol,maxiter,ncv=actual_ncv,rng)
    StateSet(s.E,s.V,s.residuals;copy_vectors=false,info=merge(s.info,(;merge_seconds,seed_scope="deterministic ARPACK start; previous full block is not a warm start")))
end

function target_cached!(cache,theta;nev=8,tol=1e-10,atol=2e-8,kwargs...)
    old=get(cache.states,theta,nothing)
    if old!==nothing && length(old.E)>=nev && maximum(old.residuals[1:nev])<=tol &&
       maximum(old.info.absolute_residuals[1:nev])<=atol
        return old
    end
    s=target_solve(at(cache.family,theta);nev,tol,atol,kwargs...)
    cache.states[theta]=s;s
end

"""Window acceptance includes an independent larger ARPACK request, not residuals alone."""
function target_window(cache,theta,cutoff;initial=12,maxstates=160,tol=1e-10,atol=2e-8)
    n=size(first(cache.family.terms),1);k=min(initial,n,maxstates)
    while true
        s=target_cached!(cache,theta;nev=k,tol,atol,maxspace=max(80,3k+8))
        stop=searchsortedlast(s.E,cutoff)
        while 0<stop<length(s.E) && abs(s.E[stop+1]-s.E[stop])<5e-7;stop+=1;end
        if length(s.E)-stop>=2 || length(s.E)==n
            if length(s.E)<n
                checkk=min(n,maxstates,max(length(s.E)+4,ceil(Int,1.25length(s.E))))
                checkk>length(s.E) || error("No room for independent enlarged window validation")
                v=target_solve(at(cache.family,theta);nev=checkk,tol,atol,
                    maxspace=max(120,4checkk+8),rng=MersenneTwister(271828))
                checkedstop=searchsortedlast(v.E,cutoff)
                while 0<checkedstop<length(v.E) && abs(v.E[checkedstop+1]-v.E[checkedstop])<5e-7;checkedstop+=1;end
                checkedstop==stop || error("Independent target solve changed retained window count")
                isempty(s.E[1:stop]) || maximum(abs.(s.E[1:stop]-v.E[1:stop]))<2e-8 || error("Independent target window energies differ")
                overlap=stop==0 ? 1. : minimum(svdvals(s.V[:,1:stop]'*v.V[:,1:stop]))
                overlap>1-2e-6 || error("Independent target window subspace differs")
                s=v;cache.states[theta]=v
                evidence=(independent_solve=true,independent_minimum_principal_overlap=overlap,
                    independent_requested_states=checkk,independent_ncv=get(v.info,:ncv,n))
            else
                evidence=(independent_solve=false,full_target_spectrum=true)
            end
            info=merge(s.info,evidence,(window_cutoff=cutoff,window_closed=true,
                guard_states=length(s.E)-stop,solved_states=length(s.E),
                window_scope="same target irrep; guards and independent start/enlargement; not full all-C2 spectrum"))
            return take_states(s,1:stop;info)
        end
        k>=min(n,maxstates) && error("Physical target window lacks guards at $k states")
        k=min(n,maxstates,2k)
    end
end

"""Load geometry in its saved gauge. Full H/C2 are used only for witnesses/analysis."""
function target_context(targetdir,out,sector,N;physical=true)
    dir=joinpath(targetdir,sector);r=deserialize(joinpath(dir,"reduced.jls"))
    metadata=r.metadata
    metadata["independent_basis_constructed"] && metadata["Hamiltonian_constructed"] &&
        get(metadata,"component_validation_passed",false) || error("Incomplete target payload")
    metadata["sector"]==sector && metadata["C2"]==TARGET_C2[sector] || error("Wrong target representation")
    size(r.Hd)==size(r.Hp)==(size(r.W,2),size(r.W,2)) || error("Target component dimensions")
    N==10 && size(r.W,2)!=TARGET_RANK_N10[sector] && error("Target rank differs from integer character")
    c=deserialize(joinpath(dir,"source_coordinates.jls"))
    charge=sector=="vector" ? 1 : 0
    c.model=="dqcp" && c.N==N && c.two_L==2SECTOR_SPECS[sector].L &&
        c.q1==charge && c.q2==charge || error("Wrong target geometry")
    seed=deserialize(joinpath(out,"basis.jls"))
    lift=deserialize(joinpath(dir,"lift_payload.jls"))
    tower_sha256=lift.metadata["group_tower_sha256"]
    tower_sha256==file_sha(joinpath(out,"basis.jls")) || error("Target/run Tower mismatch")
    family=AffineFamily([r.Hd,r.Hp],theta->[1.,theta])
    # raw_restore preserves exact saved channel order, groups and finite U.
    p=raw_restore((model="dqcp",N=N),c,seed)
    if physical
        s=SO5DQCP.build_sector(N;two_L=c.two_L,q1=c.q1,q2=c.q2,tower=seed)
        # Detect regeneration-order drift before applying saved U or interpreting V.
        group_signature(groups)=[(g.key,g.cluster13_key,g.cluster24_key,g.dim13,g.dim24,g.placements) for g in groups]
        s.channels==c.channels && group_signature(s.groups)==group_signature(c.groups) || error("Saved/rebuilt physical coordinates differ")
        fullC=SO5DQCP.so5_casimir(s;parallel=true)
        oldfamily=SO5DQCP.affine_family(s;compact=true,isometry=c.U,parallel=true)
        p=(space=s,U=c.U,family=oldfamily,observables=(C2=IsometryAction(fullC,c.U),),L=c.two_L÷2)
    end
    (;dir,r,c,seed,lift,family,p,sector,N,
     identity=(schema=1,sector,N,rank=size(r.W,2),tower_sha256,
        reduced_sha256=file_sha(joinpath(dir,"reduced.jls")),
        coordinates_sha256=file_sha(joinpath(dir,"source_coordinates.jls")),
        lift_sha256=file_sha(joinpath(dir,"lift_payload.jls"))))
end

function target_to_physical(ctx,s,theta)
    n=ctx.c.dim;raw=zeros(n);back=similar(raw);fullimage=similar(raw)
    V=zeros(size(ctx.c.U,2),length(s.E));hr=Float64[];cr=Float64[];roundtrip=Float64[];norms=Float64[]
    H=SO5DQCP.hamiltonian(ctx.p.space,theta;parallel=true);C=ctx.p.observables.C2.operator
    expected=TARGET_C2[ctx.sector]
    for j in eachindex(s.E)
        raw_lift!(raw,ctx.p.space,ctx.lift.Q,ctx.lift.basis,ctx.r.W*view(s.V,:,j))
        mul!(view(V,:,j),adjoint(ctx.c.U),raw);mul!(back,ctx.c.U,view(V,:,j))
        push!(roundtrip,norm(back-raw));push!(norms,max(abs(norm(raw)-1),abs(norm(view(V,:,j))-1)))
        mul!(fullimage,H,raw);push!(hr,norm(fullimage-s.E[j]*raw))
        mul!(fullimage,C,raw);push!(cr,norm(fullimage-expected*raw))
    end
    maximum(hr;init=0.)<2e-7 && maximum(cr;init=0.)<2e-5 || error("Full physical H/C2 residual failure")
    maximum(roundtrip;init=0.)<2e-8 && maximum(norms;init=0.)<2e-8 || error("Physical gauge/isometry failure")
    norm(V'V-I)<2e-7 || error("Exported physical states lost orthogonality")
    info=merge(s.info,(absolute_residuals=hr,full_C2_residuals=cr,
        physical_roundtrip_residuals=roundtrip,physical_norm_errors=norms,target_C2=expected))
    relative=hr./max.(abs.(s.E),1.)
    StateSet(s.E,V,relative;copy_vectors=false,info)
end

function target_export(ctx,s,theta,out,name)
    p=target_to_physical(ctx,s,theta);info=p.info
    write_atomic_jls(joinpath(out,name*".jls"),(model="dqcp",N=ctx.N,theta,sector=ctx.sector,
        E=p.E,V=p.V,C2=fill(TARGET_C2[ctx.sector],length(p.E)),
        C2_residuals=info.full_C2_residuals,residuals=p.residuals,
        absolute_residuals=info.absolute_residuals,window_cutoff=get(info,:window_cutoff,NaN),
        guard_states=get(info,:guard_states,0),window_closed=get(info,:window_closed,false),
        solved_states=get(info,:solved_states,length(p.E)),target_info=info,target_identity=ctx.identity))
    p
end

function target_save_cache(ctx,cache,theta,out,stage)
    path=joinpath(out,"target_cache",stage*".jls")
    isfile(path) && error("Immutable stage cache already exists: $path")
    write_atomic_jls(path,(identity=ctx.identity,theta,states=cache.states[theta]));path
end

function target_resume!(cache,ctx,theta,out,stages)
    for stage in stages
        path=joinpath(out,"target_cache",stage*".jls")
        isfile(path) || continue
        p=deserialize(path);p.identity==ctx.identity && p.theta==theta || error("Target cache provenance mismatch")
        size(p.states.V,1)==size(ctx.r.W,2) || error("Target cache coordinate mismatch")
        cache.states[theta]=p.states;return stage
    end
    error("No required prior target cache: $(join(stages,','))")
end

function target_basis_stage(targetdir,out,N)
    mkpath(out);isfile(joinpath(out,"basis.jls")) && error("Fresh basis stage would overwrite a run")
    tower=joinpath(targetdir,"basis.jls");isfile(tower) || error("Shared target tower missing")
    # Copy bytes rather than reserialize, preserving the construction-gauge hash.
    cp(tower,joinpath(out,"basis.jls"))
    for sector in ("scalar","stress","descendant","vector")
        dir=joinpath(targetdir,sector);report=TOML.parsefile(joinpath(dir,"report.toml"))
        report["complete_target_basis"] && report["component_validation_passed"] || error("Incomplete target sector")
        report["group_tower_sha256"]==file_sha(tower) || error("Four-target shared Tower mismatch")
        cp(joinpath(dir,"source_coordinates.jls"),joinpath(out,sector*"_coordinates.jls"))
    end
    write_atomic_text(joinpath(out,"telemetry","basis","COMPLETE"),string(now()))
end

function target_sector_stage(targetdir,out,N,sector,phase,theta;history=nothing,margin=.1)
    began=time()
    ctx=target_context(targetdir,out,sector,N);cache=SpectrumCache(ctx.family)
    preparation_seconds=time()-began
    stage=sector*"_"*string(phase);source="none"
    telemetry=joinpath(out,"telemetry",stage);mkpath(telemetry)
    if phase==:initial
        budget=min(initial_budget(N,sector),size(ctx.r.W,2))
        s=target_cached!(cache,theta;nev=budget);p=target_export(ctx,s,theta,out,stage)
        if sector=="scalar"
            length(p.E)>=2 || error("Scalar anchors unavailable")
            write_atomic_jls(joinpath(out,"anchors","scalar.jls"),(model="dqcp",N,sector,
                E0=p.E[1],E_singlet=p.E[2],n_scalars=length(p.E)))
        elseif sector=="stress"
            write_atomic_jls(joinpath(out,"anchors","stress.jls"),(model="dqcp",N,sector,E_stress=p.E[1]))
        end
    elseif phase==:prefetch
        source=target_resume!(cache,ctx,theta,out,[sector*"_initial"])
        s=target_cached!(cache,theta;nev=min(24,size(ctx.r.W,2)))
        target_export(ctx,s,theta,out,stage)
    elseif phase==:predicted
        source=target_resume!(cache,ctx,theta,out,[sector*"_prefetch",sector*"_initial"])
        history===nothing && error("Prediction history required")
        runs=sort(filter(x->x["N"]<N,get(TOML.parsefile(history),"runs",[]));by=x->x["N"])
        anchor=deserialize(joinpath(out,"anchors","scalar.jls"))
        if isempty(runs)
            s=target_cached!(cache,theta;nev=min(initial_budget(N,sector),size(ctx.r.W,2)))
        else
            recent=runs[max(1,length(runs)-1):end];estimate=last(runs)["alpha"]
            uppergap=maximum(3/x["alpha"] for x in recent)*(1+margin)
            delta=sector=="scalar" ? 5. : sector=="descendant" ? max(5.5,estimate*(anchor.E_singlet-anchor.E0)+3.5)+1 : 4.5
            s=target_window(cache,theta,anchor.E0+delta*uppergap/3)
        end
        target_export(ctx,s,theta,out,stage)
    elseif phase==:window
        source=target_resume!(cache,ctx,theta,out,[sector*"_predicted"])
        a=deserialize(joinpath(out,"anchors","scalar.jls"));t=deserialize(joinpath(out,"anchors","stress.jls"))
        alpha=3/(t.E_stress-a.E0);delta_s=alpha*(a.E_singlet-a.E0);delta_target=max(5.5,delta_s+3.5)
        cut=a.E0+(sector=="descendant" ? delta_target : 4.5)/alpha
        s=target_window(cache,theta,cut);target_export(ctx,s,theta,out,sector)
        if sector in ("scalar","descendant")
            extra=sector=="scalar" ? 5. : delta_target+1
            expanded=target_window(cache,theta,a.E0+extra/alpha)
            target_export(ctx,expanded,theta,out,sector*"_expanded")
        end
        write_atomic_text(joinpath(out,"telemetry",sector,"COMPLETE"),string(now()))
    else
        error("Unknown target phase $phase")
    end
    target_save_cache(ctx,cache,theta,out,stage)
    open(joinpath(telemetry,"stage_summary.toml"),"w") do io
        TOML.print(io,toml_safe((;stage,source_cache=source,seconds=time()-began,preparation_seconds,
            target_rank=size(ctx.r.W,2),target_C2=TARGET_C2[sector],
            solved_states=length(cache.states[theta].E),solver=cache.states[theta].info,
            maxrss_bytes=Sys.maxrss(),scope="selected SO5 target only")))
    end
    write_atomic_text(joinpath(telemetry,"COMPLETE"),string(now()))
end

function target_analysis(targetdir,out,N,theta)
    began=time();ctx=target_context(targetdir,out,"scalar",N)
    function runner(training,holdouts)
        n=size(ctx.r.W,2);nev=min(3,n-1);snapshots=min(6,n)
        r=exercise_reuse(ctx.family,training,holdouts;nev,snapshot_nev=snapshots,
            tol=1e-10,atol=2e-8,maxiter=1200,maxspace=160,
            solve_exact=target_solve,solve_cached! = target_cached!)
        converted=[target_to_physical(ctx,s,t) for (s,t) in zip(r.exact_states,holdouts)]
        r.measurement["physics_scope"]="C2=0 target scalar only; ARPACK training/independent holdouts; physical lifts validated; original other-C2 diagnostics omitted"
        r.measurement["physical_holdout_H_residuals"]=[s.info.absolute_residuals for s in converted]
        r.measurement["physical_holdout_C2_residuals"]=[s.info.full_C2_residuals for s in converted]
        (exact_states=converted,measurement=r.measurement)
    end
    run_analysis("dqcp",N,out,theta,ctx.p,ctx.seed;preparation_seconds=time()-began,reuse_runner=runner,
        analysis_scope="Complete requested K/OPE analysis on selected SO5 singlet/scalar/descendant/stress and C2=2 vector windows. Other original C2 irreps omitted. Physical eigenproblems use assembled target matrices and ARPACK (explicit tiny/full-target dense fallback). Finite-N microscopic ratio, not continuum extrapolation; guards are numerical evidence.")
end

function target_main(args)
    length(args)>=5 || error("Usage: pipeline.jl TARGET_DIR OUTPUT N STAGE COUPLING [HISTORY]")
    targetdir,out=abspath.(args[1:2]);N=parse(Int,args[3]);stage=args[4];theta=parse(Float64,args[5])
    N==10 && theta!=-0.9437 && error("N10 coupling must be -0.9437")
    BLAS.set_num_threads(parse(Int,get(ENV,"TARGET_SOLVE_BLAS_THREADS","1")))
    if stage=="basis";target_basis_stage(targetdir,out,N)
    elseif stage=="analysis";target_analysis(targetdir,out,N,theta)
    else
        sector,phase=rsplit(stage,'_';limit=2)
        target_sector_stage(targetdir,out,N,sector,Symbol(phase),theta;history=length(args)>=6 ? args[6] : nothing)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    try;target_main(ARGS)
    catch err
        length(ARGS)>=4 && write_atomic_text(joinpath(ARGS[2],ARGS[4]*".FAILED"),sprint(showerror,err))
        rethrow()
    end
end
