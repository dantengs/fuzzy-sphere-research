# DQCP four-sector execution, one exclusive node per sector.
# A shared frozen Tower and saved isometries fix the cross-process basis gauge.
# Split DAG jobs release nodes after initial spectra; windows resume saved states.
# Usage: julia dqcp_sector_pipeline.jl N SECTOR OUTPUT V0
using FuzzySphereCore, LinearAlgebra, SparseArrays, Random, TOML, Serialization, Dates
# Pulls in cached_window, model_preparation, scalar_projection, n8_reuse, raw_helpers.
include(joinpath(@__DIR__, "n8_pipeline.jl"))
include(joinpath(@__DIR__, "raw_coordinates.jl"))

const SECTOR_SPECS=Dict("scalar"=>(L=0,vector=false),"descendant"=>(L=1,vector=false),
    "stress"=>(L=2,vector=false),"vector"=>(L=0,vector=true))
# Anchor handoff: scalar/stress assembly dominates the critical path; 12 h is generous.
const ANCHOR_WAIT_SECONDS=12*3600

const SAVE_METRICS=Dict{String,Any}()
const INITIAL_BUDGET=TOML.parsefile(joinpath(@__DIR__,"dqcp_initial_budget.toml"))
initial_budget(N,sector)=get(get(INITIAL_BUDGET,"n"*string(N),Dict()),sector,12)
function write_atomic_jls(path,value)
    started=time_ns()
    mkpath(dirname(path))
    tmp=path*".tmp-"*string(time_ns())*"-"*string(rand(UInt32))
    open(io->serialize(io,value),tmp,"w")
    mv(tmp,path;force=true)
    SAVE_METRICS[basename(path)]=Dict("seconds"=>(time_ns()-started)*1e-9,"bytes"=>filesize(path))
end

function write_atomic_text(path,text)
    mkpath(dirname(path))
    tmp=path*".tmp-"*string(time_ns())*"-"*string(rand(UInt32))
    open(io->print(io,text),tmp,"w")
    mv(tmp,path;force=true)
end

function wait_jls(path;timeout=ANCHOR_WAIT_SECONDS,poll=60)
    t0=time();announced=0
    while !isfile(path)
        elapsed=time()-t0
        elapsed>timeout && error("timed out after $(elapsed)s waiting for anchor $path")
        if elapsed-announced>=600
            announced=elapsed
            println((stage="anchor_wait",path,elapsed_seconds=round(elapsed,digits=1)));flush(stdout)
        end
        sleep(poll)
    end
    deserialize(path)
end

"""Sector job: prepare -> initial 12-state ED -> anchor handoff -> window ED
(-> expanded window for scalar/descendant). Mirrors run_pipeline exactly."""
function run_sector(model,N,sector,output,theta;inline_analysis=true,create_basis=true,phase=:full)
    stagekey=phase==:full ? sector : sector*"_"*string(phase)
    mkpath(output);mkpath(joinpath(output,"telemetry",stagekey));BLAS.set_num_threads(1)
    timings=Dict{String,Float64}();tstart=time()
    function measured(f,label)
        println((stage=label,event="start"));flush(stdout)
        t=time();local measured_value=f();timings[label]=time()-t
        println((stage=label,event="done",seconds=timings[label]));flush(stdout);measured_value
    end
    config=(;model,N)
    basispath=joinpath(output,"basis.jls")
    if sector=="scalar" && create_basis
        write_atomic_jls(basispath,raw_basis(config))
    end
    seed=wait_jls(basispath;poll=2)
    p=measured(()->phase in (:window,:prefetch) ? restore_sector(N,sector,output,seed) : raw_prepare(config,sector,seed),"prepare_"*sector)
    if !(phase in (:window,:prefetch))
        write_atomic_jls(joinpath(output,sector*"_coordinates.jls"),raw_coordinates(p,model))
    end
    fullH=SO5DQCP.hamiltonian(p.space,theta;parallel=true)
    fullC=p.observables.C2.operator
    residuals=Dict{String,Any}()
    dim=size(first(p.family.terms),1)
    println((stage="prepare_"*sector,event="dimension",dim));flush(stdout)
    cache=SpectrumCache(p.family)
    function saved(s;filename=sector)
        labels=labelled(s,p.observables.C2,at(p.family,theta))
        hr=Float64[];cr=Float64[]
        for j in eachindex(labels.E)
            x=apply(p.U,view(labels.V,:,j))
            push!(hr,norm(apply(fullH,x)-labels.E[j]*x))
            push!(cr,norm(apply(fullC,x)-labels.C2[j]*x))
        end
        residuals[filename]=Dict("maximum_full_H_residual"=>maximum(hr;init=0.),
            "maximum_full_C2_residual"=>maximum(cr;init=0.),"full_H_residuals"=>hr,"full_C2_residuals"=>cr)
        open(joinpath(output,"telemetry",stagekey,"full_residuals.toml"),"w") do io
            TOML.print(io,residuals;sorted=true)
        end
        maximum(hr;init=0.)<2e-7 || error("full H residual failed: $filename")
        maximum(cr;init=0.)<2e-5 || error("full C2 residual failed: $filename")
        write_atomic_jls(joinpath(output,filename*".jls"),
            (model=model,N=N,theta=theta,sector=sector,E=labels.E,V=labels.V,
             C2=labels.C2,C2_residuals=labels.C2_residuals,residuals=labels.residuals,
             absolute_residuals=labels.info.absolute_residuals,
             window_cutoff=get(labels.info,:window_cutoff,NaN),guard_states=get(labels.info,:guard_states,0)))
        labels
    end
    if phase in (:window,:prefetch)
        forecastpath=joinpath(output,sector*"_prefetch_cache.jls")
        cachepath=phase==:window && isfile(forecastpath) ? forecastpath : joinpath(output,sector*"_initial_cache.jls")
        cache.states[theta]=deserialize(cachepath)
        println((stage="resume_initial_cache",sector,states=length(cache.states[theta].E)));flush(stdout)
        if phase==:prefetch
            budget=min(initial_budget(N,sector),dim)
            measured("prefetch_"*sector) do
                saved(cached_lowest!(cache,theta;nev=budget,tol=1e-8,atol=1e-7,
                    maxiter=1200,maxspace=max(160,8budget+32));filename=sector*"_prefetch")
            end
            write_atomic_jls(forecastpath,cache.states[theta])
            timings["total_wall_seconds"]=time()-tstart
            open(io->TOML.print(io,Dict("timings"=>timings,"budget"=>budget,"saves"=>copy(SAVE_METRICS));sorted=true),
                joinpath(output,"telemetry",stagekey,"stage_summary.toml"),"w")
            write_atomic_text(joinpath(output,"telemetry",stagekey,"COMPLETE"),string(Dates.now())*"\n")
            return
        end
    else
    initial=measured("initial_"*sector) do
        k=min(phase==:initial ? initial_budget(N,sector) : 12,dim)
        saved(cached_lowest!(cache,theta;nev=k,tol=1e-8,atol=1e-7,
            maxiter=1200,maxspace=max(160,8k+32));filename=sector*"_initial")
    end
    adir=joinpath(output,"anchors")
    if sector=="scalar"
        sc=channel(initial,0)
        length(sc)>=2 || error("initial anchor window needs expansion")
        write_atomic_jls(joinpath(adir,"scalar.jls"),(;model,N,sector,
            E0=initial.E[first(sc)],E_singlet=initial.E[sc[2]],n_scalars=length(sc)))
        println((stage="anchor",sector,event="written"));flush(stdout)
    elseif sector=="stress"
        tc=channel(initial,0)
        !isempty(tc) || error("initial stress anchor missing")
        write_atomic_jls(joinpath(adir,"stress.jls"),(;model,N,sector,
            E_stress=initial.E[first(tc)]))
        println((stage="anchor",sector,event="written"));flush(stdout)
    end
    initial=nothing
    if phase==:initial
        write_atomic_jls(joinpath(output,sector*"_initial_cache.jls"),cache.states[theta])
        timings["total_wall_seconds"]=time()-tstart
        open(io->TOML.print(io,Dict("timings"=>timings,"saves"=>copy(SAVE_METRICS));sorted=true),
            joinpath(output,"telemetry",stagekey,"stage_summary.toml"),"w")
        write_atomic_text(joinpath(output,"telemetry",stagekey,"COMPLETE"),string(Dates.now())*"\n")
        println((stage="initial_complete",sector));flush(stdout)
        return
    end
    end
    adir=joinpath(output,"anchors")
    # Every cutoff needs E0 (scalar) and alpha (stress); wait for both fragments.
    anch_s=phase==:window ? deserialize(joinpath(adir,"scalar.jls")) : wait_jls(joinpath(adir,"scalar.jls"))
    anch_t=phase==:window ? deserialize(joinpath(adir,"stress.jls")) : wait_jls(joinpath(adir,"stress.jls"))
    anch_s.n_scalars>=2 || error("initial anchor window needs expansion")
    E0=anch_s.E0;alpha=3/(anch_t.E_stress-E0);deltaS=alpha*(anch_s.E_singlet-E0)
    delta_target=max(5.5,deltaS+3.5)
    println((stage="anchors",E0,alpha,delta_s=deltaS,delta_target));flush(stdout)
    # Drop assembly garbage before the Krylov windows grow; no live object is collected.
    GC.gc()
    cut=E0+(sector=="descendant" ? delta_target : 4.5)/alpha
    window=measured("window_"*sector) do
        w=saved(cached_window(cache,theta,cut;borrow_vectors=true))
        maximum(w.C2_residuals;init=0)<2e-5 || error("$sector window has unresolved Casimir multiplicity")
        maximum(w.info.absolute_residuals;init=0)<2e-7 || error("$sector labelled H residual failed")
        w
    end
    if sector=="descendant"
        measured("expanded_target_window") do
            saved(cached_window(cache,theta,E0+(delta_target+1)/alpha;borrow_vectors=true);filename="descendant_expanded")
        end
    elseif sector=="scalar"
        measured("expanded_source_window") do
            saved(cached_window(cache,theta,E0+5.0/alpha;borrow_vectors=true);filename="scalar_expanded")
        end
    end
    GC.gc()
    timings["total_wall_seconds"]=time()-tstart
    open(io->TOML.print(io,Dict{String,Any}("model"=>model,"N"=>N,"sector"=>sector,
        "dimension"=>dim,"vacuum_energy"=>E0,"alpha"=>alpha,"delta_s"=>deltaS,
        "delta_target"=>delta_target,"window_cutoff"=>cut,
        "window_states"=>length(window.E),"julia_threads"=>Threads.nthreads(),
        "timings"=>timings,"saves"=>copy(SAVE_METRICS));sorted=true),
        joinpath(output,"telemetry",stagekey,"stage_summary.toml"),"w")
    mkpath(joinpath(output,"telemetry",sector))
    write_atomic_text(joinpath(output,"telemetry",sector,"COMPLETE"),string(Dates.now())*"\n")
    if phase==:window
        write_atomic_text(joinpath(output,"telemetry",stagekey,"COMPLETE"),string(Dates.now())*"\n")
    end
    println((stage="sector_complete",model,N,sector));flush(stdout)
    if sector=="scalar" && inline_analysis
        cache=nothing;window=nothing;fullH=nothing;fullC=nothing;GC.gc()
        for name in ("descendant","stress","vector")
            marker=joinpath(output,"telemetry",name,"COMPLETE")
            waiting=time()
            while !isfile(marker)
                failures=filter(n->endswith(n,".FAILED"),readdir(output))
                isempty(failures) || error("sector failed: $(join(failures, ", "))")
                time()-waiting<ANCHOR_WAIT_SECONDS || error("sector completion timed out: $name")
                sleep(10)
            end
        end
        run_analysis(model,N,output,theta,p,seed)
    end
end

"""Rebuild the labelled-state tuple shape used inside run_pipeline."""
function load_states(output,filename)
    d=deserialize(joinpath(output,filename*".jls"))
    info=(absolute_residuals=d.absolute_residuals,
        window_cutoff=get(d,:window_cutoff,NaN),guard_states=get(d,:guard_states,0),
        window_closed=get(d,:window_closed,false),solved_states=get(d,:solved_states,length(d.E)))
    (;E=d.E,V=d.V,C2=d.C2,C2_residuals=d.C2_residuals,residuals=d.residuals,info)
end

"""Analysis job: replays the cross-sector tail of run_pipeline verbatim on the
states saved by the four sector jobs. Needs scalar/descendant/vector operators
(checkpoint reload); stress enters only through its saved labelled states."""
function run_analysis(model,N,output,theta,scalar,seed;preparation_seconds=0.0,
                      reuse_runner=nothing,analysis_scope=nothing)
    mkpath(output);BLAS.set_num_threads(1)
    for sector in ("scalar","descendant","stress","vector")
        isfile(joinpath(output,"telemetry",sector,"COMPLETE")) ||
            error("sector $sector has not completed (missing telemetry COMPLETE marker)")
    end
    timings=Dict{String,Float64}("scalar_rebuild"=>preparation_seconds);start=time()-preparation_seconds
    function measured(f,label)
        println((stage=label,event="start"));flush(stdout)
        t=time();local measured_value=f();timings[label]=time()-t
        println((stage=label,event="done",seconds=timings[label]));flush(stdout);measured_value
    end
    config=(;model,N)
    spaces=Dict{String,Any}("scalar"=>scalar)
    for name in ("descendant","vector")
        coordinates=deserialize(joinpath(output,name*"_coordinates.jls"))
        spaces[name]=raw_restore(config,coordinates,seed)
    end
    states=Dict(k=>load_states(output,k) for k in ("scalar","descendant","stress","vector"))
    expanded=load_states(output,"descendant_expanded")
    expanded_source=load_states(output,"scalar_expanded")
    ss=states["scalar"];st=states["stress"]
    sc=channel(ss,0);tc=channel(st,0)
    length(sc)>=2 && !isempty(tc) || error("initial anchor window needs expansion")
    E0=ss.E[first(sc)];alpha=3/(st.E[first(tc)]-E0)
    deltaS=alpha*(ss.E[sc[2]]-E0)
    delta_target=max(5.5,deltaS+3.5)
    candidates=measured(()->physical_candidates(model,spaces["scalar"],spaces["descendant"]),"generator")
    result=measured(()->scalar_projection(candidates,states["scalar"],states["descendant"],states["stress"],theta,model),"K_projection")
    phi=channel(states["vector"],2);isempty(phi) && error("vector primary not found")
    O=measured(()->vector_insertion(model,spaces["scalar"],spaces["vector"]),"vector_insertion")
    v=states["vector"].V[:,first(phi)];s=states["scalar"]
    ope(a,b)=abs((v'*apply(O,b))/(v'*apply(O,a)))
    original=ope(s.V[:,result.vacuum],s.V[:,result.singlet])
    function matched_projection(r)
        Q=r.raw.lifted
        fv=abs2.(Q'*s.V[:,result.vacuum]);fs=abs2.(Q'*s.V[:,result.singlet])
        iv=argmax(fv);fs[iv]=0;is=argmax(fs)
        fv[iv]>0.5 && fs[is]>0.5 || error("K projection does not retain identified vacuum and S")
        (vacuum=iv,singlet=is,vacuum_fidelity=fv[iv],singlet_fidelity=fs[is])
    end
    matched=matched_projection(result)
    projected=ope(result.raw.lifted[:,matched.vacuum],result.raw.lifted[:,matched.singlet])

    checked=scalar_projection(candidates,s,expanded,states["stress"],theta,model;raw_scale=result.raw_scale)
    matched_expanded=matched_projection(checked)
    checked_ope=ope(checked.raw.lifted[:,matched_expanded.vacuum],checked.raw.lifted[:,matched_expanded.singlet])

    source_checked=scalar_projection(candidates,expanded_source,expanded,states["stress"],theta,model;raw_scale=result.raw_scale)
    source_match=matched_projection(source_checked)
    source_checked_ope=ope(source_checked.raw.lifted[:,source_match.vacuum],source_checked.raw.lifted[:,source_match.singlet])

    training,holdouts=model=="o5" ?
        ([(U1=theta.U1+u,h1=theta.h1+h) for (u,h) in
            vcat([(u,h) for u in (-.003,0.,.003) for h in (-.003,0.,.003)],[(.0018,0.),(0.,.0018)])],
         [(U1=theta.U1+u,h1=theta.h1+h) for (u,h) in
            ((.001,-.001),(-.001,.001),(.0014,-.0008),(-.0013,.0006),(.0007,.0011),(-.0017,-.0012))]) :
        (theta.+[-.004,0.,.004],theta.+[-.0015,.0015])
    reuse=measured("cache_RBM_holdouts") do
        r=isnothing(reuse_runner) ?
            exercise_reuse(spaces["scalar"].family,training,holdouts;nev=3,
                snapshot_nev=6,tol=1e-8,atol=1e-7,maxiter=1200,maxspace=160) :
            reuse_runner(training,holdouts)
        (;exact_states=r.exact_states,measurement=r.measurement)
    end
    # Track matched Casimir channels, excluding incomplete energy-boundary clusters.
    tracked=Dict{String,Any}()
    if length(reuse.exact_states)>=2
        a=labelled(reuse.exact_states[1],spaces["scalar"].observables.C2,at(spaces["scalar"].family,holdouts[1]))
        b=labelled(reuse.exact_states[2],spaces["scalar"].observables.C2,at(spaces["scalar"].family,holdouts[2]))
        for c in intersect(round.(Int,a.C2),round.(Int,b.C2))
            ia=channel(a,c);ib=channel(b,c);n=min(length(ia),length(ib),3)
            n>0 || continue
            # Only pair equal-size energy clusters within the same Casimir channel.
            groups(x,ids)=begin
                out=Vector{Int}[]
                for i in ids
                    if isempty(out) || abs(x.E[i]-x.E[first(last(out))])>5e-7
                        push!(out,[i])
                    else
                        push!(last(out),i)
                    end
                end
                filter(g->maximum(g)<length(x.E),out)
            end
            ga=groups(a,ia);gb=groups(b,ib)
            pairs=[(x,y) for (x,y) in zip(ga,gb) if length(x)==length(y)]
            isempty(pairs) && continue
            ar=StateSet(a.E,a.V,a.residuals;info=a.info,copy_vectors=false)
            br=StateSet(b.E,b.V,b.residuals;info=b.info,copy_vectors=false)
            alignment=track_subspaces(ar,br,pairs)
            tracked[string(c)]=Dict("principal_overlaps"=>alignment.overlaps,
                "reference_clusters"=>first.(pairs),"current_clusters"=>last.(pairs),
                "energy_matrix_offdiagonal_norm"=>norm(alignment.energy_matrix-Diagonal(diag(alignment.energy_matrix))))
        end
    end
    summary=Dict{String,Any}("model"=>model,"N"=>N,"theta"=>string(theta),
        "created"=>string(now()),"julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),"timings"=>timings,"total_wall_seconds"=>time()-start,
        "dimensions"=>Dict(k=>size(v.V,1) for (k,v) in states),
        "states"=>Dict(k=>Dict("energies"=>v.E,"C2"=>v.C2,"C2_residuals"=>v.C2_residuals,
             "absolute_residuals"=>v.info.absolute_residuals) for (k,v) in states),
        "vacuum_energy"=>E0,"alpha"=>alpha,"delta_s"=>result.delta_s,
        "energy_scale_convention"=>"alpha=3/(lowest L=2 C2=0 energy-E0); Delta_T=3 is imposed by calibration.",
        "ope_convention"=>"Absolute microscopic ratio abs(<phi|O|S>/<phi|O|vac>); no signed or continuum CFT OPE claim.",
        "source_delta_cut"=>4.5,"target_delta_cut"=>delta_target,"expanded_target_delta_cut"=>delta_target+1,
        "fit_accepted"=>result.fit_accepted,"fit_coefficients"=>result.fit_coefficients,
        "fit_residual"=>result.fit_residual,"fit_rank"=>result.fit_rank,
        "fit_condition"=>result.fit_condition,"algebraic_fit_valid"=>result.algebraic_fit_valid,
        "independent_vacuum_rows"=>result.independent_vacuum_rows,
        "raw_unused_vacuum_leakage"=>result.raw_unused_vacuum_leakage,
        "fitted_unused_vacuum_leakage"=>result.fitted_unused_vacuum_leakage,
        "fitted_calibration"=>result.fitted_calibration,
        "projection_vacuum_fidelity"=>matched.vacuum_fidelity,
        "projection_singlet_fidelity"=>matched.singlet_fidelity,"K2_threshold"=>0.25,
        "raw_calibration"=>result.raw_calibration,"raw_K2_eigenvalues"=>result.raw.projection.k2_eigenvalues,
        "raw_projected_gaps"=>result.raw.projection.states.E,
        "projection_H_residuals"=>result.raw.projection.states.info.absolute_residuals,
        "K2_target_window_difference"=>norm(result.raw.K2-checked.raw.K2),
        "ope_original"=>original,"ope_raw_projected"=>projected,"ope_expanded_target"=>checked_ope,
        "expanded_source_delta_cut"=>5.0,"ope_expanded_source"=>source_checked_ope,
        "source_window_ope_difference"=>abs(source_checked_ope-projected),
        "source_window_singlet_fidelity"=>source_match.singlet_fidelity,
        "expanded_source_states"=>length(expanded_source.E),"expanded_target_states"=>length(expanded.E),
        "window_comparison"=>"Raw calibration magnitude held fixed. Target extension above all source energies is inert by strict lowering; source extension probes projected-state stability.",
        "RBM"=>reuse.measurement,"matched_C2_principal_overlaps"=>tracked,
        "scope"=>"Native exact-L low-energy pipeline; finite-N microscopic-normalized OPE, not continuum extrapolation. Window guards are numerical evidence, not full Hilbert-spectrum certification. Single-run timings.")
    isnothing(analysis_scope) || (summary["scope"]=analysis_scope)
    if result.improved!==nothing
        imatch=matched_projection((raw=result.improved,))
        summary["improved"]=Dict("K2_eigenvalues"=>result.improved.projection.k2_eigenvalues,
            "projected_gaps"=>result.improved.projection.states.E,
            "projection_H_residuals"=>result.improved.projection.states.info.absolute_residuals,
            "vacuum_fidelity"=>imatch.vacuum_fidelity,"singlet_fidelity"=>imatch.singlet_fidelity,
            "ope"=>ope(result.improved.lifted[:,imatch.vacuum],result.improved.lifted[:,imatch.singlet]))
    end
    open(io->TOML.print(io,summary;sorted=true),joinpath(output,"summary.toml"),"w")
    open(joinpath(output,"projection.jls"),"w") do io
        serialize(io,(raw_K=result.raw.K,raw_K2=Matrix(result.raw.K2),
            raw_projected_vectors=result.raw.lifted,projected_gaps=result.raw.projection.states.E,
            expanded_K2=Matrix(checked.raw.K2),source_expanded_K2=Matrix(source_checked.raw.K2),
            improved_K2=result.improved===nothing ? nothing : Matrix(result.improved.K2),
            improved_projected_vectors=result.improved===nothing ? nothing : result.improved.lifted))
    end
    write_atomic_text(joinpath(output,"ANALYSIS_COMPLETE"),string(Dates.now())*"\n")
    println((stage="complete",model,N,output));summary
end

# A dependency-scheduled analysis rebuilds scalar operators after all sector jobs
# release their nodes. Reuse the saved isometry exactly; no repeat orbit gauge choice.
function restore_sector(N,sector,output,seed)
    c=deserialize(joinpath(output,sector*"_coordinates.jls"))
    s=SO5DQCP.build_sector(N;two_L=c.two_L,q1=c.q1,q2=c.q2,tower=seed)
    U=c.U
    family=SO5DQCP.affine_family(s;compact=true,isometry=U,parallel=true)
    C2=IsometryAction(SO5DQCP.so5_casimir(s;parallel=true),U)
    (space=s,U=U,family=family,observables=(C2=C2,),L=c.two_L÷2)
end

function standalone_analysis(model,N,output,theta)
    started=time()
    seed=deserialize(joinpath(output,"basis.jls"))
    scalar=restore_sector(N,"scalar",output,seed)
    preparation_seconds=time()-started
    println((stage="analysis_scalar_rebuild",seconds=preparation_seconds));flush(stdout)
    run_analysis(model,N,output,theta,scalar,seed;preparation_seconds)
end

if abspath(PROGRAM_FILE)==@__FILE__
    N=parse(Int,ARGS[1]);sector=ARGS[2];output=abspath(ARGS[3]);theta=parse(Float64,ARGS[4])
    try
        if sector=="basis"
            write_atomic_jls(joinpath(output,"basis.jls"),raw_basis((model="dqcp",N=N)))
        elseif sector=="analysis"
            standalone_analysis("dqcp",N,output,theta)
        elseif endswith(sector,"_initial") || endswith(sector,"_window") || endswith(sector,"_prefetch")
            name,phase=rsplit(sector,'_';limit=2)
            run_sector("dqcp",N,name,output,theta;inline_analysis=false,create_basis=false,phase=Symbol(phase))
        else
            dag=get(ENV,"DQCP_SECTOR_DAG","0")=="1"
            run_sector("dqcp",N,sector,output,theta;inline_analysis=!dag,create_basis=!dag)
        end
    catch err
        write_atomic_text(joinpath(output,sector*".FAILED"),sprint(showerror,err))
        rethrow()
    end
end
