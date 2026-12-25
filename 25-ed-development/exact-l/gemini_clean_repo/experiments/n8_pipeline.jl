using FuzzySphereCore, LinearAlgebra, SparseArrays, Random, TOML, Serialization, Dates
import O5Vector, SO5DQCP
include("n8_reuse.jl")

include("raw_helpers.jl")

"""Grow this sector through the cutoff, retaining cached guard eigenpairs."""
function cached_window(cache,theta,cutoff;initial=12,maxstates=160,tol=1e-8,atol=1e-7)
    n=size(first(cache.family.terms),1); k=min(initial,n,maxstates)
    while true
        s=cached_lowest!(cache,theta;nev=k,tol,atol,maxiter=1200,maxspace=max(128,8k+32))
        stop=searchsortedlast(s.E,cutoff)
        while 0<stop<length(s.E) && abs(s.E[stop+1]-s.E[stop])<5e-7
            stop+=1
        end
        if length(s.E)-stop>=2 || length(s.E)==n
            return take_states(s,1:stop;info=merge(s.info,(window_cutoff=cutoff,
                window_closed=true,guard_states=length(s.E)-stop,solved_states=length(s.E))))
        end
        k>=min(n,maxstates) && error("requested physical window lacks guards at $k states")
        k=min(n,maxstates,2k)
    end
end

"""O5 may resume native H/C² from OUTPUT/operators within the same code checkout.
Only sparse matrices and sector metadata are saved; fresh shared context/bases
are rebuilt. Remove that run's operators directory after changing model code.
"""
function model_preparation(model,N;parallel=true,operator_cache=nothing,compressed=false,
                           hw_route=:auto,dense_hw_limit=4096)
    if model=="o5"
        context=O5Vector.ExactLContext(N)
        hw_report=Dict{String,Any}()
        isnothing(operator_cache) || mkpath(operator_cache)
        function prepare_o5(L;vector=false)
            q1=vector ? 1 : 0; q2=0; parity=vector ? 1 : 0; M=0
            metadata=(;N,L,M,q1,q2,parity)
            path=isnothing(operator_cache) ? nothing :
                joinpath(operator_cache,"o5_L$(L)_q1$(q1)_q2$(q2)_p$(parity).jls")
            p=if !isnothing(path) && isfile(path)
                stored=deserialize(path)
                stored.metadata==metadata || error("O5 operator checkpoint sector mismatch: $path")
                space=O5Vector.build_exact_l_space(N;L,M,q1,q2,parity,context)
                n=length(space)
                length(stored.H_terms)==3 && all(A->size(A)==(n,n),stored.H_terms) &&
                    size(stored.C2)==(n,n) || error("O5 operator checkpoint dimension mismatch: $path")
                family=AffineFamily(stored.H_terms,theta->[1.,-theta.U1,theta.h1])
                L2=spdiagm(0=>fill(Float64(L*(L+1)),n))
                println((stage="operator_checkpoint",event="loaded",path));flush(stdout)
                (;space,family,observables=(;L2,C2=stored.C2),terms=context.terms,context)
            else
                prepared=O5Vector.prepare_exact_l(N;L,M,q1,q2,parity,context)
                if !isnothing(path)
                    # Save before row-parallel wrapping; no context or angular caches.
                    serialize(path,(;metadata,H_terms=prepared.family.terms,C2=prepared.observables.C2))
                    println((stage="operator_checkpoint",event="saved",path));flush(stdout)
                end
                prepared
            end
            if compressed
                # Phase 1c-b: identical sector, identical analysis, but the
                # sector basis is the flavour-HW isometry of the full exact-L
                # space. Mirrors prepare_flavour_hw while reusing the sector
                # (and its operator checkpoint) instead of reassembling it.
                casimir=vector ? 2.0 : 0.0
                n=length(p.space)
                # Dense C2 diagonalisation is only affordable for small
                # sectors; production N>=8 uses the iterative Chebyshev
                # extraction of experiments/compressed_sector.jl.
                route=hw_route==:auto ? (n<=dense_hw_limit ? :dense : :iter) : hw_route
                route in (:dense,:iter) || error("hw_route must be :auto, :dense or :iter")
                hw=route==:dense ?
                    O5Vector.flavour_hw_isometry(p.space;casimir,C2=p.observables.C2) :
                    O5Vector.flavour_hw_isometry_iter(p.space;casimir,C2=p.observables.C2,
                                                      tol=1e-13)
                W=hw.W
                terms=[begin Ac=W'*(A*W); isreal(Ac) ? real.(Ac) : Ac end
                       for A in p.family.terms]
                family=AffineFamily(terms,p.family.coefficients)
                observables=(;L2=W'*(p.observables.L2*W),C2=W'*(p.observables.C2*W))
                hw_report[string((L,vector))]=Dict{String,Any}("route"=>string(route),
                    "casimir"=>casimir,"full_dim"=>n,"hw_dim"=>size(W,2),
                    "residual"=>hw.residual,"degree"=>get(hw,:degree,0),
                    "probe"=>get(hw,:probe,0),"lamax"=>get(hw,:lamax,NaN))
                println((stage="flavour_hw",sector=(L,vector),casimir,route,
                         full_dim=n,hw_dim=size(W,2),
                         hw_residual=hw.residual));flush(stdout)
                return (;space=p.space,W,dim=size(W,2),hw,hw_report,family,observables,
                        terms=p.terms,context,full=p)
            end
            if parallel && Threads.nthreads()>1
                family=AffineFamily([RowSparseAction(A;parallel=true) for A in p.family.terms],p.family.coefficients)
                return merge(p,(family=family,))
            end
            p
        end
        return prepare_o5,(U1=0.197,h1=-0.0985)
    end
    function prepare_dqcp(L;vector=false)
        s=SO5DQCP.build_sector(N;two_L=2L,q1=vector ? 1 : 0,q2=vector ? 1 : 0)
        U=SO5DQCP.compact_isometry(s;C=(vector ? -1 : 1)*(-1)^L,
             X1=vector ? nothing : 1,X2=vector ? nothing : 1,X=vector ? -1 : 1)
        family=SO5DQCP.affine_family(s;compact=true,isometry=U,parallel)
        C2=IsometryAction(SO5DQCP.so5_casimir(s;parallel),U)
        (;space=s,U,family,observables=(;C2),L)
    end
    theta=N==10 ? -0.9437 : N==9 ? -0.915 : N==8 ? -0.8904 : N==4 ? -0.7 : -0.915
    prepare_dqcp,theta
end

function scalar_projection(candidates,s,t,stress,theta,model;threshold=0.25,raw_scale=nothing)
    scalars=channel(s,0); vectors=channel(t,0); stresses=channel(stress,0)
    length(scalars)>=2 && !isempty(vectors) && !isempty(stresses) ||
        error("missing vacuum/S/spin-one/stress Casimir anchors")
    vacuum,singlet=scalars[1:2]; E0=s.E[vacuum]
    alpha=3/(stress.E[first(stresses)]-E0); delta_s=alpha*(s.E[singlet]-E0)
    dims=alpha.*(t.E[vectors].-E0)
    descendant=vectors[argmin(abs.(dims.-(delta_s+1)))]
    elements=[matrix_elements(O,s,t) for O in candidates]
    coefficients=model=="o5" ? [1.,-theta.U1,theta.h1] : [1.,theta]
    raw=sum(c*M for (c,M) in zip(coefficients,elements))
    abs(raw[descendant,singlet])>1e-10 || error("physical scalar descendant calibration vanishes")
    scale=isnothing(raw_scale) ? sqrt(2delta_s)/raw[descendant,singlet] : raw_scale; raw .*=scale
    function project(lambda)
        K=lowering_matrix(lambda[vectors,scalars],t.E[vectors],s.E[scalars])
        K2=k2_operator([K];weights=[3.])
        p=project_small_k(Diagonal(s.E[scalars].-E0),K2;threshold)
        (;K,K2,projection=p,lifted=s.V[:,scalars]*p.states.V)
    end
    # Independent candidate constraints use real physical coefficients and all phases.
    others=filter(!=(descendant),vectors)
    third=isempty(others) ? nothing : others[argmin(abs.(alpha.*(t.E[others].-E0).-(delta_s+3)))]
    rows=[ComplexF64[M[descendant,vacuum] for M in elements],
          ComplexF64[M[descendant,singlet] for M in elements]]
    targets=ComplexF64[0,sqrt(2delta_s)]
    if third!==nothing && length(candidates)>2
        insert!(rows,2,ComplexF64[M[third,vacuum] for M in elements]);insert!(targets,2,0)
    end
    # Each anchor equation has one arbitrary eigenvector phase, common to candidates.
    for (j,r) in enumerate(rows)
        pivot=argmax(abs.(r)); phase=abs(r[pivot])>1e-14 ? exp(-im*angle(r[pivot])) : 1
        rows[j]=r.*phase
    end
    A=reduce(vcat,permutedims.(rows))
    active=findall(x->x>1e-12*max(norm(A),1),[norm(c) for c in eachcol(A)])
    fit=fit_coefficients(A[:,active],targets)
    fitted=zeros(length(candidates));fitted[active]=fit.coefficients
    fitted_lambda=sum(c*M for (c,M) in zip(fitted,elements))
    condition=fit.rank==0 ? Inf : first(fit.singular_values)/fit.singular_values[fit.rank]
    algebraic=fit.rank==length(candidates) && norm(fit.residual)<1e-6 && condition<1e8 &&
        (length(candidates)<3 || (third!==nothing && minimum(dims)<delta_s+3<maximum(dims)))
    used=third===nothing || length(candidates)<3 ? [descendant] : [descendant,third]
    unused=setdiff(vectors,used)
    raw_leak=sum(abs2,raw[unused,vacuum]);fit_leak=sum(abs2,fitted_lambda[unused,vacuum])
    accepted=algebraic && !isempty(unused) && fit_leak<=raw_leak+1e-8
    (;E0,alpha,delta_s,scalars,vectors,vacuum,singlet,descendant,third,
      target_dimensions=dims,raw=project(raw),fit_accepted=accepted,
      fit_coefficients=fitted,fit_residual=norm(fit.residual),fit_rank=fit.rank,
      fit_condition=condition,algebraic_fit_valid=algebraic,
      independent_vacuum_rows=length(unused),raw_unused_vacuum_leakage=raw_leak,
      fitted_unused_vacuum_leakage=fit_leak,
      fitted_calibration=abs(fitted_lambda[descendant,singlet]),
      improved=accepted ? project(fitted_lambda) : nothing,
      raw_scale=scale,raw_calibration=abs(raw[descendant,singlet]))
end

function run_pipeline(model,N,output;compressed=false,hw_route=:auto,dense_hw_limit=4096,
                      op_route=:stream,complete_sectors=compressed,dense_complete_limit=2048)
    mkpath(output);BLAS.set_num_threads(1)
    timings=Dict{String,Float64}(); start=time()
    function measured(f,label)
        println((stage=label,event="start"));flush(stdout)
        t=time();local measured_value=f();timings[label]=time()-t
        println((stage=label,event="done",seconds=timings[label]));flush(stdout);measured_value
    end
    operator_cache=model=="o5" ? joinpath(output,"operators") : nothing
    prepare,theta=measured(()->model_preparation(model,N;operator_cache,compressed,
                                                  hw_route,dense_hw_limit),"terms")
    spaces=Dict{String,Any}()
    for (name,L,vector) in (("scalar",0,false),("descendant",1,false),("stress",2,false),("vector",0,true))
        spaces[name]=measured(()->prepare(L;vector),"prepare_"*name)
    end
    caches=Dict(k=>SpectrumCache(p.family) for (k,p) in spaces)
    function saved(s,key;filename=key)
        labels=labelled(s,spaces[key].observables.C2,at(spaces[key].family,theta))
        open(joinpath(output,filename*".jls"),"w") do io
            serialize(io,(model=model,N=N,theta=theta,sector=key,E=labels.E,V=labels.V,
                C2=labels.C2,C2_residuals=labels.C2_residuals,residuals=labels.residuals,
                absolute_residuals=labels.info.absolute_residuals,window_cutoff=get(s.info,:window_cutoff,NaN),guard_states=get(s.info,:guard_states,0)))
        end
        labels
    end
    initial=Dict{String,Any}()
    for key in ("scalar","stress","descendant","vector")
        initial[key]=measured("initial_"*key) do
            p=spaces[key];k=min(12,size(first(p.family.terms),1))
            saved(cached_lowest!(caches[key],theta;nev=k,tol=1e-8,atol=1e-7,
                                maxiter=1200,maxspace=160),key)
        end
    end
    ss=initial["scalar"];st=initial["stress"]
    sc=channel(ss,0);tc=channel(st,0)
    length(sc)>=2 && !isempty(tc) || error("initial anchor window needs expansion")
    E0=ss.E[first(sc)]; alpha=3/(st.E[first(tc)]-E0)
    deltaS=alpha*(ss.E[sc[2]]-E0)
    delta_target=max(5.5,deltaS+3.5)
    states=Dict{String,Any}()
    for key in ("scalar","descendant","stress","vector")
        if complete_sectors
            # P1: use the whole compressed sector. The Δ cut, its guard states
            # and the "expanded window" probes all become unnecessary, so the
            # K/OPE analysis stops being truncation-limited: every compressed
            # state enters the generator fit, the K^2 spectrum and the leakage
            # checks.
            n=size(first(spaces[key].family.terms),1)
            states[key]=measured(()->saved(cached_lowest!(caches[key],theta;nev=n,tol=1e-8,
                atol=1e-7,method=n<=dense_complete_limit ? :dense : :iterative,
                maxiter=4000,maxspace=max(64,8n)),key),"full_"*key)
        else
            cut=E0+(key=="descendant" ? delta_target : 4.5)/alpha
            states[key]=measured(()->saved(cached_window(caches[key],theta,cut),key),"window_"*key)
        end
        maximum(states[key].C2_residuals;init=0)<2e-5 || error("$key window has unresolved Casimir multiplicity")
        maximum(states[key].info.absolute_residuals;init=0)<2e-7 || error("$key labelled H residual failed")
    end
    candidates=measured(()->physical_candidates(model,spaces["scalar"],spaces["descendant"];
                                                op_route),"generator")
    result=measured(()->scalar_projection(candidates,states["scalar"],states["descendant"],states["stress"],theta,model),"K_projection")
    phi=channel(states["vector"],2);isempty(phi) && error("vector primary not found")
    O=measured(()->vector_insertion(model,spaces["scalar"],spaces["vector"];op_route),
               "vector_insertion")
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
    if complete_sectors
        # Complete sectors: the expansion probes are identical by construction,
        # so they are reported as exact zero rather than re-run.
        expanded=states["descendant"];checked=result;matched_expanded=matched
        checked_ope=projected
        expanded_source=states["scalar"];source_checked=result;source_match=matched
        source_checked_ope=projected
        timings["expanded_target_window"]=0.0;timings["expanded_source_window"]=0.0
    else
        expanded=measured(()->saved(cached_window(caches["descendant"],theta,E0+(delta_target+1)/alpha),"descendant";filename="descendant_expanded"),"expanded_target_window")
        checked=scalar_projection(candidates,s,expanded,states["stress"],theta,model;raw_scale=result.raw_scale)
        matched_expanded=matched_projection(checked)
        checked_ope=ope(checked.raw.lifted[:,matched_expanded.vacuum],checked.raw.lifted[:,matched_expanded.singlet])
        expanded_source=measured(()->saved(cached_window(caches["scalar"],theta,E0+5.0/alpha),"scalar";filename="scalar_expanded"),"expanded_source_window")
        source_checked=scalar_projection(candidates,expanded_source,expanded,states["stress"],theta,model;raw_scale=result.raw_scale)
        source_match=matched_projection(source_checked)
        source_checked_ope=ope(source_checked.raw.lifted[:,source_match.vacuum],source_checked.raw.lifted[:,source_match.singlet])
    end
    training,holdouts=model=="o5" ?
        ([(U1=theta.U1+u,h1=theta.h1+h) for (u,h) in
            vcat([(u,h) for u in (-.003,0.,.003) for h in (-.003,0.,.003)],[(.0018,0.),(0.,.0018)])],
         [(U1=theta.U1+u,h1=theta.h1+h) for (u,h) in
            ((.001,-.001),(-.001,.001),(.0014,-.0008),(-.0013,.0006),(.0007,.0011),(-.0017,-.0012))]) :
        (theta.+[-.004,0.,.004],theta.+[-.0015,.0015])
    reuse=measured(()->exercise_reuse(spaces["scalar"].family,training,holdouts;nev=3,
        snapshot_nev=6,tol=1e-8,atol=1e-7,maxiter=1200,maxspace=160),"cache_RBM_holdouts")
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
            ar=StateSet(a.E,a.V,a.residuals;info=a.info)
            br=StateSet(b.E,b.V,b.residuals;info=b.info)
            alignment=track_subspaces(ar,br,pairs)
            tracked[string(c)]=Dict("principal_overlaps"=>alignment.overlaps,
                "reference_clusters"=>first.(pairs),"current_clusters"=>last.(pairs),
                "energy_matrix_offdiagonal_norm"=>norm(alignment.energy_matrix-Diagonal(diag(alignment.energy_matrix))))
        end
    end
    summary=Dict{String,Any}("model"=>model,"N"=>N,"theta"=>string(theta),
        "compressed"=>compressed,
        "op_route"=>string(op_route),
        "flavour_hw"=>(() -> begin
            report=Dict{String,Any}()
            for p in values(spaces)
                hasproperty(p,:hw_report) && merge!(report,p.hw_report)
            end
            report
        end)(),
        "created"=>string(now()),"julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),"timings"=>timings,"total_wall_seconds"=>time()-start,
        "dimensions"=>Dict(k=>size(first(p.family.terms),1) for (k,p) in spaces),
        "full_dimensions"=>Dict(k=>length(p.space) for (k,p) in spaces),
        "states"=>Dict(k=>Dict("energies"=>v.E,"C2"=>v.C2,"C2_residuals"=>v.C2_residuals,
             "absolute_residuals"=>v.info.absolute_residuals) for (k,v) in states),
        "vacuum_energy"=>E0,"alpha"=>alpha,"delta_s"=>result.delta_s,
        "energy_scale_convention"=>"alpha=3/(lowest L=2 C2=0 energy-E0); Delta_T=3 is imposed by calibration.",
        "ope_convention"=>"Absolute microscopic ratio abs(<phi|O|S>/<phi|O|vac>); no signed or continuum CFT OPE claim.",
        "complete_sectors"=>complete_sectors,
        "source_delta_cut"=>complete_sectors ? NaN : 4.5,
        "target_delta_cut"=>complete_sectors ? NaN : delta_target,
        "expanded_target_delta_cut"=>complete_sectors ? NaN : delta_target+1,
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
        "expanded_source_delta_cut"=>complete_sectors ? NaN : 5.0,"ope_expanded_source"=>source_checked_ope,
        "source_window_ope_difference"=>abs(source_checked_ope-projected),
        "source_window_singlet_fidelity"=>source_match.singlet_fidelity,
        "expanded_source_states"=>length(expanded_source.E),"expanded_target_states"=>length(expanded.E),
        "window_comparison"=>complete_sectors ?
            "Complete compressed sectors (P1): no Δ cut and no guard states, so every compressed state enters the generator fit, the K^2 projection and the leakage checks; the expansion probes are identical by construction and their differences are exactly zero." :
            "Raw calibration magnitude held fixed. Target extension above all source energies is inert by strict lowering; source extension probes projected-state stability.",
        "RBM"=>reuse.measurement,"matched_C2_principal_overlaps"=>tracked,
        "scope"=>"Native exact-L low-energy pipeline; finite-N microscopic-normalized OPE, not continuum extrapolation. Window guards are numerical evidence, not full Hilbert-spectrum certification. Single-run timings.")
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
    println((stage="complete",model,N,output));summary
end

if abspath(PROGRAM_FILE)==@__FILE__
    model=ARGS[1];N=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 8
    model in ("dqcp","o5") || error("model must be dqcp or o5")
    output=length(ARGS)>=3 ? abspath(ARGS[3]) : joinpath(@__DIR__,"..","results","n8_"*model)
    mode=length(ARGS)>=4 ? ARGS[4] : "full"
    mode in ("full","compressed") || error("mode must be full or compressed")
    route=length(ARGS)>=5 ? Symbol(ARGS[5]) : :auto
    route in (:auto,:dense,:iter) || error("hw route must be auto, dense or iter")
    ops=length(ARGS)>=6 ? Symbol(ARGS[6]) : :stream
    ops in (:stream,:materialize) || error("operator route must be stream or materialize")
    sectors=length(ARGS)>=7 ? Symbol(ARGS[7]) : (mode=="compressed" ? :complete : :windowed)
    sectors in (:complete,:windowed) || error("sector mode must be complete or windowed")
    run_pipeline(model,N,output;compressed=mode=="compressed",hw_route=route,op_route=ops,
                 complete_sectors=sectors==:complete)
end
