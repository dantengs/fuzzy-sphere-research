# Local SU(2)(13)xSU(2)(24) singlet factors; no global dense C2 or dense H.
include("basis.jl");using .LocalExactL
include("action.jl");using .LocalFactorActions
using LinearAlgebra, Random, TOML, Serialization, FuzzySphereCore, SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(parse(Int,get(ENV,"PROBE_BLAS_THREADS","4")))
const G=-0.8904
const HTOL=2e-8

function save_report(out,report)
    mkpath(out);open(joinpath(out,"report.toml"),"w") do io;TOML.print(io,report);end
end
function timed!(f,report,name)
    start=time();println("STAGE_BEGIN name=$name epoch=$start julia_threads=$(Threads.nthreads()) blas_threads=$(BLAS.get_num_threads())");flush(stdout)
    try
        f()
    finally
        seconds=time()-start;report["phases"][name]=seconds
        report["stage_maxrss_bytes"][name]=Sys.maxrss()
        println("STAGE_END name=$name epoch=$(time()) elapsed=$seconds maxrss_bytes=$(Sys.maxrss())");flush(stdout)
    end
end

"""Original-space lift used only for validation/classification, never iterative Hv."""
struct ValidationLift
    basis::Any
    full::Vector{Matrix{Float64}}
    work::Vector{Matrix{Float64}}
end
function ValidationLift(b)
    full=[zeros(b.source.groups[q.original_index].dim24,b.source.groups[q.original_index].dim13) for q in b.groups]
    work=[zeros(b.source.groups[q.original_index].dim24,q.dim13) for q in b.groups]
    ValidationLift(b,full,work)
end
function lift_original!(raw,p::ValidationLift,local_coordinates)
    b=p.basis;length(local_coordinates)==b.dim && length(raw)==b.source.dim || throw(DimensionMismatch())
    fill!(raw,0.0)
    for (gi,q) in enumerate(b.groups)
        original=b.source.groups[q.original_index]
        X=reshape(view(local_coordinates,q.range),q.dim24,q.dim13)
        mul!(p.work[gi],b.Q[q.cluster24_key],X)
        mul!(p.full[gi],p.work[gi],transpose(b.Q[q.cluster13_key]))
        for (ci,r,c) in original.placements
            ch=b.source.channels[ci];nr=D.m24(ch);nc=D.m13(ch)
            for j in 1:nc,i in 1:nr
                raw[ch.offset+(j-1)*nr+i]=p.full[gi][r+i,c+j]
            end
        end
    end
    raw
end
function lift_final!(raw,p,U,x,coarse)
    mul!(coarse,U,x);lift_original!(raw,p,coarse)
end

function validate_components!(report,b,U,plan,Ad,Ap,rawd,rawp)
    rng=MersenneTwister(20260921);d=size(U,2)
    coarse=zeros(b.dim);coarse_out=similar(coarse)
    rawx=zeros(b.source.dim);rawy=similar(rawx);lifted=similar(rawx)
    checks=Dict{String,Any}()
    # Several normalized vectors probe all retained tasks together, including
    # cancellations between factor terms and leakage to removed local sectors.
    for (name,A,original) in (("density",Ad,rawd),("pair",Ap,rawp))
        residuals=Float64[];relative=Float64[]
        for sample in 1:3
            x=randn(rng,d);x./=norm(x);y=A*x
            lift_final!(rawx,plan,U,x,coarse)
            mul!(rawy,original,rawx)
            lift_final!(lifted,plan,U,y,coarse_out)
            r=norm(rawy-lifted);push!(residuals,r);push!(relative,r/max(norm(rawy),1.0))
            abs(norm(rawx)-1)<HTOL || error("local/discrete lift is not normalized")
        end
        checks[name*"_raw_absolute_residuals"]=residuals
        checks[name*"_raw_relative_residuals"]=relative
        maximum(residuals)<HTOL || error("$name random original-space action test failed: $residuals")
    end
    # Rectangular ordering is checked independently by the raw action comparison.
    report["random_component_checks"]=checks
end

function classify(states,b,U,plan,C,rawH)
    V=copy(states.V);energies=copy(states.E);n=length(energies)
    coarse=zeros(b.dim);raw=zeros(b.source.dim);cy=zeros(ComplexF64,b.source.dim)
    i=1;cluster_calls=0
    while i<=n
        j=i;while j<n && abs(energies[j+1]-energies[i])<=1e-8;j+=1;end
        if j>i
            # A few returned vectors only. This is never a full-basis C2 matrix.
            block=view(V,:,i:j);rawblock=zeros(b.source.dim,j-i+1)
            for k in axes(rawblock,2);lift_final!(view(rawblock,:,k),plan,U,view(block,:,k),coarse);end
            cc=zeros(ComplexF64,j-i+1,j-i+1)
            for k in axes(cc,2)
                mul!(cy,C,view(rawblock,:,k));cluster_calls+=1
                for a in axes(cc,1);cc[a,k]=dot(view(rawblock,:,a),cy);end
            end
            norm(imag.(cc))<1e-9 || error("unexpected complex Casimir matrix in the real returned eigenspace")
            rotation=eigen(Hermitian(real.(cc)))
            block .= block*rotation.vectors
        end
        i=j+1
    end
    c2norm=zeros(n);c2expect=zeros(n);hres=zeros(n);hy=zeros(b.source.dim)
    for k in 1:n
        lift_final!(raw,plan,U,view(V,:,k),coarse)
        mul!(hy,rawH,raw);energies[k]=dot(raw,hy)
        hres[k]=norm(hy-energies[k]*raw)
        mul!(cy,C,raw);c2norm[k]=norm(cy);c2expect[k]=real(dot(raw,cy))
    end
    order=sortperm(energies)
    (;V=V[:,order],energies=energies[order],c2norm=c2norm[order],c2expect=c2expect[order],
       hres=hres[order],casimir_matvecs=n+cluster_calls)
end

function main(out)
    started=time();report=Dict{String,Any}("status"=>"RUNNING","N"=>8,"L"=>2,"coupling"=>G,
        "C"=>1,"X1"=>1,"X2"=>1,"X"=>1,"requested_singlets"=>6,
        "global_dense_C2"=>false,"global_dense_H"=>false,"original_space_lifts_per_iterative_Hv"=>0,
        "H_absolute_residual_tolerance"=>HTOL,"C2_norm_selection_tolerance"=>1e-6,
        "phases"=>Dict{String,Float64}(),"stage_maxrss_bytes"=>Dict{String,Int}(),"attempts"=>Any[],
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "scope"=>"Existing Exact-L sector; local cluster SU2 singlet kernels and C+/X+ group orbits; original factor-task Hv on smaller cluster matrices; lowest six SO5 singlets classified only among converged low states. Residual plus guard is not a rigorous missing-state proof.")
    save_report(out,report)
    try
        sector=timed!(report,"original_exact_L_sector") do;D.build_sector(8;two_L=4);end
        b=timed!(report,"local_basis_and_reduced_factors") do;build_local_basis(sector;C=1,X=1);end
        U=b.isometry
        U===nothing && error("C+/X+ local group projection is required before comparison to the baseline")
        report["raw_dimension"]=sector.dim;report["local_before_characters_dimension"]=b.dim
        report["iterative_dimension"]=size(U,2)
        report["basis_report"]=b.report
        localH,locald,localp=timed!(report,"local_factor_action_setup") do
            (LocalFactorAction(b,G),LocalFactorAction(b,G;component=:density),LocalFactorAction(b,G;component=:pair))
        end
        H=IsometryAction(localH,U);Ad=IsometryAction(locald,U);Ap=IsometryAction(localp,U)
        report["local_action_metrics"]=action_metrics(localH)
        report["final_action_summarysize_bytes"]=Base.summarysize(H)
        plan=ValidationLift(b)
        rawd=D.BlockAction(sector,1.0,0.0;parallel=true);rawp=D.BlockAction(sector,0.0,1.0;parallel=true)
        timed!(report,"random_Hd_Hp_original_space_validation") do
            validate_components!(report,b,U,plan,Ad,Ap,rawd,rawp)
        end
        save_report(out,report)
        C=timed!(report,"original_C2_operator_setup_for_low_state_labels") do;D.so5_casimir(sector;parallel=true);end
        rawH=D.hamiltonian(sector,G;parallel=true)
        report["phases"]["iterative_solve_total"]=0.0
        report["phases"]["few_state_C2_classification_total"]=0.0
        seed=nothing;accepted=nothing;totalmatvecs=0;totaliterations=0
        for wanted in (24,48,96,192)
            nev=min(wanted,size(H,1))
            states=timed!(report,"iterative_solve_nev_$nev") do
                lowest_states(H;nev,method=:iterative,tol=1e-9,atol=HTOL,maxiter=1200,
                    maxspace=max(160,8nev+32),orthogonalization=:block,seed)
            end
            report["phases"]["iterative_solve_total"]+=report["phases"]["iterative_solve_nev_$nev"]
            totalmatvecs+=states.info.matvecs;totaliterations+=states.info.iterations
            r=timed!(report,"few_state_C2_classification_nev_$nev") do;classify(states,b,U,plan,C,rawH);end
            report["phases"]["few_state_C2_classification_total"]+=report["phases"]["few_state_C2_classification_nev_$nev"]
            selected=findall(i->r.c2norm[i]<=1e-6 && r.hres[i]<=HTOL,1:nev)
            guards=length(selected)<6 ? Int[] : [i for i in 1:nev if r.energies[i]>r.energies[selected[6]]+1e-8 && r.hres[i]<=HTOL]
            safe=!isempty(guards) && maximum(r.hres[1:first(guards)])<=HTOL
            push!(report["attempts"],Dict("nev"=>nev,"energies"=>r.energies,"C2_norms"=>r.c2norm,
                "C2_expectations"=>r.c2expect,"raw_H_residuals"=>r.hres,"singlet_indices"=>selected,
                "guard_indices"=>guards,"lower_window_H_residuals_ok"=>safe,
                "solver_matvecs"=>states.info.matvecs,"iterations"=>states.info.iterations,
                "classification_C2_matvecs"=>r.casimir_matvecs,
                "multiplicity_evidence"=>string(states.info.multiplicity_evidence)))
            save_report(out,report)
            if length(selected)>=6 && safe;accepted=(result=r,indices=selected[1:6],guard=first(guards));break;end
            seed=states
        end
        accepted===nothing && error("no guarded lowest-six SO5 singlet window through nev=192")
        r=accepted.result;indices=accepted.indices
        report["target_energies"]=r.energies[indices];report["target_C2_norms"]=r.c2norm[indices]
        report["target_H_raw_residuals"]=r.hres[indices];report["guard_energy"]=r.energies[accepted.guard]
        report["solver_matvecs_total"]=totalmatvecs;report["solver_iterations_total"]=totaliterations
        x=copy(view(r.V,:,first(indices)));y=similar(x)
        for _ in 1:3;mul!(y,H,x);end
        samples=Float64[]
        for _ in 1:20;t=time_ns();mul!(y,H,x);push!(samples,(time_ns()-t)*1e-9);end
        report["warm_Hv_seconds"]=sum(sort(samples)[10:11])/2
        report["warm_Hv_samples_seconds"]=samples
        report["warm_Hv_allocated_bytes"]=@allocated mul!(y,H,x)
        report["status"]="PASS_LOCAL_FACTOR_LOWEST_SIX_SINGLET_PENDING_BASELINE_COMPARISON"
        report["total_wall_seconds"]=time()-started;report["maxrss_bytes"]=Sys.maxrss()
        save_report(out,report)
        serialize(joinpath(out,"low_states.jls"),(energies=r.energies[indices],vectors=r.V[:,indices],report=report))
        println("LOCAL_N8_COMPLETE energies=",report["target_energies"]);flush(stdout)
    catch err
        report["status"]="FAILED";report["failure"]=sprint(showerror,err)
        report["total_wall_seconds"]=time()-started;report["maxrss_bytes"]=Sys.maxrss()
        save_report(out,report);rethrow()
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==1 || error("Usage: run_n8.jl OUTPUT_DIRECTORY")
    main(ARGS[1])
end
