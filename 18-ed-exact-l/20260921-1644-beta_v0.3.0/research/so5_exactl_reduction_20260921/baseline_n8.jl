# Existing Exact-L / discrete-character compact matrix-free baseline.
# Workload: the lowest six SO(5) singlets, not a full spectrum.
using LinearAlgebra, Random, TOML
const CODE=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(CODE,"models"));pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore, SO5DQCP
BLAS.set_num_threads(parse(Int,get(ENV,"BASELINE_BLAS_THREADS","4")))

function save_report(out,report)
    mkpath(out)
    open(joinpath(out,"baseline.toml"),"w") do io;TOML.print(io,report);end
end

"""Resolve C2 only within H-degenerate clusters; measure physical raw residuals."""
function classify!(H,C,states;cluster_tolerance=1e-8)
    V=copy(states.V);n=size(V,2);energies=copy(states.E)
    clusters=Vector{Vector{Int}}();i=1
    while i<=n
        j=i
        while j<n && abs(states.E[j+1]-states.E[i])<=cluster_tolerance;j+=1;end
        push!(clusters,collect(i:j))
        if j>i
            block=view(V,:,i:j);cv=apply(C,block)
            rotation=eigen(Hermitian(block'*cv))
            block .= block*rotation.vectors
        end
        i=j+1
    end
    c2norm=zeros(n);c2compact=zeros(n);hres=zeros(n);hcompact=zeros(n);expectation=zeros(n)
    y=zeros(size(H,1));z=similar(y)
    for i in 1:n
        v=view(V,:,i)
        mul!(y,H,v);energies[i]=dot(v,y)
        hcompact[i]=norm(y-energies[i]*v)
        # CompactAction owns exact-L lifted input/output after each application.
        hres[i]=norm(H.output-energies[i]*H.input)
        mul!(z,C,v);expectation[i]=dot(v,z)
        c2compact[i]=norm(z);c2norm[i]=norm(C.target_work)
    end
    order=sortperm(energies)
    (;V=V[:,order],energies=energies[order],c2norm=c2norm[order],
       c2compact=c2compact[order],hres=hres[order],hcompact=hcompact[order],
       c2expectation=expectation[order],clusters)
end

function main(out)
    started=time();phases=Dict{String,Float64}();attempts=Any[]
    report=Dict{String,Any}("status"=>"RUNNING","N"=>8,"L"=>2,"coupling"=>-0.8904,
        "C"=>1,"X1"=>1,"X2"=>1,"X"=>1,"requested_singlets"=>6,
        "scope"=>"Existing compact matrix-free solver, lowest six singlets with a strictly higher converged guard; not a complete spectrum or rigorous missing-state proof",
        "solver_tol"=>1e-9,"H_absolute_residual_tolerance"=>2e-8,
        "C2_raw_norm_selection_tolerance"=>1e-6,"cluster_tolerance"=>1e-8,
        "maxiter"=>1200,"initial_nev"=>24,"maximum_nev"=>192,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "phases"=>phases,"attempts"=>attempts,
        "timing_scope"=>"Fresh process construction and first-use JIT included; warm Hv recorded separately; scheduler/external sampler supplies process CPU and peak RSS")
    save_report(out,report)
    try
        phases["exact_L_and_compact_construction"]=@elapsed begin
            sector=SO5DQCP.build_sector(8;two_L=4)
            U=SO5DQCP.compact_isometry(sector;C=1,X1=1,X2=1,X=1)
        end
        report["exact_L_dimension"]=sector.dim;report["compact_dimension"]=size(U,2)
        phases["H_operator_setup"]=@elapsed H=SO5DQCP.hamiltonian(sector,-0.8904;compact=true,parallel=true,isometry=U)
        phases["C2_operator_setup"]=@elapsed C=IsometryAction(SO5DQCP.so5_casimir(sector;parallel=true),U)
        report["H_action_summarysize_bytes"]=Base.summarysize(H)
        report["C2_action_summarysize_bytes"]=Base.summarysize(C)
        report["isometry_summarysize_bytes"]=Base.summarysize(U)
        phases["H_low_energy_solve"]=0.0;phases["C2_classification_and_H_backcheck"]=0.0
        totalmatvec=0;totaliterations=0;seed=nothing;accepted=nothing
        for nev in (24,48,96,192)
            requested=min(nev,size(H,1));space=max(160,8requested+32)
            println("BASELINE_SOLVE nev=$requested maxspace=$space");flush(stdout)
            solve_start=time()
            states=lowest_states(H;nev=requested,method=:iterative,tol=1e-9,atol=2e-8,
                maxiter=1200,maxspace=space,seed,orthogonalization=:block)
            seconds=time()-solve_start;phases["H_low_energy_solve"]+=seconds
            totalmatvec+=states.info.matvecs;totaliterations+=states.info.iterations
            elapsed=@elapsed classified=classify!(H,C,states)
            phases["C2_classification_and_H_backcheck"]+=elapsed
            selected=findall(i->classified.c2norm[i]<=1e-6 && classified.hres[i]<=2e-8,1:requested)
            guard=Int[]
            if length(selected)>=6
                cutoff=classified.energies[selected[6]]
                guard=findall(i->classified.energies[i]>cutoff+1e-8 && classified.hres[i]<=2e-8,1:requested)
            end
            attempt=Dict("nev"=>requested,"maxspace"=>space,"solve_seconds"=>seconds,
                "classification_seconds"=>elapsed,"iterations"=>states.info.iterations,
                "solver_matvecs"=>states.info.matvecs,"solver_method"=>string(states.info.method),
                "multiplicity_evidence"=>string(states.info.multiplicity_evidence),
                "solver_phase_seconds"=>Dict(string(k)=>v for (k,v) in pairs(states.info.phase_seconds)),
                "all_energies"=>classified.energies,"all_C2_raw_norms"=>classified.c2norm,
                "all_C2_compact_norms"=>classified.c2compact,"all_C2_expectations"=>classified.c2expectation,
                "all_H_raw_absolute_residuals"=>classified.hres,
                "all_H_compact_absolute_residuals"=>classified.hcompact,
                "selected_singlet_indices"=>selected,"selected_C2_raw_norms"=>classified.c2norm[selected],
                "guard_indices"=>guard,"orthogonality"=>norm(classified.V'*classified.V-I))
            push!(attempts,attempt);save_report(out,report)
            # Never skip a failed lower state and silently report a later one.
            guarded_lower_residuals_ok=!isempty(guard) && maximum(classified.hres[1:first(guard)])<=2e-8
            attempt["guarded_lower_H_residuals_ok"]=guarded_lower_residuals_ok
            attempt["classification_H_matvecs"]=requested
            attempt["classification_C2_matvecs"]=requested+sum(length(c) for c in classified.clusters if length(c)>1;init=0)
            if length(selected)>=6 && !isempty(guard) && guarded_lower_residuals_ok
                attempt["orthogonality"]<2e-8 || error("classified eigenvectors lost orthogonality")
                accepted=(classified=classified,target=selected[1:6],guard=first(guard),nev=requested)
                break
            end
            seed=states
        end
        accepted===nothing && error("No guarded lowest-six singlet window obtained through nev=192")
        r=accepted.classified;idx=accepted.target;guard=accepted.guard
        report["target_energies"]=r.energies[idx]
        report["target_C2_raw_norms"]=r.c2norm[idx]
        report["target_H_raw_absolute_residuals"]=r.hres[idx]
        report["guard_energy"]=r.energies[guard]
        report["guard_H_raw_absolute_residual"]=r.hres[guard]
        report["guard_C2_raw_norm"]=r.c2norm[guard]
        report["accepted_nev"]=accepted.nev
        report["solver_matvecs_total"]=totalmatvec;report["solver_iterations_total"]=totaliterations
        x=copy(view(r.V,:,idx[1]));y=similar(x)
        for _ in 1:3;mul!(y,H,x);end
        samples=Float64[]
        for _ in 1:10;t=time_ns();mul!(y,H,x);push!(samples,(time_ns()-t)*1e-9);end
        report["warm_Hv_samples_seconds"]=samples
        report["warm_Hv_median_seconds"]=sum(sort(samples)[5:6])/2
        report["warm_Hv_allocated_bytes"]=@allocated mul!(y,H,x)
        report["status"]="PASS_LOWEST_SIX_SINGLET_GUARDED_BASELINE"
        report["total_wall_seconds"]=time()-started;report["maxrss_bytes"]=Sys.maxrss()
        save_report(out,report)
        println("BASELINE_COMPLETE ",report["target_energies"]);flush(stdout)
    catch err
        report["status"]="FAILED";report["failure"]=sprint(showerror,err)
        report["total_wall_seconds"]=time()-started;report["maxrss_bytes"]=Sys.maxrss()
        save_report(out,report)
        rethrow()
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==1 || error("Usage: baseline_n8.jl OUTPUT_DIRECTORY")
    main(ARGS[1])
end
