# Original matrix-free Exact-L baseline for exactly irreps 1, 5 and 14.
# Reuse the existing solver/classifier; only returned low states are classified.
module SingleBaseline
include("baseline_n8.jl")
end
using LinearAlgebra, Random, TOML, FuzzySphereCore, SO5DQCP
include("memory_kernels.jl");using .MemoryKernels: residual_norm
const MULTI_G=-0.8904
const MULTI_HTOL=2e-8
const MULTI_C2TOL=1e-6
const MULTI_GROUPS=(
    (name="Xppp",chars=(1,1,1),targets=((name="singlet",dimension=1,c2=0.0),(name="tensor",dimension=14,c2=5.0))),
    (name="Xppm",chars=(1,1,-1),targets=((name="vector",dimension=5,c2=2.0),)))

save_multi(out,report)=SingleBaseline.save_report(out,report)
function multi_stage!(f,phases,memory,context,name)
    t=time();success=false
    println("STAGE_BEGIN context=$context name=$name epoch=$t julia_threads=$(Threads.nthreads()) blas_threads=$(BLAS.get_num_threads())");flush(stdout)
    try
        value=f();success=true;return value
    finally
        phases[name]=time()-t;memory[name]=Sys.maxrss()
        println("STAGE_END context=$context name=$name epoch=$(time()) elapsed=$(phases[name]) success=$success maxrss_bytes=$(memory[name])");flush(stdout)
    end
end

"""Actual original-space ||C2*v-c*v|| for every requested label and returned state.
One extra C2 application per state is shared between all targets of this character
group. The residual is evaluated elementwise, not inferred from expectation values.
"""
function shifted_labels(C,V,targets)
    residuals=Dict(t.name=>zeros(size(V,2)) for t in targets)
    y=zeros(size(C,1))
    for i in axes(V,2)
        mul!(y,C,view(V,:,i))
        for t in targets
            residuals[t.name][i]=residual_norm(C.target_work,C.source_work,t.c2)
        end
    end
    residuals
end

function run_character_group!(out,report,group,sector,rawH,rawC2)
    phases=Dict{String,Float64}();memory=Dict{String,Int}();started=time()
    gr=Dict{String,Any}("status"=>"RUNNING","X1"=>group.chars[1],"X2"=>group.chars[2],"X"=>group.chars[3],
        "targets"=>[t.name for t in group.targets],"phases"=>phases,"stage_maxrss_bytes"=>memory,"attempts"=>Any[])
    report["groups"][group.name]=gr;save_multi(out,report)
    U=multi_stage!(phases,memory,group.name,"compact_isometry") do
        SO5DQCP.compact_isometry(sector;C=1,X1=group.chars[1],X2=group.chars[2],X=group.chars[3])
    end
    H,C=multi_stage!(phases,memory,group.name,"compact_action_wrappers") do
        (SO5DQCP.CompactAction(rawH,U),IsometryAction(rawC2,U))
    end
    gr["compact_dimension"]=size(H,1)
    gr["H_action_summarysize_bytes"]=Base.summarysize(H)
    gr["C2_action_summarysize_bytes"]=Base.summarysize(C)
    gr["summarysize_warning"]="Both action sizes include shared reachable source data; do not add them as unique resident bytes"
    phases["H_solve_total"]=0.0;phases["classification_and_raw_H_backcheck_total"]=0.0
    phases["shifted_C2_residual_total"]=0.0
    seed=nothing;complete=false;totalmatvecs=0;totaliterations=0;totalC2=0
    lastvector=nothing
    for wanted in (24,48,96,192)
        nev=min(wanted,size(H,1));maxspace=max(160,8nev+32)
        states=multi_stage!(phases,memory,group.name,"H_solve_nev_$nev") do
            lowest_states(H;nev,method=:iterative,tol=1e-9,atol=MULTI_HTOL,maxiter=1200,
                          maxspace,seed,orthogonalization=:block)
        end
        phases["H_solve_total"]+=phases["H_solve_nev_$nev"]
        totalmatvecs+=states.info.matvecs;totaliterations+=states.info.iterations
        classified=multi_stage!(phases,memory,group.name,"classify_and_H_backcheck_nev_$nev") do
            SingleBaseline.classify!(H,C,states;cluster_tolerance=1e-8)
        end
        phases["classification_and_raw_H_backcheck_total"]+=phases["classify_and_H_backcheck_nev_$nev"]
        labelnorms=multi_stage!(phases,memory,group.name,"shifted_C2_residual_nev_$nev") do
            shifted_labels(C,classified.V,group.targets)
        end
        phases["shifted_C2_residual_total"]+=phases["shifted_C2_residual_nev_$nev"]
        classifierC2=nev+sum(length(c) for c in classified.clusters if length(c)>1;init=0)
        totalC2+=classifierC2+nev
        orth=norm(classified.V'*classified.V-I)
        orth<MULTI_HTOL || error("classified vectors lost orthogonality: $orth")
        selection=Dict{String,Any}();allready=true
        for target in group.targets
            norms=labelnorms[target.name]
            indices=findall(i->norms[i]<=MULTI_C2TOL && classified.hres[i]<=MULTI_HTOL,1:nev)
            guards=length(indices)<6 ? Int[] : [i for i in 1:nev if classified.energies[i]>classified.energies[indices[6]]+1e-8 && classified.hres[i]<=MULTI_HTOL]
            safe=!isempty(guards) && maximum(classified.hres[1:first(guards)])<=MULTI_HTOL
            ready=length(indices)>=6 && safe
            selection[target.name]=Dict("all_shifted_C2_raw_residuals"=>norms,"selected_indices"=>indices,
                "guard_indices"=>guards,"guarded_lower_H_residuals_ok"=>safe,"complete_requested_window"=>ready)
            allready &= ready
            if ready
                selected=indices[1:6];guard=first(guards)
                targetreport=Dict("status"=>"PASS_GUARDED_LOWEST_SIX","target"=>target.name,
                    "irrep_dimension"=>target.dimension,"C2_eigenvalue"=>target.c2,
                    "weight_character_multiplicity"=>1,"character_group"=>group.name,
                    "C"=>1,"X1"=>group.chars[1],"X2"=>group.chars[2],"X"=>group.chars[3],
                    "accepted_nev"=>nev,"target_energies"=>classified.energies[selected],
                    "target_C2_shifted_raw_residuals"=>norms[selected],
                    "target_H_raw_absolute_residuals"=>classified.hres[selected],
                    "guard_energy"=>classified.energies[guard],"guard_H_raw_absolute_residual"=>classified.hres[guard],
                    "guard_C2_shifted_raw_residual"=>norms[guard])
                report["targets"][target.name]=targetreport
                report["target_energies"][target.name]=targetreport["target_energies"]
            end
        end
        push!(gr["attempts"],Dict("nev"=>nev,"maxspace"=>maxspace,
            "solver_matvecs"=>states.info.matvecs,"solver_iterations"=>states.info.iterations,
            "solver_phase_seconds"=>Dict(string(k)=>v for (k,v) in pairs(states.info.phase_seconds)),
            "multiplicity_evidence"=>string(states.info.multiplicity_evidence),
            "all_energies"=>classified.energies,"all_H_raw_absolute_residuals"=>classified.hres,
            "all_H_compact_absolute_residuals"=>classified.hcompact,"all_C2_expectations"=>classified.c2expectation,
            "orthogonality"=>orth,"classification_H_matvecs"=>nev,
            "classification_C2_matvecs"=>classifierC2,"extra_shifted_C2_matvecs"=>nev,"selection"=>selection))
        gr["solver_matvecs_total"]=totalmatvecs;gr["solver_iterations_total"]=totaliterations
        gr["C2_matvecs_total"]=totalC2
        save_multi(out,report)
        if allready
            complete=true;lastvector=copy(view(classified.V,:,1));break
        end
        seed=states
    end
    complete || error("group $(group.name) did not produce every requested six-state window with guard through nev=192")
    x=lastvector;y=similar(x)
    for _ in 1:3;mul!(y,H,x);end
    multi_stage!(phases,memory,group.name,"warm_Hv_measurement") do
        samples=Float64[]
        for _ in 1:20;t=time_ns();mul!(y,H,x);push!(samples,(time_ns()-t)*1e-9);end
        gr["warm_Hv_samples_seconds"]=samples;gr["warm_Hv_median_seconds"]=sum(sort(samples)[10:11])/2
        gr["warm_Hv_allocated_bytes"]=@allocated mul!(y,H,x)
    end
    gr["group_wall_seconds"]=time()-started;gr["status"]="PASS_ALL_REQUESTED_TARGETS"
    save_multi(out,report)
end

function main_multi(out)
    started=time();phases=Dict{String,Float64}();memory=Dict{String,Int}()
    report=Dict{String,Any}("status"=>"RUNNING","N"=>8,"L"=>2,"C"=>1,"coupling"=>MULTI_G,
        "requested_irrep_dimensions"=>[1,5,14],"requested_levels_each"=>6,
        "groups"=>Dict{String,Any}(),"targets"=>Dict{String,Any}(),"target_energies"=>Dict{String,Any}(),
        "phases"=>phases,"stage_maxrss_bytes"=>memory,"solver_tol"=>1e-9,
        "H_absolute_residual_tolerance"=>MULTI_HTOL,"C2_shifted_raw_residual_tolerance"=>MULTI_C2TOL,
        "cluster_tolerance"=>1e-8,"initial_nev"=>24,"maximum_nev"=>192,"maxiter"=>1200,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "global_dense_H"=>false,"global_dense_C2"=>false,
        "scope"=>"Original Exact-L compact iterative baseline; lowest six states each of SO5 irreps 1,5,14. C2 is diagonalized only within returned H-degenerate clusters. Actual shifted original-space C2 residual identifies each state. Residual and higher converged guard do not rigorously prove missing-state/degeneracy completeness.",
        "timing_scope"=>"Fresh source and original H/C2 construction plus first-use JIT included once; two character groups run sequentially sharing those original operators. Process startup and OS CPU/RSS come from the external sampler.")
    save_multi(out,report)
    try
        sector=multi_stage!(phases,memory,"shared","ExactL_sector") do;SO5DQCP.build_sector(8;two_L=4);end
        report["exact_L_dimension"]=sector.dim
        rawH=multi_stage!(phases,memory,"shared","raw_H_operator_setup") do;SO5DQCP.BlockAction(sector,1.0,MULTI_G;parallel=true);end
        rawC2=multi_stage!(phases,memory,"shared","raw_C2_operator_setup") do;SO5DQCP.so5_casimir(sector;parallel=true);end
        report["raw_H_construction_count"]=1;report["raw_C2_construction_count"]=1
        for group in MULTI_GROUPS
            run_character_group!(out,report,group,sector,rawH,rawC2)
            GC.gc()
        end
        report["status"]="PASS_THREE_IRREP_GUARDED_BASELINE"
        report["solver_matvecs_total"]=sum(g["solver_matvecs_total"] for g in values(report["groups"]))
        report["solver_iterations_total"]=sum(g["solver_iterations_total"] for g in values(report["groups"]))
    catch err
        report["status"]="FAILED_PARTIAL_RESULTS_PRESERVED";report["failure"]=sprint(showerror,err)
        report["total_wall_seconds"]=time()-started;report["maxrss_bytes"]=Sys.maxrss()
        save_multi(out,report);rethrow()
    end
    report["total_wall_seconds"]=time()-started;report["maxrss_bytes"]=Sys.maxrss()
    save_multi(out,report);println("BASELINE_MULTI_COMPLETE ",report["target_energies"]);flush(stdout)
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==1 || error("Usage: baseline_multi_n8.jl OUTPUT_DIRECTORY")
    main_multi(ARGS[1])
end
