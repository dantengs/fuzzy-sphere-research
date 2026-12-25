# Only the requested SO(5) irreps 1, 5 and 14 at N8, L2, q00, C+.
include("basis.jl");using .ExactLReduction
using .ExactLReduction.MemoryKernels
include("action.jl");using .ExactLReducedAction
using LinearAlgebra, TOML, Serialization, Random, FuzzySphereCore, SO5DQCP
BLAS.set_num_threads(parse(Int,get(ENV,"PROBE_BLAS_THREADS","4")))
const EIGEN_BLAS_THREADS=parse(Int,get(ENV,"EIGEN_BLAS_THREADS","4"))
EIGEN_BLAS_THREADS>=1 || error("EIGEN_BLAS_THREADS must be positive")
const G=-0.8904
const PHYSICAL_ATOL=2e-8
const C2_ATOL=1e-8
const STAGE_CONTEXT=Ref("startup")
const TARGET_GROUPS=(
    (name="Xppp",characters=(1,1,1),targets=((name="singlet",irrepdim=1,c2=0.0),
                                             (name="tensor",irrepdim=14,c2=5.0))),
    (name="Xppm",characters=(1,1,-1),targets=((name="vector",irrepdim=5,c2=2.0),)))

function phase!(f,phases,memory,name)
    t=time();ok=false
    println("STAGE_BEGIN context=$(STAGE_CONTEXT[]) name=$name epoch=$t julia_threads=$(Threads.nthreads()) blas_threads=$(BLAS.get_num_threads())");flush(stdout)
    try
        value=f();ok=true;return value
    finally
        phases[name]=time()-t;memory[name]=Sys.maxrss()
        println("STAGE_END context=$(STAGE_CONTEXT[]) name=$name epoch=$(time()) elapsed=$(phases[name]) success=$ok maxrss_bytes=$(memory[name])");flush(stdout)
    end
end
function write_toml(path,data)
    ExactLReduction.atomic_file_write(path;replace=true) do io
        TOML.print(io,data)
    end
end

function symmetrize_checked!(h,checks,Wnorm)
    checks["full_ambient_leakage_frobenius"]<PHYSICAL_ATOL || error("component leaks outside the selected irrep: $checks")
    checks["hermiticity_frobenius"]<PHYSICAL_ATOL || error("component is non-Hermitian: $checks")
    correction=symmetrize_with_correction!(h)
    checks["symmetrization_correction_frobenius"]=correction
    checks["post_symmetrization_full_leakage_upper_bound"]=checks["full_ambient_leakage_frobenius"]+Wnorm*correction
    checks["post_symmetrization_full_leakage_upper_bound"]<PHYSICAL_ATOL || error("symmetrization exceeds leakage tolerance")
    ishermitian(h) || error("component is not exactly Hermitian after checked symmetrization")
end

function process_target(out,target,group,sector,U,C,Ad,Ap,selected,group_report)
    STAGE_CONTEXT[]=group.name*"/"*target.name
    targetout=joinpath(out,target.name);mkpath(targetout);started=time()
    phases=Dict{String,Float64}();memory=Dict{String,Int}()
    report=Dict{String,Any}("status"=>"SELECTING_IRREP","N"=>8,"L"=>2,"q1"=>0,"q2"=>0,
        "C"=>1,"X1"=>group.characters[1],"X2"=>group.characters[2],"X"=>group.characters[3],
        "target"=>target.name,"irrep_dimension"=>target.irrepdim,"irrepdim"=>target.irrepdim,"C2_eigenvalue"=>target.c2,
        "weight_character_multiplicity"=>1,"coupling"=>G,"phases"=>phases,"stage_process_maxrss_bytes"=>memory,
        "weight_character_verification"=>"Actual SO5_GAMMAS and SignedTransform: irrep1 q00 (+++) rank1; irrep5 neutral Gamma2 (++-) rank1; irrep14 neutral Sym2(vector)-trace splits (+++) rank1 and (--+) rank1. Selected character retains one weight copy per irrep.",
        "shared_character_group"=>group.name,"shared_group_report"=>joinpath(group.name,"group.toml"),
        "exact_L_dimension"=>sector.dim,"compact_dimension"=>size(U,2),
        "H_invariance_tolerance"=>PHYSICAL_ATOL,"C2_raw_residual_tolerance"=>C2_ATOL,
        "scope"=>"Lowest six states in the specified q00/C+/internal-character copy of irrep; one selected weight-character per irrep. Iterative residuals and an upper guard are not a rigorous missing-state proof.")
    update_report(targetout,report)
    W=selected.W;Hd=nothing;Hp=nothing
    try
        report["W_orthogonality"]=selected.orthogonality
        report["W_selection_timing_scope"]="Selected and checked before the full C2 factor was released; charged once to the shared group"
        report["rank"]=size(W,2);report["irrep_multiplicity_in_selected_sector"]=size(W,2)
        report["selected_C2_eigenvalues"]=selected.eigenvalues
        report["C2_separation_gap"]=selected.gap
        phase!(phases,memory,"C2_original_space_residual") do
            y=zeros(size(W,1));raw_max=0.0;compact_max=0.0;raw2=0.0
            for j in axes(W,2)
                v=view(W,:,j);mul!(y,C,v)
                compact_max=max(compact_max,residual_norm(y,v,target.c2))
                # source_work is exactly lift(v); subtract c*lift(v) for non-singlets.
                value=residual_norm(C.target_work,C.source_work,target.c2)
                raw_max=max(raw_max,value);raw2+=value^2
            end
            report["C2_raw_max_column_residual"]=raw_max
            report["C2_raw_frobenius_residual"]=sqrt(raw2)
            report["C2_compact_max_column_residual"]=compact_max
            raw_max<C2_ATOL || error("(C2-c) raw residual exceeds tolerance: $raw_max")
        end
        Hd,hdchecks=phase!(phases,memory,"Hd_stream_reduction") do
            ExactLReduction.reduce_component(Ad,U,W;batch=16)
        end
        Hp,hpchecks=phase!(phases,memory,"Hp_stream_reduction") do
            ExactLReduction.reduce_component(Ap,U,W;batch=16)
        end
        report["Hd_checks"]=hdchecks;report["Hp_checks"]=hpchecks
        # ||W|| <= sqrt(1+||W'W-I||_F), avoiding an extra large SVD.
        Wnorm_bound=sqrt(1+report["W_orthogonality"])
        symmetrize_checked!(Hd,hdchecks,Wnorm_bound);symmetrize_checked!(Hp,hpchecks,Wnorm_bound)
        report["W_bytes"]=Base.summarysize(W)
        report["component_bytes"]=Base.summarysize(Hd)+Base.summarysize(Hp)
        report["raw_times_irrep_matrix_allocated"]=false
        report["status"]="COMPONENTS_VALIDATED_PENDING_SOLVE"
        report["numerical_payload_format"]=2
        report["numerical_payload_contains_report"]=false
        report["numerical_payload_write_count"]=1
        metadata=Dict("format_version"=>2,"N"=>8,"L"=>2,"q1"=>0,"q2"=>0,"C"=>1,
            "X1"=>group.characters[1],"X2"=>group.characters[2],"X"=>group.characters[3],
            "target"=>target.name,"irrep_dimension"=>target.irrepdim,"C2_eigenvalue"=>target.c2,
            "rank"=>size(W,2),"compact_dimension"=>size(W,1),
            "components"=>["Hd","Hp"],"component_validation_passed"=>true,
            "report_location"=>"report.toml","report_is_independent_and_mutable"=>true)
        phase!(phases,memory,"numerical_payload_write_once") do
            save_payload_once(targetout;W,Hd,Hp,metadata)
        end
        update_report(targetout,report)
        A=ReducedAction(Hd,Hp,G);ishermitian(A) || error("small action must be exactly Hermitian")
        states=phase!(phases,memory,"small_H_lowest_eight") do
            lowest_states(A;nev=8,method=:iterative,tol=1e-9,atol=PHYSICAL_ATOL,
                          maxiter=1200,maxspace=160,orthogonalization=:block)
        end
        report["all_eight_energies"]=states.E
        report["small_absolute_residuals"]=states.info.absolute_residuals
        report["iterations"]=states.info.iterations;report["matvecs"]=states.info.matvecs
        report["solver_multiplicity_evidence"]=string(states.info.multiplicity_evidence)
        report["solver_phase_seconds"]=Dict(string(k)=>v for (k,v) in pairs(states.info.phase_seconds))
        phase!(phases,memory,"eigenvectors_original_space_H_backcheck") do
            z=zeros(size(W,1));yd=similar(z);yp=similar(z);raw=zeros(sector.dim);residuals=Float64[]
            for j in 1:8
                mul!(z,W,view(states.V,:,j));mul!(yd,Ad,z);mul!(yp,Ap,z)
                raw .= Ad.output .+ G.*Ap.output .- states.E[j].*Ad.input
                push!(residuals,norm(raw))
            end
            report["original_space_H_absolute_residuals"]=residuals
            maximum(residuals)<=PHYSICAL_ATOL || error("original-space eigenvector residual failed")
        end
        guards=[i for i in 7:8 if states.E[i]>states.E[6]+1e-8]
        isempty(guards) && error("eight states did not provide a strictly higher guard above the sixth state")
        report["target_energies"]=states.E[1:6];report["guard_energies"]=states.E[guards]
        x=randn(MersenneTwister(9+target.irrepdim),size(A,1));y=similar(x);mul!(y,A,x)
        phase!(phases,memory,"warm_Hv_measurement") do
            report["warm_Hv_seconds"]=(@elapsed for _ in 1:200;mul!(y,A,x);end)/200
            report["warm_Hv_allocated_bytes"]=@allocated mul!(y,A,x)
        end
        report["action_metrics"]=action_metrics(A)
        report["target_wall_seconds_excluding_shared_group"]=time()-started
        report["shared_group_wall_seconds"]=group_report["shared_group_wall_seconds"]
        report["maxrss_bytes"]=Sys.maxrss()
        report["status"]="PASS_N8_IRREP_LOWEST_SIX_WITH_GUARD"
        update_report(targetout,report)
        println("IRREP_COMPLETE $(target.name) rank=$(size(W,2)) energies=",report["target_energies"]);flush(stdout)
        report
    catch err
        report["status"]="FAILED";report["failure"]=sprint(showerror,err)
        report["target_wall_seconds_excluding_shared_group"]=time()-started;report["maxrss_bytes"]=Sys.maxrss()
        update_report(targetout,report)
        # A validated pre-solve cache, if present, remains on disk on solver failure.
        rethrow()
    end
end

"""Return only detached requested columns and the small complete eigenvalue list.
No view or returned closure retains the dense C2 input or full eigenvectors.
"""
@noinline function decompose_targets(C,group,phases,memory,report)
    c=phase!(phases,memory,"C2_stream_assembly") do;ExactLReduction.dense_columns(C);end
    defect=hermitian_defect(c);report["C2_hermiticity"]=defect
    defect<PHYSICAL_ATOL || error("C2 is not Hermitian")
    previous_blas=BLAS.get_num_threads()
    factor=try
        BLAS.set_num_threads(EIGEN_BLAS_THREADS)
        report["eigen_blas_threads"]=BLAS.get_num_threads()
        phase!(phases,memory,"C2_eigendecomposition") do;eigen!(Hermitian(c));end
    finally
        BLAS.set_num_threads(previous_blas)
    end
    report["post_eigen_blas_threads"]=BLAS.get_num_threads()
    minimum(factor.values)>-C2_ATOL || error("negative C2 eigenvalue")
    spectrum=copy(factor.values)
    selected=phase!(phases,memory,"select_and_check_target_columns") do
        map(group.targets) do target
            indices=findall(v->abs(v-target.c2)<C2_ATOL,spectrum)
            length(indices)>=8 || error("target $(target.name) rank $(length(indices)) is smaller than eight requested states")
            W=factor.vectors[:,indices] # detached copy, deliberately not a view
            orth=orthogonality_defect(W)
            orth<PHYSICAL_ATOL || error("selected W is not orthonormal")
            gap=minimum((abs(v-target.c2) for v in spectrum if abs(v-target.c2)>=C2_ATOL);init=Inf)
            isinf(gap) || gap>100C2_ATOL || error("unresolved C2 eigenspace separation")
            (target=target,W=W,orthogonality=orth,eigenvalues=spectrum[indices],gap=isinf(gap) ? -1.0 : gap)
        end
    end
    report["C2_spectrum"]=spectrum
    report["full_eigenvectors_payload_bytes_at_selection"]=sizeof(factor.vectors)
    report["dense_C2_input_payload_bytes_at_selection"]=sizeof(c)
    report["post_factor_selected_W_payload_bytes"]=sum(sizeof(s.W) for s in selected)
    report["post_factor_retained_spectral_payload_bytes"]=sizeof(spectrum)+sum(sizeof(s.eigenvalues) for s in selected)
    report["factor_release_scope"]="Function returns only detached target W copies and eigenvalues; input C2 and full eigenvectors become unreachable before target processing. Payload counts are not RSS."
    collect(selected)
end

function process_group(out,group,sector,shared,summary)
    STAGE_CONTEXT[]=group.name
    start=time();phases=Dict{String,Float64}();memory=Dict{String,Int}()
    report=Dict{String,Any}("group"=>group.name,"phases"=>phases,"stage_process_maxrss_bytes"=>memory,
        "X1"=>group.characters[1],"X2"=>group.characters[2],"X"=>group.characters[3],
        "targets"=>[t.name for t in group.targets],"C2_decomposition_count"=>1)
    U=phase!(phases,memory,"discrete_isometry") do
        SO5DQCP.compact_isometry(sector;C=1,X1=group.characters[1],X2=group.characters[2],X=group.characters[3])
    end
    report["compact_dimension"]=size(U,2);report["dense_C2_payload_bytes"]=8size(U,2)^2
    C=phase!(phases,memory,"C2_wrapper_setup") do
        IsometryAction(shared.C2,U)
    end
    selected=decompose_targets(C,group,phases,memory,report)
    phase!(phases,memory,"release_full_C2_factor") do
        GC.gc() # once at the function lifetime boundary, never per column
    end
    Ad,Ap=phase!(phases,memory,"component_wrapper_setup") do
        (SO5DQCP.CompactAction(shared.Hd,U),SO5DQCP.CompactAction(shared.Hp,U))
    end
    report["source_operators_shared_serially"]=true
    report["shared_group_wall_seconds"]=time()-start
    report["memory_scope"]="stage_process_maxrss_bytes is cumulative process high-water, not per-stage incremental RSS"
    write_toml(joinpath(out,group.name,"group.toml"),report)
    while !isempty(selected)
        item=popfirst!(selected);target=item.target
        target_report=process_target(out,target,group,sector,U,C,Ad,Ap,item,report)
        push!(summary["completed_targets"],Dict("target"=>target.name,"irrep_dimension"=>target.irrepdim,
            "rank"=>target_report["rank"],"target_energies"=>target_report["target_energies"],"report"=>joinpath(target.name,"report.toml")))
        write_toml(joinpath(out,"irreps.toml"),summary)
        item=nothing
    end
end

function main(out)
    start=time();summary=Dict{String,Any}("status"=>"RUNNING","N"=>8,"L"=>2,"coupling"=>G,
        "requested_irrep_dimensions"=>[1,5,14],"completed_targets"=>Any[],
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),"requested_eigen_blas_threads"=>EIGEN_BLAS_THREADS,
        "timing_scope"=>"Fresh source construction and first-use JIT included. Shared C2 costs are reported once per character group. External scheduler samples CPU and RSS.")
    write_toml(joinpath(out,"irreps.toml"),summary)
    try
        phases=Dict{String,Float64}();memory=Dict{String,Int}()
        summary["phases"]=phases;summary["stage_process_maxrss_bytes"]=memory
        STAGE_CONTEXT[]="source"
        sector=phase!(phases,memory,"exact_L_sector") do;SO5DQCP.build_sector(8;two_L=4);end
        summary["exact_L_sector_seconds"]=phases["exact_L_sector"];summary["exact_L_dimension"]=sector.dim
        rawC=phase!(phases,memory,"shared_C2_operator_setup") do;SO5DQCP.so5_casimir(sector;parallel=true);end
        rawHd,rawHp=phase!(phases,memory,"shared_component_operator_setup") do
            (SO5DQCP.BlockAction(sector,1.0,0.0;parallel=true),SO5DQCP.BlockAction(sector,0.0,1.0;parallel=true))
        end
        shared=(C2=rawC,Hd=rawHd,Hp=rawHp)
        summary["source_C2_construction_count"]=1;summary["source_component_construction_count"]=2
        for group in TARGET_GROUPS
            process_group(out,group,sector,shared,summary)
            GC.gc()
        end
        summary["status"]="PASS_THREE_REQUESTED_IRREPS"
    catch err
        summary["status"]="FAILED_PARTIAL_RESULTS_PRESERVED";summary["failure"]=sprint(showerror,err)
        summary["total_wall_seconds"]=time()-start;summary["maxrss_bytes"]=Sys.maxrss()
        write_toml(joinpath(out,"irreps.toml"),summary);rethrow()
    end
    summary["total_wall_seconds"]=time()-start;summary["maxrss_bytes"]=Sys.maxrss()
    write_toml(joinpath(out,"irreps.toml"),summary)
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==1 || error("Usage: run_irreps_n8.jl OUTPUT_DIRECTORY")
    main(ARGS[1])
end
