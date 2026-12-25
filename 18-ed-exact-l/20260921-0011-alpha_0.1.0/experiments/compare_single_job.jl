using LinearAlgebra, Serialization, TOML

"""Equal-rank projector distance without constructing full-space projectors.

QR removes harmless normalization drift; residual products avoid cancellation
in 2r-2‖Q₀†Q₁‖² when the spaces almost coincide.
"""
function low_subspace_distance(reference, candidate; count=3)
    size(reference,1)==size(candidate,1) || throw(DimensionMismatch("state coordinates"))
    min(size(reference,2),size(candidate,2))>=count ||
        throw(ArgumentError("need $count saved low states on both sides"))
    function basis(V)
        A=Matrix(V[:,1:count])
        singular=svdvals(A)
        minimum(singular)>1e-12*maximum(singular) || error("rank-deficient low-state block")
        Matrix(qr(A).Q)[:,1:count]
    end
    Q0,Q1=basis(reference),basis(candidate)
    overlap=Q0'*Q1
    distance=sqrt(norm(Q1-Q0*overlap)^2+norm(Q0-Q1*overlap')^2)
    (;projector_distance=distance,principal_overlaps=svdvals(overlap))
end

function compare_single_job(root; repetitions=3)
    repetitions>=1 || throw(ArgumentError("positive repetition count required"))
    root=abspath(root); baseline_path=joinpath(root,"baseline_1")
    energy_tolerance=1e-6; probe_tolerance=1e-10; residual_tolerance=1e-7
    summaries=Dict{String,Any}(); summary_errors=Dict{String,String}()
    directories=sort(filter(p->isdir(p) && (startswith(basename(p),"baseline_") ||
        startswith(basename(p),"new_")),readdir(root;join=true)))
    # Keep empty benchmark cases visible; the shared prepare stage is not a solve.
    for directory in directories
        name=basename(directory); path=joinpath(directory,"summary.toml")
        if !isfile(path)
            summary_errors[name]="summary.toml missing"
        else
            try
                summaries[name]=TOML.parsefile(path)
            catch err
                summary_errors[name]="summary.toml unreadable: "*sprint(showerror,err)
            end
        end
    end
    baseline=get(summaries,"baseline_1",nothing)
    committed(summary)=isnothing(summary) ? 0 :
        min(Int(get(summary,"completed_solves",0)),length(get(summary,"runs",[])))
    cases=Dict{String,Any}[]
    for directory in directories
        name=basename(directory); summary=get(summaries,name,nothing)
        report=Dict{String,Any}("case"=>name,"status"=>"missing",
            "summary_committed_repetitions"=>committed(summary),"repetitions"=>Dict{String,Any}[])
        if haskey(summary_errors,name)
            report["reason"]=summary_errors[name]
        end
        compatible=!isnothing(baseline) && !isnothing(summary)
        if compatible
            fields=("model","N","sector","dimension","nev")
            different=[key for key in fields if get(summary,key,nothing)!=get(baseline,key,nothing)]
            if !isempty(different)
                compatible=false
                report["reason"]="baseline metadata differs: "*join(different,", ")
            end
        end
        if isnothing(baseline)
            report["reason"]="baseline_1 summary missing or unreadable"
        end
        probe_ok=false
        if compatible
            source_probe=joinpath(baseline_path,"probe.jls")
            case_probe=joinpath(directory,"probe.jls")
            if isfile(source_probe) && isfile(case_probe)
                try
                    a,b=deserialize(source_probe),deserialize(case_probe)
                    size(a.x)==size(b.x) && size(a.y)==size(b.y) ||
                        throw(DimensionMismatch("probe coordinates"))
                    all(isfinite,a.x) && all(isfinite,b.x) &&
                        all(isfinite,a.y) && all(isfinite,b.y) || error("nonfinite probe")
                    a.x==b.x || error("probe inputs differ; output comparison is not the same action test")
                    probe_error=norm(b.y-a.y)/max(norm(a.y),1.)
                    report["probe_relative_error"]=probe_error
                    report["probe_within_tolerance"]=probe_error<=probe_tolerance
                    probe_ok=true
                catch err
                    report["probe_status"]="unavailable"
                    report["probe_reason"]=sprint(showerror,err)
                end
            else
                report["probe_status"]="missing"
            end
        end
        for repetition in 1:max(repetitions,committed(summary))
            row=Dict{String,Any}("repetition"=>repetition,"status"=>"missing")
            file=joinpath(directory,"states_$repetition.jls")
            reference_file=joinpath(baseline_path,"states_$repetition.jls")
            if repetition>committed(summary)
                row["reason"]="repetition not committed in case summary"
            elseif !compatible
                row["reason"]="baseline metadata unavailable or incompatible"
            elseif repetition>committed(baseline)
                row["reason"]="matching baseline repetition not committed"
            elseif !isfile(file) || !isfile(reference_file)
                row["reason"]="case or baseline state artifact missing"
            else
                try
                    a,b=deserialize(reference_file),deserialize(file)
                    length(a.E)==length(b.E) || throw(DimensionMismatch("energy lists"))
                    all(isfinite,a.E) && all(isfinite,b.E) &&
                        all(isfinite,a.absolute_residuals) && all(isfinite,b.absolute_residuals) ||
                        error("nonfinite energy or residual")
                    ia,ib=sortperm(a.E),sortperm(b.E)
                    distance=low_subspace_distance(a.V[:,ia],b.V[:,ib])
                    energy_error=maximum(abs.(a.E[ia]-b.E[ib]))
                    row["energy_max_absolute_error"]=energy_error
                    row["energy_within_tolerance"]=energy_error<=energy_tolerance
                    row["low_state_count"]=3
                    row["projector_distance_frobenius"]=distance.projector_distance
                    row["principal_overlaps"]=distance.principal_overlaps
                    row["max_absolute_H_residual"]=maximum(b.absolute_residuals)
                    row["baseline_max_absolute_H_residual"]=maximum(a.absolute_residuals)
                    row["H_residual_within_tolerance"]=max(maximum(a.absolute_residuals),
                        maximum(b.absolute_residuals))<=residual_tolerance
                    row["status"]=row["energy_within_tolerance"] && row["H_residual_within_tolerance"] ?
                        "compared" : "exceeds_tolerance"
                catch err
                    row["status"]="unavailable"
                    row["reason"]=sprint(showerror,err)
                end
            end
            push!(report["repetitions"],row)
        end
        completed=all(r->r["status"] in ("compared","exceeds_tolerance"),report["repetitions"])
        if completed && probe_ok
            report["status"]=report["probe_within_tolerance"] &&
                all(r->r["energy_within_tolerance"] && r["H_residual_within_tolerance"],
                    report["repetitions"]) ? "compared" : "exceeds_tolerance"
        elseif committed(summary)>0
            report["status"]="partial"
        end
        push!(cases,report)
        compared=[r for r in report["repetitions"] if haskey(r,"energy_max_absolute_error")]
        if isempty(compared)
            println(name,": ",report["status"],"; no comparable committed repetitions")
        else
            println(name,": ",report["status"],"; probe=",get(report,"probe_relative_error","missing"),
                "; max ΔE=",maximum(r["energy_max_absolute_error"] for r in compared),
                "; max projector distance=",maximum(r["projector_distance_frobenius"] for r in compared),
                "; max |Hv-Ev|=",maximum(r["max_absolute_H_residual"] for r in compared))
        end
    end
    output=Dict{String,Any}("baseline"=>"baseline_1","expected_repetitions"=>repetitions,
        "energy_tolerance"=>energy_tolerance,"probe_tolerance"=>probe_tolerance,
        "absolute_H_residual_tolerance"=>residual_tolerance,
        "probe_error_definition"=>"norm(y-y_baseline)/max(norm(y_baseline),1), with exactly equal x",
        "subspace_definition"=>"Diagnostic Frobenius distance of rank-3 orthogonal projectors after QR; arbitrary internal phases/rotations do not matter. No acceptance threshold: the benchmark has no guard completeness evidence, so rank 3 may cut a degenerate cluster and yield different legitimate subspaces.",
        "scope"=>"Numerical comparisons of committed saved repetitions only. Iteration trajectories are not compared. H residuals are the saved full-action checks; this script does not reconstruct H. No data removed on disagreement.",
        "cases"=>cases)
    open(io->TOML.print(io,output;sorted=true),joinpath(root,"comparison.toml"),"w")
    output
end

if abspath(PROGRAM_FILE)==@__FILE__
    isempty(ARGS) && error("usage: compare_single_job.jl OUTPUT_ROOT [expected_repetitions=3]")
    compare_single_job(ARGS[1];repetitions=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 3)
end
