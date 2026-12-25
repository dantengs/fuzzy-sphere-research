using TOML, Dates

# Read downloaded scalar result files only; never rebuild an operator or solve.
# Repeat after downloading batch_inner_c08/task_r0[123]_j*.toml to add that group.
stage = normpath(joinpath(@__DIR__, ".."))
input = joinpath(stage, "results", "cluster_n9")
expected_v = [-1.02, -0.99, -0.96, -0.945, -0.915, -0.90, -0.87, -0.84]
groups = ["outer_c01", "outer_c02", "outer_c04", "outer_c08"]
files(g) = isdir(joinpath(input,g)) ? sort(filter(f -> occursin(r"^task_r0[123]_j\d+\.toml$",basename(f)), readdir(joinpath(input,g);join=true))) : String[]
batch_files = files("batch_inner_c08")
batch_complete = length(batch_files) == 24
batch_complete && push!(groups,"batch_inner_c08")
issues = String[]
records = Dict{String,Any}[]
group_results = Dict{String,Any}()
for group in groups
    fs = files(group)
    length(fs)==24 || push!(issues,"$group: $(length(fs)) task files, expected 24")
    counts = Dict{Tuple{Int,Int},Int}()
    rows = Dict{String,Any}[]
    for file in fs
        d = TOML.parsefile(file)
        key = (Int(d["repetition"]),Int(d["job"]))
        counts[key] = get(counts,key,0)+1
        d["group"] = group; d["file"] = relpath(file,stage)
        if !(key[1] in 1:3 && key[2] in 1:8)
            push!(issues,"$(d["file"]): unexpected repetition/job")
            continue
        end
        d["N"]==9 || push!(issues,"$(d["file"]): N differs from 9")
        isapprox(d["V0"],expected_v[key[2]];atol=1e-14,rtol=0) || push!(issues,"$(d["file"]): V0/job mismatch")
        d["valid"] || push!(issues,"$(d["file"]): valid=false")
        if !(length(d["energies"])>=3 && length(d["absolute_residuals"])>=3 && length(d["relative_residuals"])>=3)
            push!(issues,"$(d["file"]): fewer than three energies/residuals")
            continue
        end
        all(isfinite,vcat(d["energies"],d["absolute_residuals"],d["relative_residuals"])) || push!(issues,"$(d["file"]): nonfinite spectrum/residual")
        d["sorted_energies"] = sort(d["energies"])[1:3]
        maximum(d["absolute_residuals"])<=1e-7 || push!(issues,"$(d["file"]): absolute residual exceeds 1e-7")
        maximum(d["relative_residuals"])<=1e-8 || push!(issues,"$(d["file"]): relative residual exceeds 1e-8")
        push!(rows,d);push!(records,d)
    end
    for r in 1:3,j in 1:8
        get(counts,(r,j),0)==1 || push!(issues,"$group repetition=$r job=$j: count $(get(counts,(r,j),0)), expected 1")
    end
    group_results[group] = Dict("tasks"=>length(rows),"all_valid"=>all(x->x["valid"],rows),
        "max_absolute_residual"=>maximum(maximum(x["absolute_residuals"]) for x in rows),
        "max_relative_residual"=>maximum(maximum(x["relative_residuals"]) for x in rows),
        "max_within_group_energy_spread"=>maximum(maximum(x["sorted_energies"][i] for x in rows if x["job"]==j)-minimum(x["sorted_energies"][i] for x in rows if x["job"]==j) for i in 1:3,j in 1:8))
end
comparisons = Dict{String,Any}[]
for j in 1:8
    rows = filter(x->x["job"]==j,records)
    lo=[minimum(x["sorted_energies"][i] for x in rows) for i in 1:3]
    hi=[maximum(x["sorted_energies"][i] for x in rows) for i in 1:3]
    push!(comparisons,Dict("V0"=>expected_v[j],"tasks"=>length(rows),"minimum_energies"=>lo,"maximum_energies"=>hi,
        "energy_spread"=>hi-lo,"max_energy_spread"=>maximum(hi-lo),
        "max_absolute_residual"=>maximum(maximum(x["absolute_residuals"]) for x in rows),
        "max_relative_residual"=>maximum(maximum(x["relative_residuals"]) for x in rows)))
end
spread=maximum(x["max_energy_spread"] for x in comparisons)
output=Dict("N"=>9,"created"=>string(now()),"input_root"=>relpath(input,stage),
    "groups_compared"=>groups,"total_tasks_compared"=>length(records),
    "batch_inner_status"=>batch_complete ? "included" : "pending; completed outer groups only",
    "batch_inner_downloaded_task_files"=>length(batch_files),
    "issues"=>issues,"task_grid_complete_and_valid"=>isempty(issues),
    "max_energy_spread"=>spread,"energy_agreement_at_1e_minus_8"=>spread<=1e-8,
    "max_absolute_residual"=>maximum(x["max_absolute_residual"] for x in comparisons),
    "max_relative_residual"=>maximum(x["max_relative_residual"] for x in comparisons),
    "absolute_residual_tolerance"=>1e-7,"relative_residual_tolerance"=>1e-8,
    "scope"=>"Compare the first three sorted compact-sector energies at identical V0 across repetitions and parallel configurations. Residuals are reported full compact-sector norms from task files, not independently recomputed actions. Agreement tests concurrency consistency; it does not prove missing-branch or degenerate-multiplicity completeness. No vectors downloaded, no solves repeated.",
    "groups"=>group_results,"parameters"=>comparisons)
output_path=joinpath(stage,"results","n9_parallel_consistency.toml")
open(io->TOML.print(io,output;sorted=true),output_path,"w")
println("tasks=$(length(records)) groups=$(length(groups)) max_energy_spread=$spread max_absolute_residual=$(output["max_absolute_residual"]) max_relative_residual=$(output["max_relative_residual"]) issues=$(length(issues)) batch=$(output["batch_inner_status"])")
foreach(println,issues)
println(output_path)
