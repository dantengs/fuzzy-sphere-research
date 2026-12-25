#!/usr/bin/env julia
# Read-only physical and numerical audit of completed scan points.
using TOML
using Printf

length(ARGS) == 1 || error("usage: audit_so5_n11_g_points.jl SCAN_OUTPUT.toml")
scan = TOML.parsefile(ARGS[1])
scan["N"] == 11 && scan["mode"] == "paper_stress" ||
    error("Not the N=11 paper-stress scan")
get(scan, "status", "") in ("running", "complete") ||
    error("Scan is failed or has no accepted progress")

expected = Dict("(0, 0, 0)" => (1280172, "ground", 0.0),
                "(0, 1, 1)" => (6295212, "current", 3.0),
                "(0, 0, 2)" => (6235308, "stress", 0.0))
points = scan["points"]
isempty(points) && error("No completed g point")
println("status=", scan["status"], " completed_points=", length(points))
println("g\tF\tE0\tEJ\tET\tk0\tkJ\tkT\tmin_boundary_gap\tmax_target_rH\tmax_target_rC\tmax_window_rC\tmax_boundary_rH\tmin_overlap\tcontinuity")

for p in points
    windows = Dict(String(w["block"]) => w for w in p["windows"])
    Set(keys(windows)) == Set(keys(expected)) || error("Missing target block at g=$(p["g"])")
    states = p["states"]
    ks = Dict{String,Int}()
    gaps = Float64[]
    overlaps = Float64[]
    target_rh = Float64[]
    target_rc = Float64[]
    window_rc = Float64[]
    boundary_rh = Float64[]
    for (block, (dim, target_name, c2)) in expected
        w = windows[block]
        Int(w["dim"]) == dim || error("Wrong dimension $block at g=$(p["g"])")
        k = Int(w["returned_nev"])
        k >= Int(w["requested_nev"]) || error("Solver shortfall $block at g=$(p["g"])")
        Bool(w["boundary_cluster_closed"]) || error("Open cluster $block at g=$(p["g"])")
        gap = Float64(w["boundary_gap"])
        gap > Float64(w["boundary_gap_tolerance"]) ||
            error("Open boundary $block at g=$(p["g"])")
        Float64(w["boundary_h_residual"]) < 1e-6 ||
            error("Boundary H residual $block at g=$(p["g"])")
        length(w["energies"]) == k || error("Energy count mismatch $block")
        length(w["c2_values"]) == k || error("C2 count mismatch $block")
        length(w["c2_residuals"]) == k || error("C2 residual count mismatch $block")
        all(isfinite, Float64.(w["energies"])) || error("Nonfinite energies $block")
        all(isfinite, Float64.(w["c2_values"])) || error("Nonfinite C2 labels $block")
        maximum(Float64.(w["c2_residuals"])) < 1e-6 ||
            error("Unresolved C2 state in $block")
        row = states[target_name]
        abs(Float64(row["c2"]) - c2) < 1e-5 ||
            error("Wrong $target_name C2 at g=$(p["g"])")
        Float64(row["h_residual"]) < 1e-6 || error("$target_name H residual")
        Float64(row["c2_residual"]) < 1e-6 || error("$target_name C2 residual")
        index = Int(row["eigensolver_index"])
        1 <= index < k || error("$target_name at solved-window edge")
        abs(Float64(row["energy"]) - Float64(w["energies"][index])) < 1e-8 ||
            error("$target_name energy/index mismatch")
        overlap = Float64(get(row, "overlap_previous_evaluation", NaN))
        isfinite(overlap) && push!(overlaps, overlap)
        push!(target_rh, Float64(row["h_residual"]))
        push!(target_rc, Float64(row["c2_residual"]))
        push!(window_rc, maximum(Float64.(w["c2_residuals"])))
        push!(boundary_rh, Float64(w["boundary_h_residual"]))
        ks[target_name] = k
        push!(gaps, gap)
    end
    e0, ej, et = (Float64(states[name]["energy"]) for name in
                  ("ground", "current", "stress"))
    ej > e0 || error("Nonpositive current gap at g=$(p["g"])")
    f = 2 * (et-e0) / (ej-e0) - 3
    abs(f-Float64(p["objective"])) < 1e-9 || error("Wrong paper objective")
    low_warning = any(occursin("Low overlap", String(w)) for w in p["warnings"])
    continuity = low_warning || any(x < 0.7 for x in overlaps) ? "REVIEW" :
                 isempty(overlaps) ? "UNMEASURED" : "PASS"
    @printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%d\t%d\t%d\t%.9g\t%.9g\t%.9g\t%.9g\t%.9g\t%.9g\t%s\n",
            Float64(p["g"]), f, e0, ej, et, ks["ground"], ks["current"],
            ks["stress"], minimum(gaps), maximum(target_rh), maximum(target_rc),
            maximum(window_rc), maximum(boundary_rh),
            isempty(overlaps) ? NaN : minimum(overlaps),
            continuity)
end

for a in 1:length(points), b in a+1:length(points)
    fa, fb = Float64(points[a]["objective"]), Float64(points[b]["objective"])
    if sign(fa) != sign(fb)
        ga, gb = Float64(points[a]["g"]), Float64(points[b]["g"])
        @printf("bracket=%.17g,%.17g F=%.17g,%.17g\n", ga, gb, fa, fb)
    end
end
