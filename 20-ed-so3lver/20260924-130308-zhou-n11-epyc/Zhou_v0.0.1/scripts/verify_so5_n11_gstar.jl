#!/usr/bin/env julia
# Print g only after a completed scan and separate continuity receipt pass.
using TOML
using SHA
using Printf

length(ARGS) == 1 || error("usage: verify_so5_n11_gstar.jl APPROVED_GSTAR.toml")
approval = TOML.parsefile(ARGS[1])
approval["N"] == 11 || error("The approved coupling is not for N=11")
approval["continuity_verified"] === true || error("SO(5) branch continuity was not approved")
g = Float64(approval["g"])
isfinite(g) || error("Nonfinite approved coupling")
scan_path = String(approval["scan_output"])
starts_with = "/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/results/"
startswith(scan_path, starts_with) || error("Unexpected N=11 scan location")
continuity_path = String(approval["continuity_evidence"])
isfile(scan_path) && isfile(continuity_path) || error("Missing scan or continuity evidence")
sha_file(path) = bytes2hex(open(sha256, path))
sha_file(scan_path) == lowercase(String(approval["scan_output_sha256"])) ||
    error("Scan output changed after coupling approval")
sha_file(continuity_path) == lowercase(String(approval["continuity_evidence_sha256"])) ||
    error("Continuity evidence changed after coupling approval")

scan = TOML.parsefile(scan_path)
scan["N"] == 11 && scan["status"] == "complete" &&
    scan["mode"] == "paper_stress" || error("Unaccepted N=11 physical scan")
get(scan, "experimental", false) === true || error("Unexpected scan provenance")
points = scan["points"]
matches = filter(point -> bitstring(Float64(point["g"])) == bitstring(g), points)
length(matches) == 1 || error("Approved g must be a uniquely completed scan point")
point = only(matches)
abs(Float64(point["objective"])) <= 1e-4 ||
    error("Paper F(g) has not reached 1e-4")

dimensions = Dict("(0, 0, 0)" => 1280172,
                  "(0, 0, 2)" => 6235308,
                  "(0, 1, 1)" => 6295212)
windows = Dict(String(w["block"]) => w for w in point["windows"])
Set(keys(windows)) == Set(keys(dimensions)) || error("Scan did not cover the three anchors")
for (name, dim) in dimensions
    w = windows[name]
    Int(w["dim"]) == dim || error("Wrong N=11 scan dimension in $name")
    Int(w["returned_nev"]) >= Int(w["requested_nev"]) ||
        error("Eigensolver shortfall in $name")
    Bool(w["boundary_cluster_closed"]) || error("Open boundary in $name")
    Float64(w["boundary_gap"]) > Float64(w["boundary_gap_tolerance"]) ||
        error("Boundary energy cluster open in $name")
    Float64(w["boundary_h_residual"]) <= 1e-6 ||
        error("Boundary H residual in $name")
end

states = point["states"]
anchors = (("ground", "(0, 0, 0)", 0.0),
           ("current", "(0, 1, 1)", 3.0),
           ("stress", "(0, 0, 2)", 0.0))
for (name, block, c2) in anchors
    state = states[name]
    abs(Float64(state["c2"]) - c2) < 1e-5 || error("Wrong $name C2 label")
    Float64(state["h_residual"]) < 1e-6 || error("Bad $name H residual")
    Float64(state["c2_residual"]) < 1e-6 || error("Bad $name C2 residual")
    index = Int(state["eigensolver_index"])
    w = windows[block]
    1 <= index <= Int(w["returned_nev"]) || error("$name outside solved window")
    abs(Float64(state["energy"]) - Float64(w["energies"][index])) < 1e-8 ||
        error("$name energy differs from window")
    overlap = Float64(get(state, "overlap_previous_evaluation", NaN))
    if isfinite(overlap)
        overlap >= 0.7 || error("Low overlap for $name at g=$g")
    end
end

e0, ej, et = (Float64(states[name]["energy"]) for name in
               ("ground", "current", "stress"))
ej > e0 || error("Nonpositive current gap")
physical_f = 2 * (et - e0) / (ej - e0) - 3
abs(physical_f - Float64(point["objective"])) <= 1e-9 ||
    error("Stored objective differs from paper F(g)")
any(occursin("Low overlap", String(w)) for w in get(point, "warnings", [])) &&
    error("Selected point has a low-overlap warning")
@printf("%.17g\n", g)
