#!/usr/bin/env julia
include(joinpath(@__DIR__, "so5_g_scan.jl"))
using .ZhouGScan
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Random
using TOML

length(ARGS) == 1 || error("usage: check_so5_g_scan_small.jl OUTPUT.toml")
FuzzifiED.ElementType = Float64
records = Any[]
cache_stats = Any[]

for nm in (4, 6), cache_mib in (0, 256)
    targets = [ZhouGScan.GROUND, ZhouGScan.CURRENT, ZhouGScan.STRESS]
    prepared = prepare_scan(nm, targets; row_cache_mib=cache_mib)
    nn, dd, c2_terms = build_terms(nm)
    stats = copy(prepared.row_cache_stats)
    stats["N"] = nm
    push!(cache_stats, stats)
    if cache_mib > 0
        stats["hits"] > 0 || error("Row cache got no cross-pair hits at N=$nm")
        stats["builds"] < stats["direct_row_requests"] ||
            error("Row cache did not reduce row builds at N=$nm")
        stats["max_resident_bytes"] <= cache_mib * 1024^2 ||
            error("Row cache exceeded its budget at N=$nm")
    end
    for g in (0.90, 0.9437)
        ZhouGScan.set_g!(prepared, g)
        for (key, block) in sort(collect(prepared.blocks); by=first)
            cpd_direct = nn - g * dd
            direct_sgop = BuildSegOperators(block.h.cpspd.sgsp, cpd_direct)
            direct = BuildCompOperator(block.h.cpspd, cpd_direct, direct_sgop)
            direct_c2 = BuildCompOperator(block.c2.cpspd, c2_terms,
                                         BuildSegOperators(block.c2.cpspd.sgsp, c2_terms))
            Random.seed!(100 * nm + 10 * key[1] + key[2] + key[3])
            x = randn(block.h.cpspd.dim)
            y_affine = block.h * x
            y_direct = direct * x
            action_error = norm(y_affine - y_direct) / max(1.0, norm(y_direct))
            action_error < 1e-10 || error("Affine/direct action mismatch N=$nm g=$g block=$key: $action_error")
            yc_direct = direct_c2*x
            c2_action_error = norm(block.c2*x - yc_direct) /
                              max(1.0, norm(yc_direct))
            c2_action_error < 1e-10 ||
                error("Cached/direct C2 action mismatch N=$nm cache=$cache_mib block=$key")
            needed = filter(t -> (t.sa, t.sb, t.l) == key, targets)
            affine, _ = ZhouGScan.classify_block(block, needed; nev=8, max_nev=48)
            direct_block = ZhouGScan.PreparedBlock(key, direct, block.c2)
            rebuilt, _ = ZhouGScan.classify_block(direct_block, needed; nev=8, max_nev=48)
            for t in needed
                e_error = abs(affine[t.name]["energy"] - rebuilt[t.name]["energy"])
                c_error = abs(affine[t.name]["c2"] - rebuilt[t.name]["c2"])
                e_error < 1e-8 || error("Energy mismatch for $(t.name): $e_error")
                c_error < 1e-7 || error("SO(5) label mismatch for $(t.name): $c_error")
                push!(records, Dict("N" => nm, "g" => g, "block" => string(key),
                                    "cache_mib" => cache_mib,
                                    "target" => t.name, "dimension" => block.h.cpspd.dim,
                                    "action_relative_error" => action_error,
                                    "c2_action_relative_error" => c2_action_error,
                                    "energy_absolute_error" => e_error,
                                    "c2_absolute_error" => c_error,
                                    "energy" => affine[t.name]["energy"],
                                    "c2" => affine[t.name]["c2"],
                                    "h_residual" => affine[t.name]["h_residual"],
                                    "c2_residual" => affine[t.name]["c2_residual"]))
            end
        end
    end
end

open(ARGS[1], "w") do io
    TOML.print(io, Dict("source" => "Zhou pinned FuzzifiED 2.0.1",
                        "comparison" => "fixed-N affine update and bounded row cache vs direct pinned reconstruction",
                        "records" => records, "cache_stats" => cache_stats))
end
println("N=4/N=6 affine versus direct rebuild: ", length(records), " target records passed")
