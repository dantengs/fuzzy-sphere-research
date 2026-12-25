#!/usr/bin/env julia
# SO(5) vector-density reduced matrix elements from the frozen two-segment basis.
# Output is deliberately labelled "reduced_matrix_element" until the 2pt,
# SO(5) Clebsch, and primary-state gates are performed.

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

const EXPECTED_COMP_SHA = "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const EXPECTED_RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
sha(path) = bytes2hex(open(sha256, path))

function checked_payload(path)
    isdir(path) || error("checkpoint missing: $path")
    payload_path = joinpath(path, "payload.jls")
    sha(payload_path) == strip(read(joinpath(path, "sha256.txt"), String)) ||
        error("payload SHA mismatch: $path")
    open(deserialize, payload_path)
end

function checked_eig(root, sa, sb, ell, runmeta, expected_dim)
    key = "s$(sa)_s$(sb)_L$(ell)"
    path = joinpath(root, "blocks", key, "eig.ckpt")
    expected = (run=runmeta, stage="eig", si=sa, sj=sb, l=ell, dim=expected_dim)
    index_path = joinpath(path, "index.jls")
    sha(index_path) == strip(read(joinpath(path, "index.sha256.txt"), String)) ||
        error("index SHA mismatch: $key")
    index = open(deserialize, index_path)
    index.meta == expected && index.dim == expected_dim || error("index identity mismatch: $key")
    saved = checked_payload(path)
    saved.meta == expected && saved.dim == expected_dim || error("payload identity mismatch: $key")
    saved.energy == index.energy && size(saved.vectors) == index.vector_shape ||
        error("payload/index disagreement: $key")
    saved.vectors isa Matrix{Float64} && all(isfinite, saved.vectors) ||
        error("invalid state vectors: $key")
    result = checked_payload(joinpath(root, "blocks", key, "result_h.ckpt"))
    result.meta == (run=runmeta, stage="result", si=sa, sj=sb, l=ell, check_h=true) ||
        error("result identity mismatch: $key")
    length(result.rows) == length(saved.energy) || error("result/eig count mismatch: $key")
    for (i, row) in enumerate(result.rows)
        row.energy == saved.energy[i] || error("result/eig energy mismatch: $key")
        abs(row.norm - 1) <= 1e-6 || error("state norm gate failed: $key/$i")
        row.rc <= 1e-6 && row.rh <= 1e-6 || error("H/C2 residual gate failed: $key/$i")
    end
    return (saved=saved, rows=result.rows, sha=sha(joinpath(path, "payload.jls")))
end

function write_atomic(path, body)
    mkpath(dirname(path))
    isfile(path) && error("refusing to overwrite $path")
    temp, io = mktemp(dirname(path); cleanup=false)
    try
        write(io, body)
        flush(io)
        close(io)
        mv(temp, path; force=false)
    finally
        isopen(io) && close(io)
        isfile(temp) && rm(temp; force=true)
    end
end

function density_mode(nm, radius_squared)
    # GetDensityMod uses a CG-normalized mode convention for interactions.
    # Paper OPE matrix elements use the local spherical observable convention.
    # SO3lver's AngModes(obs) preserves each GetDensityObs component exactly.
    return AngModes(GetDensityObs(nm, 2, Matrix{Int}(I, 2, 2);
        norm_r2=radius_squared))
end

function density_cpd(n, rank)
    part = FilterL2(n, rank)
    q = [0, 0, 0]
    SingleSegCouple(2, 1, part, 2rank, q) -
        SingleSegCouple(2, 2, part, 2rank, q)
end

function selected_pair(text)
    m = match(r"^s([0-2])_s([0-2])$", text)
    m === nothing && error("pair must be sA_sB with 0<=sA<=sB<=2")
    sa, sb = parse(Int, m[1]), parse(Int, m[2])
    sa <= sb || error("only the frozen representative pair order is stored")
    sa, sb
end

function main(args)
    length(args) == 6 || error("usage: ope_density_probe.jl N checkpoint-root output-root sA_sB rank threads")
    nm = parse(Int, args[1]); root = abspath(args[2]); out = abspath(args[3])
    sa, sb = selected_pair(args[4]); rank = parse(Int, args[5]); nth = parse(Int, args[6])
    0 <= rank <= 4 && nth >= 1 || error("invalid rank or thread count")
    radius_squared = parse(Float64, get(ENV, "OPE_OBS_RADIUS_SQUARED", "1.0"))
    isfinite(radius_squared) && radius_squared > 0 || error("invalid observable R²")
    FuzzifiED.NumThreads = nth
    comp_source = joinpath(dirname(pathof(FuzzifiED)), "so3lver", "core", "comp_operator.jl")
    sha(comp_source) == EXPECTED_COMP_SHA || error("loaded CompOperator source differs from freeze")
    runner = joinpath(dirname(dirname(root)), "scripts", "run_so5_resume.jl")
    isfile(runner) && sha(runner) != EXPECTED_RUNNER_SHA &&
        error("runner differs from freeze")
    run = checked_payload(joinpath(root, "run.ckpt"))
    runmeta = run.meta
    runmeta.nm == nm && runmeta.g == 0.9437 || error("wrong model/checkpoint point")
    runmeta.runner_sha == EXPECTED_RUNNER_SHA || error("wrong checkpoint runner")
    segments = checked_payload(joinpath(root, "segment_spaces.ckpt"))
    segments.meta.nm == nm && segments.meta.package_sha == runmeta.package_sha ||
        error("segment/checkpoint source mismatch")
    sgsp = segments.spaces
    spaces = Dict{Int,Any}()
    for ell in 0:2
        spaces[ell] = BuildCompSpace([sgsp[sa+1], sgsp[sb+1]], [2nm, 0, 0], 2ell)
    end
    n = density_mode(nm, radius_squared)
    cpd = density_cpd(n, rank)
    # One set of segment reduced blocks is reused across all allowed L edges.
    segops = BuildSegOperators([sgsp[sa+1], sgsp[sb+1]], cpd; num_th=nth)
    for li in 0:2, lf in li:2
        abs(lf-li) <= rank <= li+lf || continue
        src = spaces[li]; dst = spaces[lf]
        src.dim == 0 && continue
        dst.dim == 0 && continue
        isdir(joinpath(root, "blocks", "s$(sa)_s$(sb)_L$(li)", "eig.ckpt")) || continue
        isdir(joinpath(root, "blocks", "s$(sa)_s$(sb)_L$(lf)", "eig.ckpt")) || continue
        edge = "$(args[4])_r$(rank)_L$(li)_L$(lf)"
        output_path = joinpath(out, "edges", edge * ".csv")
        isfile(output_path) && (println("SKIP $edge"); continue)
        a = checked_eig(root, sa, sb, li, runmeta, src.dim)
        b = li == lf ? a : checked_eig(root, sa, sb, lf, runmeta, dst.dim)
        op = BuildCompOperator(src, dst, cpd, segops, 2rank; disp_std=false)
        io = IOBuffer()
        println(io, "source_pair,target_pair,rank,source_L,target_L,source_index,target_index,source_energy,target_energy,source_C2,target_C2,source_H_residual,target_H_residual,source_C2_residual,target_C2_residual,source_norm,target_norm,observable_radius_squared,reduced_matrix_element,source_payload_sha256,target_payload_sha256,interpretation")
        for i in eachindex(a.saved.energy)
            image = op * a.saved.vectors[:, i]
            for j in eachindex(b.saved.energy)
                value = dot(b.saved.vectors[:, j], image)
                @printf(io, "%s,%s,%d,%d,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%s,%s,%s\n",
                    args[4], args[4], rank, li, lf, i, j,
                    a.saved.energy[i], b.saved.energy[j], a.rows[i].c2,
                    b.rows[j].c2, a.rows[i].rh, b.rows[j].rh,
                    a.rows[i].rc, b.rows[j].rc, a.rows[i].norm,
                    b.rows[j].norm, radius_squared, value, a.sha, b.sha,
                    "finite_size_reduced_matrix_element_not_CFT_OPE")
            end
        end
        write_atomic(output_path, String(take!(io)))
        println("SAVED $edge")
        flush(stdout)
        a = nothing; b = nothing; op = nothing
        GC.gc()
    end
end

main(ARGS)
