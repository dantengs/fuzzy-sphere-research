#!/usr/bin/env julia
# All 18 saved integer-segment blocks, Γ² local-density reduced elements.
# Only finite-size reduced matrix elements are produced here.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true
const N = 11
const G_STAR = 0.9753477137817606
const R2 = 11.0
const EXPECTED_COMP_SHA = "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const EXPECTED_RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const CSV_HEADER = "source_pair,target_pair,rank,source_L,target_L,source_index,target_index,source_energy,target_energy,source_C2,target_C2,source_H_residual,target_H_residual,source_C2_residual,target_C2_residual,source_norm,target_norm,observable_radius_squared,reduced_matrix_element,source_payload_sha256,target_payload_sha256,interpretation"
const PARITY_HEADER = "N,pair,L,index,energy,C2,H_residual,C2_residual,exchange_expectation,exchange_residual"
const STATUS = "finite_size_reduced_matrix_element_not_CFT_OPE"
sha(path) = bytes2hex(open(sha256, path))

function checked_payload(path)
    isdir(path) || error("missing checkpoint: $path")
    payload = joinpath(path, "payload.jls")
    sha(payload) == strip(read(joinpath(path, "sha256.txt"), String)) ||
        error("checkpoint SHA mismatch: $path")
    open(deserialize, payload)
end

function checked_eig(root, sa, sb, ell, runmeta, dim)
    key = "s$(sa)_s$(sb)_L$(ell)"
    eigpath = joinpath(root, "blocks", key, "eig.ckpt")
    metaeig = (run=runmeta, stage="eig", si=sa, sj=sb, l=ell, dim=dim)
    indexpath = joinpath(eigpath, "index.jls")
    sha(indexpath) == strip(read(joinpath(eigpath, "index.sha256.txt"), String)) ||
        error("index SHA mismatch: $key")
    index = open(deserialize, indexpath)
    saved = checked_payload(eigpath)
    index.meta == metaeig && saved.meta == metaeig || error("eig metadata mismatch: $key")
    index.dim == dim && saved.dim == dim || error("eig dimension mismatch: $key")
    saved.energy == index.energy && size(saved.vectors) == index.vector_shape ||
        error("index/eig disagreement: $key")
    saved.vectors isa Matrix{Float64} && all(isfinite, saved.vectors) ||
        error("invalid vectors: $key")
    size(saved.vectors, 1) == dim || error("vector dimension mismatch: $key")
    40 <= length(saved.energy) <= 44 || error("unexpected returned state count: $key")
    result = checked_payload(joinpath(root, "blocks", key, "result_h.ckpt"))
    result.meta == (run=runmeta, stage="result", si=sa, sj=sb, l=ell, check_h=true) ||
        error("result metadata mismatch: $key")
    length(result.rows) == length(saved.energy) || error("result row count mismatch: $key")
    for (i, row) in enumerate(result.rows)
        row.energy == saved.energy[i] || error("energy mismatch: $key/$i")
        abs(row.norm - 1) <= 1e-6 || error("norm gate: $key/$i")
        row.rc <= 1e-6 && row.rh <= 1e-6 || error("H/C2 residual gate: $key/$i")
    end
    return (saved=saved, rows=result.rows, sha=sha(joinpath(eigpath, "payload.jls")))
end

function atomic_text(path, body)
    mkpath(dirname(path))
    isfile(path) && error("refuse overwrite: $path")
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

function verify_or_finish_edge(path, expected_rows)
    isfile(path) || return false
    lines = countlines(path)
    lines == expected_rows + 1 || error("incomplete edge CSV $path: $lines lines")
    open(path) do io
        readline(io) == CSV_HEADER || error("edge CSV header mismatch: $path")
    end
    hashpath = path * ".sha256"
    digest = sha(path)
    if isfile(hashpath)
        strip(read(hashpath, String)) == digest || error("edge SHA mismatch: $path")
    else
        atomic_text(hashpath, digest * "\n")
    end
    true
end

function save_equal_pair_parity(out, pair, spaces, states)
    path = joinpath(out, "parity_n11_$(pair).csv")
    expected = sum(length(states[ell].saved.energy) for ell in 0:2)
    if isfile(path)
        countlines(path) == expected + 1 || error("parity row count mismatch: $path")
        open(path) do io
            readline(io) == PARITY_HEADER || error("parity header mismatch: $path")
        end
        hashpath = path * ".sha256"
        digest = sha(path)
        if isfile(hashpath)
            strip(read(hashpath, String)) == digest || error("parity SHA mismatch: $path")
        else
            atomic_text(hashpath, digest * "\n")
        end
        return
    end
    io = IOBuffer()
    println(io, PARITY_HEADER)
    for ell in 0:2
        block = states[ell]
        for i in eachindex(block.saved.energy)
            v = block.saved.vectors[:,i]
            pv = PermFirstSecondSegs(spaces[ell], v)
            p = dot(v,pv)
            residual = norm(pv-p*v)
            isfinite(p) && isfinite(residual) && abs(p) <= 1+1e-6 ||
                error("invalid segment parity data: $pair L=$ell state=$i")
            row = block.rows[i]
            @printf(io, "%d,%s,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                N, pair, ell, i, block.saved.energy[i], row.c2, row.rh, row.rc,
                p, residual)
        end
    end
    atomic_text(path, String(take!(io)))
    atomic_text(path * ".sha256", sha(path) * "\n")
    println("PARITY_SAVED pair=$pair rows=$expected sha=$(sha(path))")
    flush(stdout)
end

function selected_pair(text)
    m = match(r"^s([0-2])_s([0-2])$", text)
    m === nothing && error("bad pair key: $text")
    sa, sb = parse(Int, m[1]), parse(Int, m[2])
    sa <= sb || error("wrong pair order")
    (sa, sb)
end

function density_cpd(rank)
    mode = AngModes(GetDensityObs(N, 2, Matrix{Int}(I, 2, 2); norm_r2=R2))
    part = FilterL2(mode, rank)
    SingleSegCouple(2, 1, part, 2rank, [0,0,0]) -
        SingleSegCouple(2, 2, part, 2rank, [0,0,0])
end

function valid_edges(rank)
    [(li, lf) for li in 0:2 for lf in li:2 if abs(lf-li) <= rank <= li+lf]
end

function main(args)
    length(args) == 4 || error("usage: n11_density_atlas.jl CHECKPOINT_ROOT OUTPUT_ROOT PAIR WORKERS")
    root, out = abspath(args[1]), abspath(args[2])
    pair, workers = args[3], parse(Int, args[4])
    sa, sb = selected_pair(pair)
    1 <= workers <= Threads.nthreads() || error("invalid worker count")
    FuzzifiED.NumThreads = workers
    comp_source = joinpath(dirname(pathof(FuzzifiED)), "so3lver", "core", "comp_operator.jl")
    sha(comp_source) == EXPECTED_COMP_SHA || error("frozen CompOperator source mismatch")
    runner = joinpath(dirname(dirname(root)), "scripts", "run_so5_resume.jl")
    isfile(runner) && sha(runner) != EXPECTED_RUNNER_SHA && error("runner SHA mismatch")
    run = checked_payload(joinpath(root, "run.ckpt"))
    runmeta = run.meta
    runmeta.nm == N && runmeta.g == G_STAR &&
        runmeta.runner_sha == EXPECTED_RUNNER_SHA || error("wrong run metadata")
    segments = checked_payload(joinpath(root, "segment_spaces.ckpt"))
    segments.meta.nm == N && segments.meta.package_sha == runmeta.package_sha ||
        error("segment checkpoint mismatch")
    sgsp = segments.spaces
    spaces = Dict(ell => BuildCompSpace([sgsp[sa+1], sgsp[sb+1]], [2N,0,0], 2ell) for ell in 0:2)
    states = Dict(ell => checked_eig(root, sa, sb, ell, runmeta, spaces[ell].dim) for ell in 0:2)
    dims = join([spaces[i].dim for i in 0:2], ",")
    counts = join([length(states[i].saved.energy) for i in 0:2], ",")
    println("PAIR_INPUT pair=$pair dims=$dims k=$counts")
    flush(stdout)
    sa == sb && save_equal_pair_parity(out, pair, spaces, states)
    edge_count = 0
    row_count = 0
    for rank in 0:4
        edges = valid_edges(rank)
        todo = [(li,lf) for (li,lf) in edges if !verify_or_finish_edge(
            joinpath(out, "edges", "$(pair)_r$(rank)_L$(li)_L$(lf).csv"),
            length(states[li].saved.energy) * length(states[lf].saved.energy))]
        if isempty(todo)
            println("RANK_REUSED pair=$pair rank=$rank edges=$(length(edges))")
            edge_count += length(edges)
            row_count += sum(length(states[li].saved.energy)*length(states[lf].saved.energy) for (li,lf) in edges)
            continue
        end
        cpd = density_cpd(rank)
        segops = BuildSegOperators([sgsp[sa+1], sgsp[sb+1]], cpd; num_th=workers)
        for (li,lf) in todo
            source, target = states[li], states[lf]
            op = BuildCompOperator(spaces[li], spaces[lf], cpd, segops, 2rank; disp_std=false)
            io = IOBuffer()
            println(io, CSV_HEADER)
            for i in eachindex(source.saved.energy)
                image = op * source.saved.vectors[:, i]
                for j in eachindex(target.saved.energy)
                    value = dot(target.saved.vectors[:, j], image)
                    isfinite(value) || error("nonfinite matrix element pair=$pair rank=$rank $li->$lf $i->$j")
                    @printf(io, "%s,%s,%d,%d,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%s,%s,%s\n",
                        pair, pair, rank, li, lf, i, j,
                        source.saved.energy[i], target.saved.energy[j],
                        source.rows[i].c2, target.rows[j].c2,
                        source.rows[i].rh, target.rows[j].rh,
                        source.rows[i].rc, target.rows[j].rc,
                        source.rows[i].norm, target.rows[j].norm,
                        R2, value, source.sha, target.sha, STATUS)
                end
            end
            edge = joinpath(out, "edges", "$(pair)_r$(rank)_L$(li)_L$(lf).csv")
            atomic_text(edge, String(take!(io)))
            verify_or_finish_edge(edge, length(source.saved.energy)*length(target.saved.energy))
            println("SAVED pair=$pair rank=$rank L=$li->$lf rows=$(length(source.saved.energy)*length(target.saved.energy)) sha=$(sha(edge))")
            flush(stdout)
            op = nothing
            GC.gc()
        end
        edge_count += length(edges)
        row_count += sum(length(states[li].saved.energy)*length(states[lf].saved.energy) for (li,lf) in edges)
        segops = nothing
        cpd = nothing
        GC.gc()
    end
    edge_count == 14 || error("pair edge count mismatch: $edge_count")
    receipt = "pair=$pair\nedge_count=$edge_count\nrow_count=$row_count\nn=$N\ng=$G_STAR\nradius_squared=$R2\nscript_sha256=$(sha(@__FILE__))\nstatus=$STATUS\n"
    done = joinpath(out, pair * ".SUCCESS")
    if isfile(done)
        read(done, String) == receipt || error("success receipt mismatch")
    else
        atomic_text(done, receipt)
    end
    println("PAIR_COMPLETE pair=$pair edges=$edge_count rows=$row_count")
end

main(ARGS)
