# Restartable version of the upstream SO(5) spectrum example. The Hamiltonian
# expressions are unchanged. The global Casimir's inter-segment density
# coefficient corrects the even-N phase of the upstream example.
# Invoke with: N g nev checkpoint_dir [lmax] [tol].

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using SHA
using Serialization
using Printf

FuzzifiED.ElementType = Float64

const FORMAT = "zhou-so5-block-v2-c2-phase"
const ORIGINAL_C2_THRESHOLD = eps(Float32)
const CACHE_HELPER = joinpath(@__DIR__, "segment_operator_row_cache.jl")
isfile(CACHE_HELPER) && include(CACHE_HELPER)
const C2_PHASE_HELPER = joinpath(@__DIR__, "so5_c2_density_phase.jl")
isfile(C2_PHASE_HELPER) || error("SO5 Casimir density-phase helper is missing")
include(C2_PHASE_HELPER)

function memory_kib()
    path = "/proc/self/status"
    isfile(path) || return ("NA", "NA")
    status = read(path, String)
    rss = match(r"(?m)^VmRSS:\s*(\d+)\s+kB", status)
    hwm = match(r"(?m)^VmHWM:\s*(\d+)\s+kB", status)
    (rss === nothing ? "NA" : rss[1], hwm === nothing ? "NA" : hwm[1])
end

function stage_event(root, meta, stage, phase, seconds=0.0;
                     si=-1, sj=-1, l=-1, detail="")
    path = joinpath(root, "stages.tsv")
    rss, hwm = memory_kib()
    clean_detail = replace(string(detail), r"[\t\r\n]" => " ")
    first_write = !isfile(path)
    open(path, "a") do io
        first_write && println(io, "unix_time\trun_id\tstage\tphase\tN\tg\tsA\tsB\tL\twall_s\tVmRSS_kib\tVmHWM_kib\tdetail")
        @printf(io, "%.3f\t%s\t%s\t%s\t%d\t%.17g\t%d\t%d\t%d\t%.6f\t%s\t%s\t%s\n",
                time(), get(ENV, "SLURM_JOB_ID", "local") * "-" * string(getpid()),
                stage, phase, meta.nm, meta.g, si, sj, l, seconds, rss, hwm, clean_detail)
        flush(io)
    end
    nothing
end

function timed_stage(f, root, meta, stage; si=-1, sj=-1, l=-1, detail="")
    started = time()
    stage_event(root, meta, stage, "begin"; si, sj, l, detail)
    try
        value = f()
        stage_event(root, meta, stage, "done", time() - started; si, sj, l, detail)
        return value
    catch err
        stage_event(root, meta, stage, "error", time() - started;
                    si, sj, l, detail=sprint(showerror, err))
        rethrow()
    end
end

function sha_file(path)
    open(path, "r") do io
        bytes2hex(sha256(io))
    end
end

function source_tree_sha(root)
    files = String[]
    for (dir, _, names) in walkdir(root)
        append!(files, joinpath(dir, name) for name in names if endswith(name, ".jl"))
    end
    sort!(files)
    bytes2hex(sha256(join((relpath(f, root) * ":" * sha_file(f) for f in files), "\n")))
end

function atomically_save(path, payload; index=nothing)
    ispath(path) && error("Refusing to overwrite existing checkpoint: $path")
    mkpath(dirname(path))
    tmp = mktempdir(dirname(path); prefix=".pending-")
    try
        data = joinpath(tmp, "payload.jls")
        open(data, "w") do io
            serialize(io, payload)
            flush(io)
        end
        write(joinpath(tmp, "sha256.txt"), sha_file(data) * "\n")
        if index !== nothing
            index_file = joinpath(tmp, "index.jls")
            open(index_file, "w") do io
                serialize(io, index)
            end
            write(joinpath(tmp, "index.sha256.txt"), sha_file(index_file) * "\n")
        end
        mv(tmp, path)
    finally
        ispath(tmp) && rm(tmp; recursive=true, force=true)
    end
    nothing
end

function checked_eig_index(path, expected, dim, nev)
    isdir(path) || error("Missing eigensystem checkpoint: $path")
    data = joinpath(path, "payload.jls")
    idx = joinpath(path, "index.jls")
    (isfile(data) && isfile(idx)) || error("Incomplete eigensystem checkpoint: $path")
    strip(read(joinpath(path, "sha256.txt"), String)) == sha_file(data) ||
        error("Eigensystem checksum mismatch: $path")
    strip(read(joinpath(path, "index.sha256.txt"), String)) == sha_file(idx) ||
        error("Eigensystem index checksum mismatch: $path")
    index = open(deserialize, idx)
    index.meta == expected && index.dim == dim || error("Eigensystem metadata/dimension mismatch: $path")
    index.energy isa Vector{Float64} && all(isfinite, index.energy) || error("Invalid eigensystem energy index")
    1 <= length(index.energy) <= dim && index.vector_shape == (dim, length(index.energy)) ||
        error("Invalid eigensystem vector shape index")
    index.vector_type == "Float64" || error("Invalid eigensystem vector type index")
    index
end

function checked_load(path, expected; validator=(_ -> nothing))
    isdir(path) || error("Checkpoint is missing or incomplete: $path")
    data = joinpath(path, "payload.jls")
    digest = joinpath(path, "sha256.txt")
    (isfile(data) && isfile(digest)) || error("Incomplete checkpoint: $path")
    strip(read(digest, String)) == sha_file(data) || error("Checksum mismatch: $path")
    payload = open(deserialize, data)
    payload isa NamedTuple || error("Invalid checkpoint payload: $path")
    haskey(payload, :meta) || error("Checkpoint lacks metadata: $path")
    payload.meta == expected || error("Checkpoint metadata mismatch: $path")
    validator(payload)
    payload
end

function atomic_text(path, body)
    mkpath(dirname(path))
    tmp = tempname(dirname(path))
    try
        write(tmp, body)
        mv(tmp, path; force=true)
    finally
        ispath(tmp) && rm(tmp; force=true)
    end
end

function parse_settings(args)
    length(args) in (4, 5, 6) || error("Usage: run_so5_resume.jl N g nev checkpoint_dir [lmax] [tol]")
    nm = parse(Int, args[1])
    g = parse(Float64, args[2])
    nev = parse(Int, args[3])
    root = abspath(args[4])
    lmax = length(args) >= 5 ? parse(Int, args[5]) : 2
    tol = length(args) >= 6 ? parse(Float64, args[6]) : 1e-8
    nm >= 2 && nev >= 1 && lmax >= 0 && isfinite(g) && isfinite(tol) && tol > 0 || error("Invalid settings")
    archive = get(ENV, "ZHOU_UPSTREAM_ARCHIVE",
                  normpath(joinpath(@__DIR__, "..", "upstream", "FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz")))
    isfile(archive) || error("Pinned upstream archive missing: $archive")
    source_sha = sha_file(archive)
    source_sha == "f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8" ||
        error("Pinned upstream archive SHA-256 mismatch")
    # Fingerprint the package actually loaded by Julia's active project. This
    # deliberately distinguishes upstream and optimized matvec implementations.
    package_src = dirname(pathof(FuzzifiED))
    isdir(package_src) || error("Loaded FuzzifiED source missing: $package_src")
    package_sha = source_tree_sha(package_src)
    runner_sha = sha_file(@__FILE__)
    helper_sha = isfile(CACHE_HELPER) ? sha_file(CACHE_HELPER) : "none"
    c2_phase_sha = sha_file(C2_PHASE_HELPER)
    check_h = get(ENV, "ZHOU_CHECK_H_RESIDUAL", "0") == "1"
    meta = (format=FORMAT, nm=nm, g=g, nev=nev, lmax=lmax, tol=tol,
            source_sha=source_sha, package_sha=package_sha,
            runner_sha=runner_sha, helper_sha=helper_sha,
            c2_phase_sha=c2_phase_sha,
            julia_version=string(VERSION), element_type="Float64", issymmetric=true)
    (; nm, g, nev, root, lmax, tol, check_h, meta)
end

function validate_eig(payload, dim, nev)
    haskey(payload, :energy) && haskey(payload, :vectors) && haskey(payload, :dim) || error("Invalid eigensystem checkpoint")
    e, v = payload.energy, payload.vectors
    payload.dim == dim && e isa Vector{Float64} && v isa Matrix{Float64} || error("Eigensystem type/dimension mismatch")
    # KrylovKit may return extra states at a degenerate boundary.
    1 <= length(e) <= dim && size(v) == (dim, length(e)) || error("Eigensystem shape mismatch")
    all(isfinite, e) && all(isfinite, v) || error("Nonfinite eigensystem checkpoint")
end

function validate_block(payload, si, sj, l, nev)
    haskey(payload, :rows) && haskey(payload, :dim) || error("Invalid result checkpoint")
    rows = payload.rows
    rows isa Vector && 0 <= length(rows) <= payload.dim || error("Invalid result row count")
    payload.dim isa Int && payload.dim >= 0 || error("Invalid result dimension")
    for row in rows
        row.si == si && row.sj == sj && row.l == l || error("Wrong result block")
        all(isfinite, (row.energy, row.c2, row.rc, row.norm)) || error("Nonfinite result")
        row.rh === nothing || isfinite(row.rh) || error("Nonfinite H residual")
    end
end

function measure_c2_rows(cpop_c2, energy, vectors, si, sj, l)
    rows = NamedTuple[]
    for i in eachindex(energy)
        psi = vectors[:, i] # CompOperator multiplication requires Vector{Float64}.
        w = cpop_c2 * psi
        c2 = dot(psi, w)
        rc = sqrt(sum(abs2(w[j] - c2 * psi[j]) for j in eachindex(psi)))
        push!(rows, (energy=energy[i], l=l, c2=c2, rc=rc, si=si, sj=sj,
                     norm=norm(psi), rh=nothing))
    end
    rows
end

function add_h_residuals!(rows, cpop_hmt, energy, vectors)
    for i in eachindex(energy)
        psi = vectors[:, i]
        hw = cpop_hmt * psi
        rh = sqrt(sum(abs2(hw[j] - energy[i] * psi[j]) for j in eachindex(psi)))
        rows[i] = merge(rows[i], (rh=rh,))
    end
    rows
end

function write_summary(root, meta, blocks, check_h, cache)
    rows = NamedTuple[]
    missing = String[]
    for (si, sj, l) in blocks
        key = "s$(si)_s$(sj)_L$(l)"
        result_name = check_h ? "result_h.ckpt" : "result.ckpt"
        path = joinpath(root, "blocks", key, result_name)
        if !isdir(path)
            push!(missing, key)
            continue
        end
        p = checked_load(path, (run=meta, stage="result", si=si, sj=sj, l=l,
                                check_h=result_name == "result_h.ckpt");
                         validator=x -> validate_block(x, si, sj, l, meta.nev))
        eigpath = joinpath(root, "blocks", key, "eig.ckpt")
        if p.dim > 0
            q = checked_eig_index(eigpath, (run=meta, stage="eig", si=si, sj=sj, l=l, dim=p.dim), p.dim, meta.nev)
            length(p.rows) == length(q.energy) || error("Result/eigensystem count mismatch: $key")
            all(p.rows[i].energy == q.energy[i] for i in eachindex(q.energy)) ||
                error("Result/eigensystem energy mismatch: $key")
        end
        append!(rows, p.rows)
    end
    sort!(rows; by=x -> x.energy)
    io = IOBuffer()
    println(io, "energy\tL\tsA\tsB\tC2_expectation\tC2_residual\tstate_norm\tH_residual")
    for r in rows
        @printf(io, "%.17g\t%d\t%d\t%d\t%.17g\t%.17g\t%.17g\t%s\n",
                r.energy, r.l, r.si, r.sj, r.c2, r.rc, r.norm,
                isnothing(r.rh) ? "NA" : @sprintf("%.17g", r.rh))
    end
    atomic_text(joinpath(root, check_h ? "raw_spectrum_h.tsv" : "raw_spectrum.tsv"), String(take!(io)))
    candidates = filter(r -> r.l == 2 && abs(r.c2) < ORIGINAL_C2_THRESHOLD, rows)
    l2 = filter(r -> r.l == 2, rows)
    minabs = isempty(l2) ? "NA" : @sprintf("%.17g", minimum(abs(r.c2) for r in l2))
    status = isempty(missing) ? (isempty(candidates) ? "ORIGINAL_FILTER_EMPTY_IN_COMPUTED_WINDOW" : "ORIGINAL_FILTER_MATCH_FOUND") : "INCOMPLETE"
    status_io = IOBuffer()
    println(status_io, "status=$status")
    println(status_io, "blocks_complete=$(length(blocks) - length(missing))/$(length(blocks))")
    println(status_io, "states_saved=$(length(rows))")
    println(status_io, "N=$(meta.nm) g=$(meta.g) nev_requested=$(meta.nev) tol=$(meta.tol)")
    println(status_io, "package_sha=$(meta.package_sha)")
    println(status_io, "runner_sha=$(meta.runner_sha)")
    println(status_io, "cache_helper_sha=$(meta.helper_sha)")
    println(status_io, "c2_phase_helper_sha=$(meta.c2_phase_sha)")
    println(status_io, "c2_cross_density_coefficient=$(SO5C2DensityPhase.cross_density_coefficient(meta.nm))")
    if cache !== nothing
        for (name, value) in pairs(segment_operator_cache_stats(cache))
            println(status_io, "segment_cache_$(name)=$(value)")
        end
    else
        println(status_io, "segment_cache=disabled")
    end
    println(status_io, "original_C2_threshold=$ORIGINAL_C2_THRESHOLD")
    println(status_io, "L2_min_abs_C2=$minabs")
    println(status_io, "L2_candidate_count=$(length(candidates))")
    println(status_io, "missing_blocks=$(join(missing, ','))")
    sort!(l2; by=r -> abs(r.c2))
    for (i, r) in enumerate(Iterators.take(l2, 10))
        println(status_io, "L2_nearest_$(i)=E:$(r.energy),sA:$(r.si),sB:$(r.sj),C2:$(r.c2),rC:$(r.rc)")
    end
    if !isempty(rows)
        println(status_io, "E0=$(rows[1].energy)")
    end
    if !isempty(candidates)
        sort!(candidates; by=r -> r.energy)
        t = candidates[1]
        println(status_io, "filter_match_energy=$(t.energy)")
        println(status_io, "filter_match_C2=$(t.c2)")
        println(status_io, "filter_match_C2_residual=$(t.rc)")
    end
    atomic_text(joinpath(root, check_h ? "coverage_h.txt" : "coverage.txt"), String(take!(status_io)))
    println("SUMMARY $status rows=$(length(rows)) L2_min_abs_C2=$minabs")
end

function selected_blocks(blocks)
    filter_text = strip(get(ENV, "ZHOU_BLOCKS", ""))
    isempty(filter_text) && return Set(blocks)
    selected = Set{Tuple{Int,Int,Int}}()
    for key in split(filter_text, ',')
        m = match(r"^s(\d+)_s(\d+)_L(\d+)$", strip(key))
        m === nothing && error("Invalid ZHOU_BLOCKS entry: $key")
        block = (parse(Int, m[1]), parse(Int, m[2]), parse(Int, m[3]))
        block in blocks || error("Selected block is outside this run: $key")
        push!(selected, block)
    end
    selected
end

function run_so5(args)
    p = parse_settings(args)
    (; nm, g, nev, root, lmax, tol, check_h, meta) = p
    mkpath(root)
    run_started = time()
    stage_event(root, meta, "run", "begin"; detail="nev=$nev lmax=$lmax check_h=$check_h")
    runpath = joinpath(root, "run.ckpt")
    if isdir(runpath)
        timed_stage(root, meta, "run_checkpoint_load") do
            checked_load(runpath, meta)
        end
    else
        timed_stage(root, meta, "run_checkpoint_write") do
            atomically_save(runpath, (meta=meta,))
        end
    end
    model_started = time()
    stage_event(root, meta, "model_setup", "begin")
    ne = nm * 2
    nf = 4
    s = (nm - 1) / 2
    qnd_pt = [GetNeQNDiag(nm * 2), GetLz2QNDiag(nm, 2), GetFlavQNDiag(nm, 2, [1, -1])]
    tms_lzlp_pt = GetLzLpTerms(nm, 2)
    tms_c2 = GetC2Terms(nm, 2, :SU)
    sec_pt = stack([[ne1, ((nm + 1) * ne1) % 2, 0] for ne1 = 0:ne])
    sec_tot = [ne, 0, 0]

    Δ = GetPairingMod(nm, 2, [0 1; 0 0])
    n = GetDensityMod(nm, 2, [1 0; 0 1])
    cpd_nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
        SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
        2 * CoupleDecomps([n, n], ConvPsPot(RecoupleAngMom(s, [1]))..., [0 0; 0 0; 0 0])
    cpd_ΔΔ = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
        SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
        CoupleDecomps([Δ', Δ], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
        CoupleDecomps([Δ, Δ'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
    cpd_hmt = cpd_nn - g * cpd_ΔΔ

    tms_c2_sg = GetC2Terms(nm, 2, :SU) + (nf - 2) / 4 * GetPolTerms(nm, 2)
    c2_cross_density = SO5C2DensityPhase.cross_density_coefficient(nm)
    cpd_c2 = SingleSegCouple(2, 1, tms_c2_sg, [0, 0, 0]) + SingleSegCouple(2, 2, tms_c2_sg, [0, 0, 0]) +
        CoupleDecomps([n, n], ConvPsPot(Dict([2s - l => c2_cross_density for l = 0:2s]))..., [0 0; 0 0; 0 0]) +
        CoupleDecomps([Δ', Δ], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [2 -2; 0 0; 0 0]) +
        CoupleDecomps([Δ, Δ'], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [-2 2; 0 0; 0 0])
    stage_event(root, meta, "model_setup", "done", time() - model_started)

    s_rng = collect(0:2)
    c2_rng = [Float64[sx * (sx + 1)] for sx in s_rng]
    segpath = joinpath(root, "segment_spaces.ckpt")
    segment_meta = (format=FORMAT, stage="segments", nm=nm,
                    source_sha=meta.source_sha, package_sha=meta.package_sha,
                    runner_sha=meta.runner_sha, helper_sha=meta.helper_sha,
                    julia_version=meta.julia_version,
                    element_type=meta.element_type)
    if isdir(segpath)
        saved = timed_stage(root, meta, "segment_load") do
            checked_load(segpath, segment_meta;
                         validator=x -> (length(x.spaces) == 3 || error("Invalid segment checkpoint")))
        end
        sgsp = saved.spaces
        println("RESUME segment spaces")
    else
        sgsp = timed_stage(root, meta, "segment_build") do
            BuildSegSpaces(nm * 2, sec_pt, qnd_pt, tms_lzlp_pt, tms_c2, c2_rng)
        end
        timed_stage(root, meta, "segment_checkpoint_write") do
            atomically_save(segpath, (meta=segment_meta, spaces=sgsp))
        end
        println("SAVED segment spaces bytes=$(filesize(joinpath(segpath, "payload.jls")))")
    end

    blocks = [(si, sj, l) for si in s_rng for sj in si:2 for l in 0:lmax]
    selected = selected_blocks(blocks)
    cache_mib = parse(Int, get(ENV, "SO5_SEG_CACHE_MIB", isfile(CACHE_HELPER) ? "256" : "0"))
    cache_mib >= 0 || error("SO5_SEG_CACHE_MIB must be nonnegative")
    cache_mib > 0 && !isfile(CACHE_HELPER) && error("Segment cache helper is missing")
    cache = cache_mib == 0 ? nothing : SegmentOperatorRowCache(cache_mib * 1024^2)
    result_name = check_h ? "result_h.ckpt" : "result.ckpt"
    pending_pairs = Set((si, sj) for (si, sj, l) in selected
        if !isdir(joinpath(root, "blocks", "s$(si)_s$(sj)_L$(l)", result_name)))
    newly_done = 0
    stop_after = parse(Int, get(ENV, "ZHOU_STOP_AFTER_BLOCKS", "0"))
    for si in s_rng, sj in si:2
        (si, sj) in pending_pairs || continue
        future_a = any((si, t) in pending_pairs for t in (sj+1):2)
        future_b = any((t, sj) in pending_pairs for t in (si+1):sj)
        if cache === nothing
            sgop_hmt = timed_stage(root, meta, "pair_segment_H"; si, sj) do
                BuildSegOperators([sgsp[si+1], sgsp[sj+1]], cpd_hmt)
            end
            sgop_c2 = timed_stage(root, meta, "pair_segment_C2"; si, sj) do
                BuildSegOperators([sgsp[si+1], sgsp[sj+1]], cpd_c2)
            end
        else
            sgop_hmt = timed_stage(root, meta, "pair_segment_H"; si, sj, detail="cached") do
                build_segment_operators_with_optional_cache!(cache,
                    sgsp[si+1], sgsp[sj+1], cpd_hmt; keep_a=future_a, keep_b=future_b)
            end
            sgop_c2 = timed_stage(root, meta, "pair_segment_C2"; si, sj, detail="cached") do
                build_segment_operators_with_optional_cache!(cache,
                    sgsp[si+1], sgsp[sj+1], cpd_c2; keep_a=future_a, keep_b=future_b)
            end
        end
        for l in 0:lmax
            (si, sj, l) in selected || continue
            key = "s$(si)_s$(sj)_L$(l)"
            blockdir = joinpath(root, "blocks", key)
            eigpath = joinpath(blockdir, "eig.ckpt")
            resultpath = joinpath(blockdir, result_name)
            resultmeta = (run=meta, stage="result", si=si, sj=sj, l=l, check_h=check_h)
            if isdir(resultpath)
                timed_stage(root, meta, "result_checkpoint_load"; si, sj, l) do
                    checked_load(resultpath, resultmeta;
                                 validator=x -> validate_block(x, si, sj, l, nev))
                end
                println("SKIP complete block $key")
                continue
            end
            cpsp = timed_stage(root, meta, "comp_space"; si, sj, l) do
                BuildCompSpace([sgsp[si+1], sgsp[sj+1]], sec_tot, 2l)
            end
            dim = cpsp.dim
            eigmeta = (run=meta, stage="eig", si=si, sj=sj, l=l, dim=dim)
            cpop_hmt = nothing
            if isdir(eigpath)
                saved = timed_stage(root, meta, "eig_checkpoint_load"; si, sj, l, detail="D=$dim") do
                    checked_load(eigpath, eigmeta;
                                 validator=x -> validate_eig(x, dim, nev))
                end
                energy, vectors = saved.energy, saved.vectors
                println("RESUME eigensystem $key D=$dim k=$(length(energy))")
            elseif dim == 0
                timed_stage(root, meta, "result_checkpoint_write"; si, sj, l, detail="empty D=0") do
                    atomically_save(resultpath, (meta=resultmeta, dim=dim, rows=NamedTuple[]))
                end
                println("SAVED empty block $key")
                newly_done += 1
                if stop_after > 0 && newly_done >= stop_after
                    timed_stage(root, meta, "summary") do
                        write_summary(root, meta, blocks, check_h, cache)
                    end
                    stage_event(root, meta, "run", "done", time() - run_started;
                                detail="stopped after $newly_done new blocks")
                    return
                end
                continue
            else
                cpop_hmt = timed_stage(root, meta, "H_assembly"; si, sj, l, detail="D=$dim") do
                    BuildCompOperator(cpsp, cpd_hmt, sgop_hmt)
                end
                requested = min(nev, dim)
                energy, vectors = timed_stage(root, meta, "eigsolve"; si, sj, l,
                                              detail="D=$dim requested=$requested") do
                    GetEigensystem(cpop_hmt, requested; issymmetric=true, tol=tol)
                end
                energy = Float64.(energy)
                vectors = Matrix{Float64}(vectors)
                saved = (meta=eigmeta, dim=dim, energy=energy, vectors=vectors)
                validate_eig(saved, dim, nev)
                index = (meta=eigmeta, dim=dim, energy=copy(energy),
                         vector_shape=size(vectors), vector_type="Float64")
                timed_stage(root, meta, "eig_checkpoint_write"; si, sj, l,
                            detail="D=$dim k=$(length(energy))") do
                    atomically_save(eigpath, saved; index=index)
                end
                println("SAVED eigensystem $key D=$dim k=$(length(energy)) bytes=$(filesize(joinpath(eigpath, "payload.jls")))")
            end
            cpop_c2 = timed_stage(root, meta, "C2_assembly"; si, sj, l, detail="D=$dim") do
                BuildCompOperator(cpsp, cpd_c2, sgop_c2)
            end
            if check_h && cpop_hmt === nothing
                cpop_hmt = timed_stage(root, meta, "H_assembly"; si, sj, l,
                                      detail="D=$dim recovered eig") do
                    BuildCompOperator(cpsp, cpd_hmt, sgop_hmt)
                end
            elseif !check_h
                cpop_hmt = nothing
            end
            rows = timed_stage(root, meta, "C2_postprocess"; si, sj, l,
                               detail="D=$dim k=$(length(energy))") do
                measure_c2_rows(cpop_c2, energy, vectors, si, sj, l)
            end
            if check_h
                timed_stage(root, meta, "H_postprocess"; si, sj, l,
                            detail="D=$dim k=$(length(energy))") do
                    add_h_residuals!(rows, cpop_hmt, energy, vectors)
                end
            end
            timed_stage(root, meta, "result_checkpoint_write"; si, sj, l,
                        detail="D=$dim k=$(length(rows))") do
                atomically_save(resultpath, (meta=resultmeta, dim=dim, rows=rows))
            end
            println("SAVED result $key min_abs_C2=$(minimum(abs(r.c2) for r in rows))")
            newly_done += 1
            if stop_after > 0 && newly_done >= stop_after
                timed_stage(root, meta, "summary") do
                    write_summary(root, meta, blocks, check_h, cache)
                end
                stage_event(root, meta, "run", "done", time() - run_started;
                            detail="stopped after $newly_done new blocks")
                return
            end
        end
        if cache !== nothing
            !future_a && retire_segment_operator_rows!(cache, sgsp[si+1], 1)
            !future_b && retire_segment_operator_rows!(cache, sgsp[sj+1], 2)
        end
    end
    timed_stage(root, meta, "summary") do
        write_summary(root, meta, blocks, check_h, cache)
    end
    stage_event(root, meta, "run", "done", time() - run_started;
                detail="new_blocks=$newly_done")
end

run_so5(ARGS)
