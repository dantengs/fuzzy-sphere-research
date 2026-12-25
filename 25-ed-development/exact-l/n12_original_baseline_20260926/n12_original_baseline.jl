#!/usr/bin/env julia
# Resource-only original Zhou SO(5) N12 baseline. The N12 segment basis is
# loaded read-only from Job 3021 only after an independent compatibility gate.
# No eigensystem of H is requested here.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using SHA
using Serialization
using Printf
using TOML
using Random

FuzzifiED.ElementType = Float64
const FROZEN_RUNNER = joinpath(@__DIR__, "run_so5_resume.jl")
const C2_HELPER = joinpath(@__DIR__, "so5_c2_density_phase.jl")
include(C2_HELPER)
const FROZEN_RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const FROZEN_C2_HELPER_SHA = "3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75"
const SEG_FORMAT = "zhou-so5-n12-resource-segments-v1"
const PAIR_FORMAT = "zhou-so5-n12-resource-pair-v1"
const ORIGINAL_PACKAGE_TREE_SHA = "5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
const ORIGINAL_SEG_OPERATOR_SHA = "a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6"
const ORIGINAL_COMP_OPERATOR_SHA = "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const SHARED_SEGMENT_TREE_SHA = "8f161689bcca6482b9af367de8a1d6520bf78e851eb778bee338df57e9a8ad67"
const WITNESS_FORMAT = "zhou-so5-segment-cross-package-witness-v1"
const PRODUCTION_PACKAGE_PATH = "/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl"

sha_file(path) = open(io -> bytes2hex(sha256(io)), path)
function source_tree_sha(root)
    files = String[]
    for (dir, _, names) in walkdir(root)
        append!(files, joinpath(dir, name) for name in names if endswith(name, ".jl"))
    end
    sort!(files)
    bytes2hex(sha256(join((relpath(f, root) * ":" * sha_file(f) for f in files), "\n")))
end

function memory_kib()
    isfile("/proc/self/status") || return ("NA", "NA")
    status = read("/proc/self/status", String)
    rss = match(r"(?m)^VmRSS:\s*(\d+)\s+kB", status)
    hwm = match(r"(?m)^VmHWM:\s*(\d+)\s+kB", status)
    (rss === nothing ? "NA" : rss[1], hwm === nothing ? "NA" : hwm[1])
end

function event(log, stage, phase, started=0.0; detail="", object=nothing)
    rss, hwm = memory_kib()
    clean = replace(string(detail), r"[\t\r\n]" => " ")
    size = object === nothing ? "NA" : string(Base.summarysize(object))
    @printf(log, "%.3f\t%s\t%s\t%.6f\t%s\t%s\t%s\t%s\n",
        time(), stage, phase, started == 0 ? 0.0 : time()-started,
        rss, hwm, size, clean)
    flush(log)
end

function timed(f, log, stage; detail="")
    t0 = time()
    event(log, stage, "begin"; detail)
    try
        value = f()
        event(log, stage, "done", t0; detail, object=value)
        value
    catch err
        event(log, stage, "error", t0; detail=sprint(showerror, err))
        rethrow()
    end
end

function atomic_checkpoint(path, payload)
    ispath(path) && error("Checkpoint already exists: $path")
    mkpath(dirname(path))
    temp = mktempdir(dirname(path); prefix=".pending-")
    try
        data = joinpath(temp, "payload.jls")
        open(io -> (serialize(io, payload); flush(io)), data, "w")
        write(joinpath(temp, "sha256.txt"), sha_file(data) * "\n")
        mv(temp, path)
    finally
        ispath(temp) && rm(temp; recursive=true, force=true)
    end
end

function atomic_pair_checkpoint(path, meta, pair, hpsi, c2psi)
    ispath(path) && error("Pair checkpoint already exists: $path")
    mkpath(dirname(path))
    temp = mktempdir(dirname(path); prefix=".pending-pair-")
    try
        hashes = String[]
        for (name, vector) in (("hpsi.f64", hpsi), ("c2psi.f64", c2psi))
            data = joinpath(temp, name)
            open(data, "w") do io
                write(io, vector)
                flush(io)
            end
            sha = sha_file(data)
            write(data * ".sha256", sha * "\n")
            push!(hashes, sha)
        end
        rss, hwm = memory_kib()
        result = merge((meta=meta,), pair,
                       (H=merge(pair.H, (output_sha256=hashes[1], output_file="hpsi.f64")),
                        C2=merge(pair.C2, (output_sha256=hashes[2], output_file="c2psi.f64")),
                        VmRSS_kib=rss, VmHWM_kib=hwm))
        payload = joinpath(temp, "payload.jls")
        open(io -> (serialize(io, result); flush(io)), payload, "w")
        payload_sha = sha_file(payload)
        write(joinpath(temp, "sha256.txt"), payload_sha * "\n")
        mv(temp, path)
        result, payload_sha
    finally
        ispath(temp) && rm(temp; recursive=true, force=true)
    end
end

function deterministic_psi(dim, nm)
    if nm == 12
        path = get(ENV, "N12_INPUT_VECTOR", "")
        expected_sha = get(ENV, "N12_EXPECT_INPUT_SHA", "")
        !isempty(path) && occursin(r"^[0-9a-f]{64}$", expected_sha) ||
            error("N12 requires a reviewed shared input vector path and SHA")
        filesize(path) == 8dim || error("Shared input vector byte length mismatch")
        sha_file(path) == expected_sha || error("Shared input vector SHA mismatch")
        vector = Vector{Float64}(undef, dim)
        open(path, "r") do io
            read!(io, vector)
        end
        all(isfinite, vector) || error("Nonfinite shared input vector")
        return vector, expected_sha
    end
    rng = MersenneTwister(20260926)
    vector = randn(rng, Float64, dim)
    vector ./= norm(vector)
    vector, "local_seed_20260926"
end

function checked_checkpoint(path, expected)
    data, digest = joinpath(path, "payload.jls"), joinpath(path, "sha256.txt")
    isfile(data) && isfile(digest) || error("Incomplete checkpoint: $path")
    sha = sha_file(data)
    sha == strip(read(digest, String)) || error("Checkpoint SHA mismatch: $path")
    saved = open(deserialize, data)
    saved isa NamedTuple && haskey(saved, :meta) && saved.meta == expected ||
        error("Checkpoint metadata mismatch: $path")
    saved, sha
end

function checked_cross_package_segments(segpath, witness_dir, target_package_path)
    witness = joinpath(witness_dir, "witness.toml")
    digest = joinpath(witness_dir, "sha256.txt")
    isfile(witness) && isfile(digest) || error("Incomplete compatibility witness")
    witness_sha = sha_file(witness)
    witness_sha == strip(read(digest, String)) || error("Witness SHA mismatch")
    expected_witness_sha = get(ENV, "N12_EXPECT_WITNESS_SHA", "")
    !isempty(expected_witness_sha) && witness_sha == expected_witness_sha ||
        error("Witness does not match the reviewed SHA")
    report = TOML.parsefile(witness)
    report["format"] == WITNESS_FORMAT && report["N"] == 12 &&
        report["julia_version"] == string(VERSION) &&
        report["checkpoint_path"] == abspath(segpath) &&
        report["target_package_path"] == abspath(target_package_path) &&
        report["old_package_source_tree_sha256"] == SHARED_SEGMENT_TREE_SHA &&
        report["target_package_source_tree_sha256"] == ORIGINAL_PACKAGE_TREE_SHA &&
        report["changed_jl_files"] == ["so3lver/core/comp_operator.jl", "so3lver/core/seg_operator.jl"] &&
        report["source_file_count"] == 39 && report["unchanged_jl_file_count"] == 37 &&
        report["segment_sector_columns"] == 25 &&
        report["neutral_even_Ne_count"] == 13 &&
        report["runner_sha256"] == FROZEN_RUNNER_SHA &&
        report["c2_helper_sha256"] == FROZEN_C2_HELPER_SHA ||
        error("Witness identity or completeness mismatch")
    data, checkpoint_digest = joinpath(segpath, "payload.jls"), joinpath(segpath, "sha256.txt")
    isfile(data) && isfile(checkpoint_digest) || error("Incomplete original segment checkpoint")
    segment_sha = sha_file(data)
    segment_sha == strip(read(checkpoint_digest, String)) == report["segment_payload_sha256"] ||
        error("Segment payload SHA differs from the witness")
    saved = open(deserialize, data)
    saved isa NamedTuple && haskey(saved, :meta) && haskey(saved, :spaces) &&
        haskey(saved, :sector_fock_dims) || error("Invalid segment payload")
    meta = saved.meta
    meta.format == SEG_FORMAT && meta.nm == 12 && meta.package_mode == "tiled" &&
        meta.package_sha == SHARED_SEGMENT_TREE_SHA &&
        meta.runner_sha == FROZEN_RUNNER_SHA && meta.helper_sha == FROZEN_C2_HELPER_SHA &&
        meta.julia_version == string(VERSION) && meta.element_type == "Float64" &&
        meta.nst_max == "all_zero_full" || error("Segment checkpoint metadata mismatch")
    saved.sector_fock_dims == sector_counts(12) || error("Segment Fock count mismatch")
    saved.spaces, segment_sha, witness_sha
end

function frozen_model(nm, g)
    ne, nf, s = 2nm, 4, (nm - 1) / 2
    qnd_pt = [GetNeQNDiag(2nm), GetLz2QNDiag(nm, 2), GetFlavQNDiag(nm, 2, [1, -1])]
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
    cpd_c2 = SingleSegCouple(2, 1, tms_c2_sg, [0, 0, 0]) +
        SingleSegCouple(2, 2, tms_c2_sg, [0, 0, 0]) +
        CoupleDecomps([n, n], ConvPsPot(Dict([2s - l => c2_cross_density for l = 0:2s]))..., [0 0; 0 0; 0 0]) +
        CoupleDecomps([Δ', Δ], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [2 -2; 0 0; 0 0]) +
        CoupleDecomps([Δ, Δ'], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [-2 2; 0 0; 0 0])
    (; qnd_pt, tms_lzlp_pt, tms_c2, sec_pt, sec_tot, cpd_hmt, cpd_c2)
end

# Independent combinatorial count of each neutral segment's Lz=0 Fock sector.
# It is a pre-build dense-memory guard, never a basis truncation.
function sector_counts(nm)
    weights = [2i - (nm-1) for i=0:nm-1]
    counts = Vector{Dict{Int,Int}}(undef, nm+1)
    for k=0:nm
        dp = [Dict{Int,Int}() for _=0:k]
        dp[1][0] = 1
        for (orb, m) in enumerate(weights)
            for j=min(orb,k):-1:1
                for (q, c) in dp[j]
                    dp[j+1][q+m] = get(dp[j+1], q+m, 0) + c
                end
            end
        end
        counts[k+1] = dp[k+1]
    end
    [sum(c * get(counts[k+1], -q, 0) for (q,c) in counts[k+1]) for k=0:nm]
end

function prebuild_guard(log, nm)
    dims = sector_counts(nm)
    for (k, dim) in enumerate(dims)
        event(log, "segment_sector_count", "done"; detail="sector=$(k-1) Ne=$(2*(k-1)) Lz2=0 flav=0 Fock_dim=$dim dense_one_bytes=$(8 * Int128(dim)^2)")
    end
    # Full dense eigensolve can hold input, eigenvectors, copy and workspace.
    # The factor is a planning floor, not a claim of exact peak memory.
    floor_bytes = 4 * 8 * Int128(maximum(dims))^2
    limit_gib = parse(Int, get(ENV, "N12_DENSE_GUARD_GIB", "900"))
    limit_gib > 0 || error("N12_DENSE_GUARD_GIB must be positive")
    event(log, "segment_dense_guard", "done"; detail="largest=$(maximum(dims)) four_dense_floor_bytes=$floor_bytes guard_GiB=$limit_gib")
    floor_bytes <= Int128(limit_gib) * 1024^3 || error("Segment dense floor exceeds memory guard; full basis required")
    dims
end

function validate_spaces(spaces, nm)
    length(spaces) == 3 || error("Missing group segment spaces")
    for (sx, sp) in enumerate(spaces)
        size(sp.sec, 2) == 2nm+1 || error("Incomplete segment sectors for s=$(sx-1)")
        length(sp.bs) == 2nm+1 && length(sp.sts) == 2nm+1 || error("Incomplete segment basis")
        all(length(sp.ptr_st[i]) == length(sp.l_rng[i])+1 for i=1:2nm+1) ||
            error("Incomplete segment pointers")
        all(size(sp.sts[i], 2) == sp.ptr_st[i][end]-sp.ptr_st[i][1] for i=1:2nm+1) ||
            error("Segment basis column mismatch")
    end
end

function independent_comp_dim(cpsp)
    total = Int128(0)
    for isec in eachindex(cpsp.chs), ich in eachindex(cpsp.chs[isec])
        channel = cpsp.chs[isec][ich]
        count = Int128(1)
        for p=1:2
            sp = cpsp.sgsp[p]
            sec = cpsp.idsec[p,isec]
            il = sp.l_lookup[sec][channel[1,p]]
            count *= sp.ptr_st[sec][il+1] - sp.ptr_st[sec][il]
        end
        count == cpsp.ptr_st[isec][ich+1]-cpsp.ptr_st[isec][ich] ||
            error("Composite channel pointer mismatch")
        total += count
    end
    total
end

@noinline function original_schedule_pair(log, spaces, model, nm, pairpath, pair_meta)
    # Match the frozen runner's A order. H and C2 segment rows coexist; H and
    # C2 composite operators also coexist. Do not phase/release either one.
    sgop_h = timed(log, "pair_segment_H"; detail="original_segment_operator") do
        BuildSegOperators([spaces[2], spaces[2]], model.cpd_hmt)
    end
    sgop_c2 = timed(log, "pair_segment_C2"; detail="original_segment_operator H_rows_resident=true") do
        BuildSegOperators([spaces[2], spaces[2]], model.cpd_c2)
    end
    cpsp = timed(log, "comp_space"; detail="sA=1 sB=1 L=2") do
        BuildCompSpace([spaces[2], spaces[2]], model.sec_tot, 4)
    end
    counted = independent_comp_dim(cpsp)
    counted == cpsp.dim || error("Independent channel sum disagrees with CompSpace")
    expected_dim = nm == 12 ? 158405709 : nm == 6 ? 551 : 15
    cpsp.dim == expected_dim || error("Exact dimension mismatch: N=$nm observed=$(cpsp.dim) expected=$expected_dim")
    event(log, "dimension_check", "done"; detail="builder=$(cpsp.dim) independent_channel_sum=$counted sectors=$(size(cpsp.idsec,2)) channels=$(cpsp.nch)", object=cpsp)
    psi, input_sha = timed(log, "deterministic_psi"; detail="shared_input_required_for_N12=true") do
        deterministic_psi(cpsp.dim, nm)
    end
    cpop_h = timed(log, "H_assembly"; detail="H_and_C2_rows_resident=true") do
        BuildCompOperator(cpsp, model.cpd_hmt, sgop_h)
    end
    hpsi = timed(log, "H_matvec") do
        cpop_h * psi
    end
    cpop_c2 = timed(log, "C2_assembly"; detail="H_comp_and_both_rows_resident=true") do
        BuildCompOperator(cpsp, model.cpd_c2, sgop_c2)
    end
    c2psi = timed(log, "C2_matvec"; detail="same_deterministic_psi=true") do
        cpop_c2 * psi
    end
    all(isfinite, hpsi) && all(isfinite, c2psi) || error("Nonfinite matvec output")
    sizes = (spaces_bytes=Base.summarysize(spaces), comp_space_bytes=Base.summarysize(cpsp),
             H_segment_bytes=Base.summarysize(sgop_h),
             C2_segment_bytes=Base.summarysize(sgop_c2),
             H_composite_bytes=Base.summarysize(cpop_h),
             C2_composite_bytes=Base.summarysize(cpop_c2),
             psi_bytes=Base.summarysize(psi),
             Hpsi_bytes=Base.summarysize(hpsi),
             C2psi_bytes=Base.summarysize(c2psi))
    event(log, "A_co_resident", "done"; detail="H_rows=true C2_rows=true H_comp=true C2_comp=true psi=true Hpsi=true C2psi=true")
    pair = (dimension=cpsp.dim, independent_channel_sum=counted, input_sha256=input_sha,
     sectors=size(cpsp.idsec,2), channels=cpsp.nch, sizes,
     H=(psi_dot=dot(psi,hpsi), output_norm=norm(hpsi)),
     C2=(psi_dot=dot(psi,c2psi), output_norm=norm(c2psi)))
    timed(log, "pair_checkpoint_write"; detail="atomic_H_C2_vectors_and_payload=true") do
        atomic_pair_checkpoint(pairpath, pair_meta, pair, hpsi, c2psi)
    end
end

function main(args=ARGS)
    length(args) == 3 || error("Usage: n12_original_baseline.jl N provisional_g output_dir")
    nm = parse(Int, args[1]); g = parse(Float64, args[2])
    nm in (4,6,12) && isfinite(g) && g != 0 ||
        error("N must be 4/6/12 and provisional g nonzero")
    package_mode = "original"
    root = abspath(args[3]); mkpath(root)
    BLAS.set_num_threads(1)
    package_sha = source_tree_sha(dirname(pathof(FuzzifiED)))
    package_sha == ORIGINAL_PACKAGE_TREE_SHA || error("Loaded package source tree SHA mismatch")
    operator_root = joinpath(dirname(pathof(FuzzifiED)), "so3lver", "core")
    sha_file(joinpath(operator_root, "seg_operator.jl")) == ORIGINAL_SEG_OPERATOR_SHA ||
        error("Original segment operator SHA mismatch")
    sha_file(joinpath(operator_root, "comp_operator.jl")) == ORIGINAL_COMP_OPERATOR_SHA ||
        error("Original composite operator SHA mismatch")
    runner_sha = sha_file(FROZEN_RUNNER)
    helper_sha = sha_file(C2_HELPER)
    runner_sha == FROZEN_RUNNER_SHA || error("Frozen Zhou runner SHA mismatch")
    helper_sha == FROZEN_C2_HELPER_SHA || error("Frozen C2 helper SHA mismatch")
    target_package_path = dirname(dirname(pathof(FuzzifiED)))
    abspath(target_package_path) == PRODUCTION_PACKAGE_PATH ||
        error("Loaded package is not the frozen N11 production package")
    segpath = nm == 12 ? abspath(get(ENV, "N12_SEGMENT_CHECKPOINT", "")) : ""
    witness_dir = nm == 12 ? abspath(get(ENV, "N12_COMPAT_WITNESS_DIR", "")) : ""
    nm == 12 && (isempty(get(ENV, "N12_SEGMENT_CHECKPOINT", "")) ||
                 isempty(get(ENV, "N12_COMPAT_WITNESS_DIR", ""))) &&
        error("N12 segment checkpoint and compatibility witness paths are required")
    pairpath = joinpath(root, "max_pair_resource.ckpt")
    open(joinpath(root, "stages.tsv"), "a") do log
        filesize(joinpath(root,"stages.tsv")) == 0 && println(log, "unix_time\tstage\tphase\twall_s\tVmRSS_kib\tVmHWM_kib\tsummarysize_bytes\tdetail")
        event(log, "run", "begin"; detail="N=$nm g=$g provisional=true stage=pair package_mode=original threads=$(Threads.nthreads()) BLAS=$(BLAS.get_num_threads()) package_sha=$package_sha runner_sha=$runner_sha")
        dims = timed(log, "sector_preflight") do
            prebuild_guard(log, nm)
        end
        model = timed(log, "model_setup") do
            frozen_model(nm, g)
        end
        spaces, segsha, witness_sha = if nm == 12
            timed(log, "cross_package_segment_load") do
                checked_cross_package_segments(segpath, witness_dir, target_package_path)
            end
        else
            built = timed(log, "segment_build"; detail="all sectors, nst_max=0") do
                c2_rng = [Float64[sx*(sx+1)] for sx=0:2]
                BuildSegSpaces(2nm, model.sec_pt, model.qnd_pt,
                               model.tms_lzlp_pt, model.tms_c2, c2_rng)
            end
            validate_spaces(built, nm)
            built, "local_build", "not_required"
        end
        validate_spaces(spaces, nm)
        event(log, "segment_ready", "done"; detail="payload_sha256=$segsha witness_sha256=$witness_sha", object=spaces)
        input_sha = nm == 12 ? get(ENV, "N12_EXPECT_INPUT_SHA", "") : "local_seed_20260926"
        pair_meta = (format=PAIR_FORMAT, nm, g, package_mode, segment_sha=segsha, package_sha,
                     runner_sha, helper_sha, witness_sha, input_sha, block=(1,1,2),
                     tile_width=0, no_eigsolve=true)
        if isdir(pairpath)
            saved, sha = timed(log, "pair_load") do
                checked_checkpoint(pairpath, pair_meta)
            end
            expected_dim = nm == 12 ? 158405709 : nm == 6 ? 551 : 15
            saved.dimension == expected_dim || error("Saved dimension mismatch")
            event(log, "run", "done"; detail="resumed_pair_sha256=$sha")
            return
        end
        _, pairsha = original_schedule_pair(log, spaces, model, nm, pairpath, pair_meta)
        event(log, "run", "done"; detail="pair_sha256=$pairsha no_eigsolve=true")
    end
end

main()
