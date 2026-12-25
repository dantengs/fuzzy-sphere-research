#!/usr/bin/env julia
# Isolated execution-order experiment for the frozen Zhou SO(5) runner.
# Physics expressions below are copied verbatim from run_so5_resume.jl.
# No eigensolve is performed: the paired contract is full H*psi and C2*psi.

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Random
using SHA
using Serialization
using Printf

FuzzifiED.ElementType = Float64

const FROZEN = get(ENV, "PHASE_FROZEN_ROOT", normpath(joinpath(@__DIR__, "..",
    ".agent-worktrees", "Zhou_v0.0.3", "Zhou_v0.0.1")))
const FROZEN_RUNNER = joinpath(FROZEN, "scripts", "run_so5_resume.jl")
const C2_HELPER = joinpath(FROZEN, "scripts", "so5_c2_density_phase.jl")
include(C2_HELPER)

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

function memory_kib()
    path = "/proc/self/status"
    isfile(path) || return ("NA", "NA")
    status = read(path, String)
    rss = match(r"(?m)^VmRSS:\s*(\d+)\s+kB", status)
    hwm = match(r"(?m)^VmHWM:\s*(\d+)\s+kB", status)
    (rss === nothing ? "NA" : rss[1], hwm === nothing ? "NA" : hwm[1])
end

function event(io, stage, phase, t0=0.0; detail="")
    rss, hwm = memory_kib()
    @printf(io, "%s\t%s\t%.6f\t%s\t%s\t%s\n", stage, phase,
        t0 == 0.0 ? 0.0 : time() - t0, rss, hwm, detail)
    flush(io)
end

function timed(f, io, stage)
    t0 = time()
    event(io, stage, "begin")
    value = f()
    event(io, stage, "done", t0)
    value
end

function checked_segment_checkpoint(path, nm)
    data = joinpath(path, "payload.jls")
    digest = joinpath(path, "sha256.txt")
    isfile(data) && isfile(digest) || error("Missing N=$nm segment checkpoint: $path")
    sha = sha_file(data)
    sha == strip(read(digest, String)) || error("Segment payload checksum mismatch")
    expected_sha = get(ENV, "PHASE_EXPECT_SEGMENT_SHA", "")
    isempty(expected_sha) || sha == expected_sha || error("Unexpected segment payload SHA")
    saved = open(deserialize, data)
    saved isa NamedTuple && haskey(saved, :meta) && haskey(saved, :spaces) ||
        error("Invalid segment payload")
    saved.meta.nm == nm && length(saved.spaces) == 3 || error("Segment N/spaces mismatch")
    package_sha = source_tree_sha(dirname(pathof(FuzzifiED)))
    if saved.meta.package_sha != package_sha
        get(ENV, "PHASE_ALLOW_TILED_PACKAGE", "0") == "1" ||
            error("Segment checkpoint package source differs from loaded package")
        # Tiled source is separately gated against the original on small N.
        # The checkpoint still belongs to the frozen runner and its SHA is checked.
    end
    saved.meta.runner_sha == sha_file(FROZEN_RUNNER) ||
        error("Segment checkpoint runner differs from frozen runner")
    return saved.spaces, sha
end

function model(nm, g)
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
    (; qnd_pt, tms_lzlp_pt, tms_c2, sec_pt, sec_tot, cpd_hmt, cpd_c2)
end

function deterministic_psi(dim)
    input = get(ENV, "PHASE_INPUT_VECTOR", "")
    if !isempty(input)
        filesize(input) == 8dim || error("Input vector byte length mismatch")
        psi = Vector{Float64}(undef, dim)
        open(input, "r") do io
            read!(io, psi)
        end
        all(isfinite, psi) || error("Nonfinite input vector")
        return psi
    end
    rng = MersenneTwister(20260926)
    psi = randn(rng, Float64, dim)
    psi ./= norm(psi)
    psi
end

@noinline function baseline_pair(io, spaces, m, si, sj, ell)
    sgop_hmt = timed(io, "pair_segment_H") do
        BuildSegOperators([spaces[si+1], spaces[sj+1]], m.cpd_hmt)
    end
    sgop_c2 = timed(io, "pair_segment_C2") do
        BuildSegOperators([spaces[si+1], spaces[sj+1]], m.cpd_c2)
    end
    cpsp = timed(io, "comp_space") do
        BuildCompSpace([spaces[si+1], spaces[sj+1]], m.sec_tot, 2ell)
    end
    psi = deterministic_psi(cpsp.dim)
    cpop_hmt = timed(io, "H_assembly") do
        BuildCompOperator(cpsp, m.cpd_hmt, sgop_hmt)
    end
    hpsi = timed(io, "H_matvec") do
        cpop_hmt * psi
    end
    cpop_c2 = timed(io, "C2_assembly") do
        BuildCompOperator(cpsp, m.cpd_c2, sgop_c2)
    end
    c2psi = timed(io, "C2_matvec") do
        cpop_c2 * psi
    end
    return cpsp.dim, psi, hpsi, c2psi
end

@noinline function h_phase(io, spaces, m, si, sj, ell)
    sgop_hmt = timed(io, "pair_segment_H") do
        BuildSegOperators([spaces[si+1], spaces[sj+1]], m.cpd_hmt)
    end
    cpsp = timed(io, "comp_space") do
        BuildCompSpace([spaces[si+1], spaces[sj+1]], m.sec_tot, 2ell)
    end
    psi = deterministic_psi(cpsp.dim)
    cpop_hmt = timed(io, "H_assembly") do
        BuildCompOperator(cpsp, m.cpd_hmt, sgop_hmt)
    end
    hpsi = timed(io, "H_matvec") do
        cpop_hmt * psi
    end
    return cpsp, psi, hpsi
end

@noinline function c2_phase(io, spaces, m, si, sj, cpsp, psi)
    sgop_c2 = timed(io, "pair_segment_C2") do
        BuildSegOperators([spaces[si+1], spaces[sj+1]], m.cpd_c2)
    end
    cpop_c2 = timed(io, "C2_assembly") do
        BuildCompOperator(cpsp, m.cpd_c2, sgop_c2)
    end
    timed(io, "C2_matvec") do
        cpop_c2 * psi
    end
end

function phased_pair(io, spaces, m, si, sj, ell)
    cpsp, psi, hpsi = h_phase(io, spaces, m, si, sj, ell)
    timed(io, "release_H_gc") do
        GC.gc(true)
    end
    c2psi = c2_phase(io, spaces, m, si, sj, cpsp, psi)
    return cpsp.dim, psi, hpsi, c2psi
end

function write_vector(path, v)
    open(path, "w") do io
        write(io, v)
    end
    sha_file(path)
end

function main(args=ARGS)
    length(args) == 8 || error("Usage: phase_pair.jl baseline|phased N g sA sB L segment_checkpoint output_dir")
    mode, nm_text, g_text, si_text, sj_text, ell_text, segment_path, outdir = args
    mode in ("baseline", "phased") || error("Mode must be baseline or phased")
    nm, g = parse(Int, nm_text), parse(Float64, g_text)
    si, sj, ell = parse(Int, si_text), parse(Int, sj_text), parse(Int, ell_text)
    nm >= 4 && 0 <= si <= sj <= 2 && ell >= 0 || error("Invalid block")
    isfinite(g) || error("Invalid coupling")
    expected_threads = parse(Int, get(ENV, "PHASE_EXPECT_THREADS", string(Threads.nthreads())))
    expected_blas = parse(Int, get(ENV, "PHASE_EXPECT_BLAS_THREADS", string(BLAS.get_num_threads())))
    Threads.nthreads() == expected_threads || error("Julia thread count mismatch")
    BLAS.get_num_threads() == expected_blas || error("BLAS thread count mismatch")
    !ispath(outdir) || error("Output exists: $outdir")
    mkpath(outdir)
    started = time()
    open(joinpath(outdir, "stages.tsv"), "w") do log
        println(log, "stage\tphase\twall_s\tVmRSS_kib\tVmHWM_kib\tdetail")
        event(log, "run", "begin")
        spaces, segment_sha = timed(log, "segment_load") do
            checked_segment_checkpoint(segment_path, nm)
        end
        m = timed(log, "model_setup") do
            model(nm, g)
        end
        dim, psi, hpsi, c2psi = mode == "baseline" ?
            baseline_pair(log, spaces, m, si, sj, ell) :
            phased_pair(log, spaces, m, si, sj, ell)
        dim > 0 && length(psi) == dim && length(hpsi) == dim && length(c2psi) == dim ||
            error("Unexpected vector shape")
        nm == 11 && si == 1 && sj == 2 && ell == 2 && dim != 8_488_658 &&
            error("N11 (1,2,L2) dimension differs from accepted checkpoint")
        all(isfinite, hpsi) && all(isfinite, c2psi) || error("Nonfinite operator action")
        psi_sha = write_vector(joinpath(outdir, "psi.f64"), psi)
        hpsi_sha = write_vector(joinpath(outdir, "hpsi.f64"), hpsi)
        c2psi_sha = write_vector(joinpath(outdir, "c2psi.f64"), c2psi)
        rss, hwm = memory_kib()
        open(joinpath(outdir, "receipt.tsv"), "w") do receipt
            println(receipt, "key\tvalue")
            for (key, value) in (
                "mode"=>mode, "N"=>nm, "g"=>@sprintf("%.17g", g),
                "sA"=>si, "sB"=>sj, "L"=>ell, "dimension"=>dim,
                "segment_payload_sha256"=>segment_sha,
                "frozen_runner_sha256"=>sha_file(FROZEN_RUNNER),
                "c2_helper_sha256"=>sha_file(C2_HELPER),
                "package_source_tree_sha256"=>source_tree_sha(dirname(pathof(FuzzifiED))),
                "harness_sha256"=>sha_file(@__FILE__),
                "julia_version"=>string(VERSION),
                "julia_threads"=>Threads.nthreads(),
                "blas_threads"=>BLAS.get_num_threads(),
                "psi_sha256"=>psi_sha, "hpsi_sha256"=>hpsi_sha,
                "c2psi_sha256"=>c2psi_sha,
                "psi_norm"=>@sprintf("%.17g", norm(psi)),
                "hpsi_norm"=>@sprintf("%.17g", norm(hpsi)),
                "c2psi_norm"=>@sprintf("%.17g", norm(c2psi)),
                "wall_s"=>@sprintf("%.6f", time() - started),
                "VmRSS_kib"=>rss, "VmHWM_kib"=>hwm)
                println(receipt, key, '\t', value)
            end
        end
        event(log, "run", "done", started)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
