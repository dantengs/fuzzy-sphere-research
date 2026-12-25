#!/usr/bin/env julia

# Small, frozen-basis SO(5) DQCP assembly check. Run in isolated Julia processes
# for pinned and patched FuzzifiED packages; no large-N build is involved.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Logging
using Random
using Serialization
using SHA
using TOML

length(ARGS) == 4 || error("usage: check_comp_operator_assembly_cap.jl pinned|bounded|combined basis.bin output.toml 1,4,16")
variant, basis_path, output_path, requested = ARGS
variant in ("pinned", "bounded", "combined") || error("invalid variant")
workers = parse.(Int64, split(requested, ','))
all(w -> 1 <= w <= Threads.nthreads(), workers) || error("invalid requested workers")
Sys.islinux() || error("RSS sampling requires Linux")

FuzzifiED.ElementType = Float64
FuzzifiED.NumThreads = 4 # Segment-operator generation is outside this assembly test.
BLAS.set_num_threads(1)

mutable struct AssemblyLogger <: AbstractLogger
    counts::Vector{Tuple{Int64,Int64}}
end
Logging.min_enabled_level(::AssemblyLogger) = Logging.Debug
Logging.shouldlog(::AssemblyLogger, level, _module, group, id) = true
Logging.catch_exceptions(::AssemblyLogger) = false
function Logging.handle_message(logger::AssemblyLogger, level, message, _module, group, id, file, line; kwargs...)
    message == "COMP_OPERATOR_ASSEMBLY_WORKERS" || return
    values = (; kwargs...)
    push!(logger.counts, (values.connectivity, values.recoupling))
end

function rss_bytes(field)
    for line in eachline("/proc/self/status")
        startswith(line, field * ":") || continue
        return 1024 * parse(Int64, split(line)[2])
    end
    error("missing $field")
end

function build_and_record(f)
    GC.gc()
    before = rss_bytes("VmRSS")
    logger = AssemblyLogger(Tuple{Int64,Int64}[])
    (operator, elapsed, allocated, _, _) = @timed with_logger(f, logger)
    return operator, Dict{String,Any}(
        "seconds" => elapsed,
        "allocated_bytes" => allocated,
        "rss_before_bytes" => before,
        "rss_after_bytes" => rss_bytes("VmRSS"),
        "hwm_after_bytes" => rss_bytes("VmHWM"),
        "spawned_worker_counts" => [[a, b] for (a, b) in logger.counts],
    )
end

function operator_snapshot(cpop, x)
    Random.seed!(20260923)
    energies, states = GetEigensystem(cpop, 2; issymmetric=true, tol=1e-9,
                                     ncv=20, num_th=4, disp_std=false)
    residuals = [norm(*(cpop, states[:, i]; num_th=4) - energies[i] * states[:, i]) /
                 max(1.0, abs(energies[i])) for i in eachindex(energies)]
    return Dict{String,Any}(
        "colptr" => vec(cpop.colptr),
        "rowid" => cpop.rowid,
        "idel" => [vec(m) for m in cpop.idel],
        "mat9j_shapes" => [[[size(m, 1), size(m, 2)] for m in ch] for ch in cpop.mat9j],
        "mat9j_values" => [[vec(m) for m in ch] for ch in cpop.mat9j],
        "wklist" => [[j, d, e] for (j, d, e) in cpop.wklist],
        "matvec" => collect(*(cpop, x; num_th=4)),
        "energies" => collect(real.(energies)),
        "residuals" => residuals,
    )
end

source = realpath(pathof(FuzzifiED))
comp_source = realpath(joinpath(dirname(source), "so3lver", "core", "comp_operator.jl"))
basis_sha = bytes2hex(open(sha256, basis_path))
sgsp = deserialize(basis_path)
selected = [sgsp[1], sgsp[1]]
nm = 6
ne = 2nm
s = (nm - 1) / 2
sec_tot = [ne, 0, 0]
Δ = GetPairingMod(nm, 2, [0 1; 0 0])
n = GetDensityMod(nm, 2, [1 0; 0 1])
cpd_nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
         SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
         2 * CoupleDecomps([n, n], ConvPsPot(RecoupleAngMom(s, [1]))...,
                           [0 0; 0 0; 0 0])
cpd_pair = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
           SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
           CoupleDecomps([Δ', Δ], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
           CoupleDecomps([Δ, Δ'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
cpd = cpd_nn - 0.9 * cpd_pair
cpsp = BuildCompSpace(selected, sec_tot, 0; disp_std=false)
sgop = BuildSegOperators(selected, cpd; num_th=4, disp_std=false)
Random.seed!(20260923 + nm)
x = randn(cpsp.dim)
x ./= norm(x)

result = Dict{String,Any}(
    "variant" => variant, "julia_threads" => Threads.nthreads(),
    "basis_sha256" => basis_sha, "dimension" => cpsp.dim,
    "probe_sha256" => bytes2hex(sha256(reinterpret(UInt8, x))),
    "source_sha256" => bytes2hex(open(sha256, comp_source)),
    "requested_workers" => workers, "channels" => length(cpd),
    "sector_channel_pairs" => size(cpsp.idsec, 2) * length(cpd),
    "builds" => Dict{String,Any}(),
)

if variant == "pinned"
    builder = () -> BuildCompOperator(cpsp, cpd, sgop)
    build_and_record(builder) # Compile the measured call path.
    cpop, measurement = build_and_record(builder)
    measurement["operator"] = operator_snapshot(cpop, x)
    result["builds"]["pinned"] = measurement
else
    for requested_workers in workers
        local builder, cpop, measurement
        builder = () -> BuildCompOperator(cpsp, cpd, sgop; num_th=requested_workers)
        build_and_record(builder)
        cpop, measurement = build_and_record(builder)
        expected = [min(requested_workers, length(cpd)),
                    min(requested_workers, result["sector_channel_pairs"])]
        measurement["spawned_worker_counts"] == [expected] ||
            error("unexpected assembly worker count at num_th=$requested_workers")
        measurement["operator"] = operator_snapshot(cpop, x)
        result["builds"][string(requested_workers)] = measurement
    end
    # The nonpositive clamp and both overload families must forward num_th.
    clamped, clamp_measurement = build_and_record(() -> BuildCompOperator(cpsp, cpd, sgop; num_th=0))
    clamp_measurement["spawned_worker_counts"] == [[1, 1]] || error("num_th=0 did not clamp")
    result["clamped_operator"] = operator_snapshot(clamped, x)
    via_build, forwarded = build_and_record(() -> BuildCompOperator(
        cpsp, cpd; num_th=4, ident_seg=[1, 2]))
    forwarded["spawned_worker_counts"] == [[min(4, length(cpd)), 4]] ||
        error("non-prebuilt overload failed to forward num_th")
    result["nonprebuilt_operator"] = operator_snapshot(via_build, x)
    via_build_one, forwarded_one = build_and_record(() -> BuildCompOperator(
        cpsp, cpd; num_th=1, ident_seg=[1, 2]))
    forwarded_one["spawned_worker_counts"] == [[1, 1]] ||
        error("non-prebuilt overload failed at num_th=1")
    result["nonprebuilt_one_operator"] = operator_snapshot(via_build_one, x)
    via_build_zero, forwarded_zero = build_and_record(() -> BuildCompOperator(
        cpsp, cpd; num_th=0, ident_seg=[1, 2]))
    forwarded_zero["spawned_worker_counts"] == [[1, 1]] ||
        error("non-prebuilt overload failed to clamp num_th=0")
    result["nonprebuilt_zero_operator"] = operator_snapshot(via_build_zero, x)
    empty_sgop = Matrix{SegOperator}(undef, cpsp.np, 0)
    empty_cpop, empty_measurement = build_and_record(() -> BuildCompOperator(
        cpsp, CoupleDecomps(), empty_sgop; num_th=0))
    empty_measurement["spawned_worker_counts"] == [[0, 0]] ||
        error("empty assembly spawned workers")
    result["empty_output_norm"] = norm(*(empty_cpop, x; num_th=1))
end

result["assembly_measurement_policy"] = "one matching discarded @timed build before each measured worker count"
open(output_path, "w") do io
    TOML.print(io, result)
end
println("COMPLETE ", output_path)
