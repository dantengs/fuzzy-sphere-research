#!/usr/bin/env julia

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Printf
using Random
using SHA
using TOML

length(ARGS) == 1 || error("usage: benchmark_ising_channel.jl output.toml")
nm = 18
h = 3.153
nev = 2
projection = "none"
output = abspath(ARGS[1])
Sys.islinux() || error("this RSS benchmark requires /proc/self/status")

FuzzifiED.ElementType = Float64
FuzzifiED.NumThreads = parse(Int, get(ENV, "SO3LVER_WORKERS", string(Threads.nthreads())))
1 <= FuzzifiED.NumThreads <= Threads.nthreads() || error("invalid worker count")
BLAS.set_num_threads(parse(Int, get(ENV, "ZHOU_BLAS_THREADS", "1")))

root = normpath(get(ENV, "SO3LVER_ROOT", joinpath(@__DIR__, "..")))
archive = joinpath(root, "upstream", "FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz")
archive_sha = "f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8"
bytes2hex(open(sha256, archive)) == archive_sha || error("pinned archive SHA-256 differs")
source = realpath(get(ENV, "SO3LVER_SOURCE", joinpath(root, "upstream", "FuzzifiED.jl", "src", "FuzzifiED.jl")))
realpath(pathof(FuzzifiED)) == source || error("FuzzifiED was not loaded from the requested source")
comp_sources = unique(realpath(String(m.file)) for m in methods(BuildCompOperator)
    if endswith(String(m.file), "comp_operator.jl"))
length(comp_sources) == 1 || error("cannot identify the loaded comp_operator.jl")
comp_source = only(comp_sources)
comp_source == realpath(joinpath(dirname(source), "so3lver", "core", "comp_operator.jl")) ||
    error("loaded composite-operator method uses another source")
model_description = "N=18;h=3.153;V0=4.75;V1=1;L=0;ising_parity=1;projection=none;shift=-1000"

function memory_kib(field)
    for line in eachline("/proc/self/status")
        startswith(line, field * ":") || continue
        return parse(Int, split(line)[2])
    end
    return -1
end

result = Dict{String,Any}(
    "status" => "running", "N" => nm, "h" => h, "V0" => 4.75,
    "V1" => 1.0, "nev" => nev, "L" => 0, "ising_parity" => 1,
    "projection" => projection, "julia_threads" => Threads.nthreads(),
    "matvec_workers" => FuzzifiED.NumThreads,
    "blas_threads" => BLAS.get_num_threads(), "host" => gethostname(),
    "julia_version" => string(VERSION), "fuzzified_version" => "2.0.1",
    "upstream_commit" => "877d1403f97a7044645af48df5caa8cd0e211a8a",
    "upstream_archive_sha256" => archive_sha,
    "fuzzified_source" => source,
    "comp_operator_method_source" => comp_source,
    "comp_operator_method_source_sha256" => bytes2hex(open(sha256, comp_source)),
    "model_description_sha256" => bytes2hex(sha256(model_description)),
    "energy_shift" => -1000.0, "stages" => Dict{String,Any}(),
)

function save_result!()
    mkpath(dirname(output))
    open(output, "w") do io
        TOML.print(io, result)
    end
end

function stage!(f, name)
    println("BEGIN ", name, " ", time()); flush(stdout)
    value, seconds, bytes, gc_seconds, _ = @timed f()
    result["stages"][name] = Dict(
        "seconds" => seconds, "allocated_bytes" => bytes,
        "gc_seconds" => gc_seconds, "vmrss_kib" => memory_kib("VmRSS"),
        "vmhwm_kib" => memory_kib("VmHWM"),
    )
    save_result!()
    @printf("END %s seconds=%.3f allocated_gib=%.3f gc_seconds=%.3f vmhwm_gib=%.3f\n",
            name, seconds, bytes / 2.0^30, gc_seconds,
            memory_kib("VmHWM") / 2.0^20)
    flush(stdout)
    return value
end

println("SO3lver Ising N=$nm h=$h nev=$nev projection=$projection threads=$(Threads.nthreads())")
flush(stdout)
save_result!()

cpd_hmt, tms_lzlp_pt, sec_pt, sec_tot, qnf, sec_cnx_ph = stage!("model_setup") do
    ne = nm
    s = (nm - 1) / 2
    Z = 0
    qnd_pt = [GetNeQNDiag(nm), GetLz2QNDiag(nm, 1)]
    sec_pt = stack([[ne1, Z] for ne1 in Z:2:ne])
    sec_tot = [ne, 0]
    c = GetElectronMod(nm, 1, 1)
    cpd_int_0 = CoupleDecomps([c' * c, c' * c],
                              ConvPsPot(RecoupleAngMom(s, [2.0]))...,
                              zeros(Int64, 2, 2))
    cpd_int_1 = CoupleDecomps([c' * c', c * c],
                              ConvPsPot(s, [0, -1/2])..., [2 -2; 0 0]) +
                CoupleDecomps([c * c, c' * c'],
                              ConvPsPot(s, [0, -1/2])..., [-2 2; 0 0]) +
                SingleSegCouple(2, 1, GetDenIntTerms(nm, 1, [0, 1/2]), zeros(Int64, 2)) +
                SingleSegCouple(2, 2, GetDenIntTerms(nm, 1, [0, 1/2]), zeros(Int64, 2))
    cpd_h = SingleSegCouple(2, 1, GetPolTerms(nm, 1), zeros(Int64, 2)) -
            SingleSegCouple(2, 2, GetPolTerms(nm, 1), zeros(Int64, 2))
    cpd_hmt = 4.75 * cpd_int_0 + cpd_int_1 - h * cpd_h -
              1000 * one(CoupleDecomps, 2, 2)
    qnf = GetParityQNOffd(nm, 1) * GetRotyQNOffd(nm, 1)
    sec_cnx_ph = collect(size(sec_pt, 2):-1:1)
    (cpd_hmt, GetLzLpTerms(nm, 1), sec_pt, sec_tot, qnf, sec_cnx_ph)
end

qnd_pt = [GetNeQNDiag(nm), GetLz2QNDiag(nm, 1)]
sgsp = stage!("segment_space") do
    BuildSegSpace(nm, sec_pt, qnd_pt, tms_lzlp_pt)
end
cpsp = stage!("composite_space") do
    BuildCompSpace([sgsp, sgsp], sec_tot, 0)
end
result["dimension"] = cpsp.dim
cpsp.dim == 217548 || error("unexpected N=18 L=0 Ising-even block dimension")
save_result!()
println("COMPOSITE_DIM ", cpsp.dim); flush(stdout)

cpop_hmt = stage!("hamiltonian_operator") do
    BuildCompOperator(cpsp, cpd_hmt; ident_seg = [1, 1])
end

Random.seed!(20260923 + nm)
x_probe = randn(cpsp.dim)
x_probe ./= norm(x_probe)
result["probe_vector_sha256"] = bytes2hex(sha256(reinterpret(UInt8, x_probe)))
warm_output = cpop_hmt * x_probe
result["warm_output_norm"] = norm(warm_output)
nprobe = parse(Int, get(ENV, "SO3LVER_NPROBE", "30"))
nprobe >= 1 || error("SO3LVER_NPROBE must be positive")
GC.gc()
result["matvec_live_rss_before_bytes"] = 1024 * memory_kib("VmRSS")
result["matvec_process_hwm_before_bytes"] = 1024 * memory_kib("VmHWM")
_, seconds, bytes, gc_seconds, _ = @timed begin
    for _ in 1:nprobe
        cpop_hmt * x_probe
    end
end
result["matvec_live_rss_after_bytes"] = 1024 * memory_kib("VmRSS")
result["matvec_process_hwm_after_bytes"] = 1024 * memory_kib("VmHWM")
result["matvec_repetitions"] = nprobe
result["matvec_total_seconds"] = seconds
result["matvec_seconds_each"] = seconds / nprobe
result["matvec_allocated_bytes_each"] = bytes / nprobe
result["matvec_gc_seconds"] = gc_seconds
save_result!()
@printf("MATVEC repeats=%d avg_ms=%.3f allocated_mib_each=%.3f live_before_gib=%.3f live_after_gib=%.3f hwm_gib=%.3f\n",
        nprobe, 1000 * seconds / nprobe, bytes / nprobe / 2.0^20,
        result["matvec_live_rss_before_bytes"] / 2.0^30,
        result["matvec_live_rss_after_bytes"] / 2.0^30,
        result["matvec_process_hwm_after_bytes"] / 2.0^30)
flush(stdout)

project = identity
if projection == "particle_hole_even"
    project = stage!("particle_hole_projector") do
        sgop_ph = BuildTransfSegOperator(sgsp, qnf, sec_cnx_ph)
        cpop_ph = BuildCompOperator(cpsp, one(CoupleDecomps, 2, 2),
                                    SegOperator[sgop_ph; sgop_ph;;], 0)
        P = 0
        Z = 0
        l = 0
        st -> (st .+ PermFirstSecondSegs(cpsp, cpop_ph * st) *
               (-1)^(nm ÷ 2 + P + Z + l)) ./ 2
    end
end

Random.seed!(20260923 + nm)
energies, states = stage!("eigensolve") do
    GetEigensystem(cpop_hmt, nev; issymmetric = true, proj_sym = project,
                   tol = 1e-9, ncv = max(20, 2 * nev))
end
result["raw_eigenvalues"] = collect(real.(energies))
result["physical_eigenvalues"] = collect(real.(energies .+ 1000.0))
isapprox(result["physical_eigenvalues"][1], -26.49149552728; atol=1e-8, rtol=0) ||
    error("N=18 ground energy differs from the pinned control")
result["status"] = "eigensolved"
save_result!()
println("PHYSICAL_EIGENVALUES ", result["physical_eigenvalues"]); flush(stdout)

if nm <= 18
    residuals = stage!("residuals") do
        [norm(cpop_hmt * states[:, i] - energies[i] * states[:, i]) /
         max(1.0, abs(energies[i])) for i in eachindex(energies)]
    end
    result["relative_residuals"] = residuals
    maximum(residuals) <= 1e-8 || error("an eigensolver residual exceeds 1e-8")
end
result["process_peak_rss_final_bytes"] = 1024 * memory_kib("VmHWM")
result["status"] = "complete"
save_result!()
println("COMPLETE ", output); flush(stdout)
