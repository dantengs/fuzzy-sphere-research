#!/usr/bin/env julia

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Printf
using Random
using TOML

length(ARGS) == 5 || error("usage: run_ising.jl N h nev projection output.toml")
nm = parse(Int, ARGS[1])
h = parse(Float64, ARGS[2])
nev = parse(Int, ARGS[3])
projection = ARGS[4]
projection in ("none", "particle_hole_even") || error("invalid projection")
output = ARGS[5]
iseven(nm) || error("the pinned upstream Ising benchmark supports even N only")

FuzzifiED.ElementType = Float64
build_workers = parse(Int, get(ENV, "SO3LVER_BUILD_WORKERS", "64"))
1 <= build_workers <= Threads.nthreads() || error("invalid build worker count")
FuzzifiED.NumThreads = build_workers
BLAS.set_num_threads(parse(Int, get(ENV, "ZHOU_BLAS_THREADS", "1")))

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
    "projection" => projection, "threads" => Threads.nthreads(),
    "build_workers" => build_workers, "solve_workers" => Threads.nthreads(),
    "blas_threads" => BLAS.get_num_threads(), "host" => gethostname(),
    "julia_version" => string(VERSION), "fuzzified_version" => "2.0.1",
    "upstream_commit" => "877d1403f97a7044645af48df5caa8cd0e211a8a",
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
save_result!()
println("COMPOSITE_DIM ", cpsp.dim); flush(stdout)

cpop_hmt = stage!("hamiltonian_operator") do
    BuildCompOperator(cpsp, cpd_hmt; ident_seg = [1, 1])
end
GC.gc(true)
result["post_hamiltonian_gc_vmrss_kib"] = memory_kib("VmRSS")
save_result!()

if nm <= 18
    x_probe = randn(cpsp.dim)
    x_probe ./= norm(x_probe)
    cpop_hmt * x_probe
    nprobe = 100
    result["matvec_average_seconds"] = stage!("matvec_100") do
        t0 = time_ns()
        for _ in 1:nprobe
            cpop_hmt * x_probe
        end
        (time_ns() - t0) / 1e9 / nprobe
    end
    save_result!()
end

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
GC.gc(true)
result["post_projector_gc_vmrss_kib"] = memory_kib("VmRSS")
save_result!()

Random.seed!(20260923 + nm)
FuzzifiED.NumThreads = Threads.nthreads()
println("SOLVE_WORKERS ", FuzzifiED.NumThreads); flush(stdout)
energies, states = stage!("eigensolve") do
    GetEigensystem(cpop_hmt, nev; issymmetric = true, proj_sym = project,
                   tol = 1e-9, ncv = max(20, 2 * nev))
end
result["raw_eigenvalues"] = collect(real.(energies))
result["physical_eigenvalues"] = collect(real.(energies .+ 1000.0))
result["status"] = "eigensolved"
save_result!()
println("PHYSICAL_EIGENVALUES ", result["physical_eigenvalues"]); flush(stdout)

if nm <= 18
    residuals = stage!("residuals") do
        [norm(cpop_hmt * states[:, i] - energies[i] * states[:, i]) /
         max(1.0, abs(energies[i])) for i in eachindex(energies)]
    end
    result["relative_residuals"] = residuals
end
result["status"] = "complete"
save_result!()
println("COMPLETE ", output); flush(stdout)
