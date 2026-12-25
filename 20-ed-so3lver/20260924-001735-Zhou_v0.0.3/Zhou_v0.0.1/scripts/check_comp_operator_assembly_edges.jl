#!/usr/bin/env julia

# Small ComplexF64 rectangular identity-operator assembly edge check.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Logging
using Random
using Serialization
using SHA
using TOML

length(ARGS) == 4 || error("usage: check_comp_operator_assembly_edges.jl pinned|combined basis.bin output.toml num_th")
variant, basis_path, output_path, worker_arg = ARGS
variant in ("pinned", "combined") || error("invalid variant")
workers = parse(Int64, worker_arg)
FuzzifiED.ElementType = ComplexF64
FuzzifiED.NumThreads = 4
BLAS.set_num_threads(1)

function complex_space(real_space)
    sts = [ComplexF64.(mat) for mat in real_space.sts]
    sts1 = Vector{Matrix{ComplexF64}}(undef, length(real_space.sts1))
    for i in eachindex(sts1)
        isassigned(real_space.sts1, i) && (sts1[i] = ComplexF64.(real_space.sts1[i]))
    end
    return SegSpace{ComplexF64}(real_space.sec, real_space.sec_modul,
        real_space.l_rng, real_space.l_lookup, real_space.ptr_st,
        real_space.bs, real_space.bs1, sts, sts1)
end

real_space = deserialize(basis_path)[1]
seg = complex_space(real_space)
selected = [seg, seg]
cpspd = BuildCompSpace(selected, [12, 0, 0], 0; disp_std=false)
target_sectors = cpspd.idsec[:, 1:min(4, size(cpspd.idsec, 2))]
cpspf = BuildCompSpace(selected, target_sectors, 0; disp_std=false)
cpd = one(CoupleDecomps, 2, 3)
sgop = BuildSegOperators(selected, cpd; num_th=1, disp_std=false)
Random.seed!(20260923)
x = randn(ComplexF64, cpspd.dim)
x ./= norm(x)

if variant == "pinned"
    cpop = BuildCompOperator(cpspd, cpspf, cpd, sgop, 0; disp_std=false)
    counts = Int64[]
else
    # Captured via the source's post-assembly debug event.
    io = IOBuffer()
    cpop = with_logger(SimpleLogger(io, Logging.Debug)) do
        BuildCompOperator(cpspd, cpspf, cpd, sgop, 0;
                          disp_std=false, num_th=workers)
    end
    msg = String(take!(io))
    m = match(r"connectivity = (\d+).*recoupling = (\d+)"s, msg)
    m === nothing && error("missing assembly task count: $msg")
    counts = parse.(Int64, [m.captures[1], m.captures[2]])
    counts == [1, min(workers, size(cpspd.idsec, 2))] ||
        error("unexpected rectangular assembly task count: $counts")
end

y = *(cpop, x; num_th=4)
result = Dict{String,Any}(
    "variant" => variant, "source_sha256" => bytes2hex(open(sha256,
        joinpath(dirname(realpath(pathof(FuzzifiED))), "so3lver", "core", "comp_operator.jl"))),
    "basis_sha256" => bytes2hex(open(sha256, basis_path)),
    "input_dimension" => cpspd.dim, "output_dimension" => cpspf.dim,
    "julia_threads" => Threads.nthreads(), "requested_workers" => workers,
    "spawned_worker_counts" => counts,
    "colptr" => vec(cpop.colptr), "rowid" => cpop.rowid,
    "idel" => [vec(mat) for mat in cpop.idel],
    "mat9j_shapes" => [[[size(mat, 1), size(mat, 2)] for mat in ch] for ch in cpop.mat9j],
    "mat9j_values" => [[vec(mat) for mat in ch] for ch in cpop.mat9j],
    "output_real" => real.(y), "output_imag" => imag.(y),
)
open(output_path, "w") do io
    TOML.print(io, result)
end
println("COMPLETE ", output_path)
