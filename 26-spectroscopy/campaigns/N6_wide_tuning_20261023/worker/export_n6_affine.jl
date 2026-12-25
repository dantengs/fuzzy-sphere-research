#!/usr/bin/env julia
# Usage: julia --project=PRODUCTION_PROJECT --threads=4 export_n6_affine.jl SOURCE_DIR OUTDIR
# SOURCE_DIR is the frozen Tcc_v0.0.1 directory containing src/Tcc.jl.
# Reuses the production Hamiltonian and Casimir builders. No eigensolver window
# or energy-based Casimir labels are used to export the full dense matrices.

using LinearAlgebra, TOML, SHA, Random, Dates

length(ARGS) == 2 || error("Usage: export_n6_affine.jl SOURCE_DIR OUTDIR")
const SOURCE_DIR = abspath(ARGS[1])
const OUTDIR = abspath(ARGS[2])
const N = 6
const ACT = Threads.nthreads()
const GREF = 0.8614354464649371
const EXPECTED_ENERGIES = Dict(
    "ground" => 8.523480343768544,
    "current" => 12.336422755932201,
    "stress" => 14.242891284357755,
)
const EXPECTED_DIMS = Dict("ground" => 123, "current" => 315,
                           "stress" => 417, "scalar_L1" => 225)
const PINNED = Dict(
    "src/model.jl" => "4a5144bb39250e1f29cff4ae54cb6af4ecaca91157d054d422392fbc66834068",
    "src/tuning.jl" => "ab09d832a7eaba3daabd2e323b58060b2677ab1a697726ac70bb4918c55cb752",
)

isfile(joinpath(SOURCE_DIR, "src", "Tcc.jl")) || error("SOURCE_DIR must contain src/Tcc.jl")
relative_output = relpath(OUTDIR, SOURCE_DIR)
(relative_output == ".." || startswith(relative_output, "../") || startswith(relative_output, "..\\")) ||
    error("OUTDIR must be outside the frozen source tree")
ENDIAN_BOM == 0x04030201 || error("Binary export requires little-endian Float64 host")
include(joinpath(SOURCE_DIR, "src", "Tcc.jl"))
using .Tcc
string(Tcc.TCC_VERSION) == "0.2.7" || error("Expected frozen Tcc v0.2.7")
for (name, expected) in PINNED
    Tcc.file_digest(joinpath(SOURCE_DIR, name)) == expected || error("Frozen source mismatch: $name")
end
BLAS.set_num_threads(ACT)
Tcc.FuzzifiED.NumThreads = ACT
mkpath(OUTDIR)
isfile(joinpath(OUTDIR, "meta.toml")) && error("Refuse to overwrite a completed export")

function dense_action(op, n)
    matrix = Matrix{Float64}(undef, n, n)
    unit = zeros(Float64, n)
    for j in 1:n
        unit[j] = 1.0
        matrix[:, j] = *(op, unit; num_th=ACT)
        unit[j] = 0.0
    end
    matrix
end

function symmetric_checked(matrix, label)
    absolute = maximum(abs, matrix - matrix')
    relative = norm(matrix - matrix') / max(1.0, norm(matrix))
    relative <= 1e-11 || error("Non-symmetric $label: relative error $relative")
    Symmetric((matrix + matrix') / 2), absolute, relative
end

function extra_scalar_L1(cfg, spaces, tpl)
    # Same assembly API and same frozen tpl as tune_blocks; only add L=1.
    lib = Tcc.SegLibrary(builder=:tiled, tile_width=64, workers=ACT, opmat_threads=ACT)
    ss = [spaces[1], spaces[1]]
    sH, fH = Tcc.segops_shared!(lib, ss, tpl.template)
    sC, fC = Tcc.segops_shared!(lib, ss, tpl.c2)
    cp = Tcc.BuildCompSpace(ss, [2N, 0, 0], 2)
    H = Tcc.BuildCompOperator(cp, tpl.template, sH; num_th=ACT)
    C = Tcc.absorb!(Tcc.BuildCompOperator(cp, tpl.c2, sC; num_th=ACT), fC)
    target = (name="scalar_L1", sa=0, sb=0, l=1, c2=0.0)
    Tcc.TuneBlock(target, H, C, fH, cp.dim, nothing)
end

function write_matrix(name, matrix)
    file = name * ".f64"
    path = joinpath(OUTDIR, file)
    ispath(path) && error("Refuse to overwrite matrix $path")
    open(path, "w") do io
        write(io, matrix) # Float64, column-major, no header.
    end
    Dict("file" => file, "sha256" => bytes2hex(sha256(read(path))),
         "rows" => size(matrix, 1), "columns" => size(matrix, 2),
         "bytes" => filesize(path))
end

started = time()
cfg = Dict{String,Any}("N" => N, "native" => ACT, "action" => ACT,
                       "workers" => ACT, "tile" => 64,
                       "tune" => Dict("exchange" => false))
println("BUILD production segment spaces N=$N threads=$ACT"); flush(stdout)
spaces = Tcc.build_segment_spaces(N)
tpl = Tcc.hamiltonian_template(N)
blocks = Tcc.tune_blocks(cfg, spaces, tpl)
blocks["scalar_L1"] = extra_scalar_L1(cfg, spaces, tpl)
block_metadata = Dict{String,Any}()
regression_energies = Dict{String,Float64}()
regression_derivatives = Dict{String,Float64}()

for name in ("ground", "current", "stress", "scalar_L1")
    block = blocks[name]
    block.sector === nothing || error("Full block required; exchange reduction was enabled")
    n = block.dim
    n == EXPECTED_DIMS[name] || error("Unexpected N6 dimension for $name: $n")
    println("EXPORT $name full_dimension=$n"); flush(stdout)
    Tcc.set_tune_g!(block, tpl, 0.0)
    A = dense_action(block.H, n)
    Tcc.set_tune_g!(block, tpl, 1.0)
    H1 = dense_action(block.H, n)
    B = A - H1
    C = dense_action(block.C, n)
    As, asym_abs, asym_rel = symmetric_checked(A, name * " A")
    Bs, bsym_abs, bsym_rel = symmetric_checked(B, name * " B")
    Cs, csym_abs, csym_rel = symmetric_checked(C, name * " C2")
    commA = norm(A * C - C * A)
    commB = norm(B * C - C * B)
    commArel = commA / max(1.0, norm(A) * norm(C))
    commBrel = commB / max(1.0, norm(B) * norm(C))
    max(commArel, commBrel) <= 1e-10 || error("SO(5) commutator gate failed for $name")

    # Independent matvec checks of the affine form at nontrivial g, including 10.
    vector = normalize(randn(MersenneTwister(20261023 + n), n))
    affine_errors = Dict{String,Float64}()
    for g in (GREF, 2.0, 10.0)
        Tcc.set_tune_g!(block, tpl, g)
        direct = *(block.H, vector; num_th=ACT)
        affine_errors[string(g)] = norm(direct - (A - g * B) * vector) / max(1.0, norm(direct))
    end
    maximum(values(affine_errors)) <= 1e-11 || error("Affine Hamiltonian reconstruction failed: $name")

    # Casimir projection precedes energy diagonalization, resolving g=0 SU(4)
    # energy degeneracies without assigning C2 to arbitrary energy eigenvectors.
    casimir = eigen(Cs)
    ids = findall(x -> abs(x - block.t.c2) <= 1e-7, casimir.values)
    isempty(ids) && error("Target Casimir subspace missing for $name")
    Q = casimir.vectors[:, ids]
    projection_residual = norm(C * Q - block.t.c2 * Q)
    projection_residual <= 1e-8 || error("Casimir projection residual failed: $name")
    eig = eigen(Symmetric(Q' * (As - GREF * Bs) * Q))
    energy = eig.values[1]
    psi = Q * eig.vectors[:, 1]
    hres = norm((A - GREF * B) * psi - energy * psi)
    hres <= 1e-8 || error("Regression H residual failed: $name")
    derivative = -dot(psi, B * psi)
    regression = Dict{String,Any}("g" => GREF, "energy" => energy,
        "dE_dg_Hellmann_Feynman" => derivative, "absolute_H_residual" => hres,
        "C2" => block.t.c2, "projected_dimension" => length(ids),
        "C2_projection_frobenius_residual" => projection_residual,
        "is_matching_anchor" => haskey(EXPECTED_ENERGIES, name))
    if haskey(EXPECTED_ENERGIES, name)
        expected = EXPECTED_ENERGIES[name]
        regression["expected_energy"] = expected
        regression["absolute_energy_error"] = abs(energy - expected)
        abs(energy - expected) <= 1e-8 || error("Frozen N6 energy regression failed: $name")
        regression_energies[name] = energy
        regression_derivatives[name] = derivative
    end
    block_metadata[name] = Dict(
        "sA" => block.t.sa, "sB" => block.t.sb, "L" => block.t.l,
        "target_C2" => block.t.c2, "full_dimension" => n, "exchange_reduced" => false,
        "A" => write_matrix(name * "_A", A), "B" => write_matrix(name * "_B", B),
        "C2" => write_matrix(name * "_C2", C),
        "absolute_symmetry_max_errors" => Dict("A" => asym_abs, "B" => bsym_abs, "C2" => csym_abs),
        "relative_symmetry_frobenius_errors" => Dict("A" => asym_rel, "B" => bsym_rel, "C2" => csym_rel),
        "frobenius_norms" => Dict("A" => norm(A), "B" => norm(B), "C2" => norm(C)),
        "commutators_frobenius_absolute" => Dict("A_C2" => commA, "B_C2" => commB),
        "commutators_frobenius_relative" => Dict("A_C2" => commArel, "B_C2" => commBrel),
        "affine_matvec_relative_errors" => affine_errors,
        "full_C2_eigenvalues" => casimir.values,
        "regression" => regression,
    )
    println("PASS $name target_dimension=$(length(ids)) Eref=$energy Hres=$hres"); flush(stdout)
end

e0, ej, et = (regression_energies[k] for k in ("ground", "current", "stress"))
d0, dj, dt = (regression_derivatives[k] for k in ("ground", "current", "stress"))
gap = ej - e0
gap > 0 || error("Nonpositive current gap in frozen-g regression")
F = 2 * (et - e0) / gap - 3
abs(F) <= 1e-5 || error("Frozen-g F regression failed")
Fprime = 2 * ((dt - d0) * gap - (et - e0) * (dj - d0)) / gap^2
meta = Dict(
    "schema" => "n6-full-affine-production-tcc-v1", "status" => "validated_dense_export",
    "N" => N, "source_dir" => SOURCE_DIR, "tcc_version" => string(Tcc.TCC_VERSION),
    "expected_production_commit" => "232da369f399e6ec09574dc5f1a67df1e6352a6a",
    "source_src_tree_sha256_canonical" => Tcc.tree_digest(joinpath(SOURCE_DIR, "src")),
    "pinned_source_file_sha256_canonical" => PINNED,
    "export_script_sha256" => bytes2hex(sha256(read(@__FILE__))),
    "created_utc" => string(now(UTC)), "elapsed_seconds" => time() - started,
    "julia_version" => string(VERSION), "julia_threads" => ACT, "blas_threads" => BLAS.get_num_threads(),
    "matrix_convention" => "H(g) = A - g*B; A=H(0), B=H(0)-H(1); C2 from production model",
    "binary_format" => "little-endian Float64, column-major (NumPy reshape order=F), no header",
    "scope" => "Three matching anchors plus s0_s0_L1 diagnostics; full C2 retained; global ground not certified",
    "root_function" => "F(g)=(2*E_stress-3*E_current+E_ground)/(E_current-E_ground); require positive current gap",
    "regression" => Dict("g" => GREF, "F" => F, "Fprime_Hellmann_Feynman" => Fprime,
                          "current_gap" => gap, "energies" => regression_energies),
    "blocks" => block_metadata,
)
open(joinpath(OUTDIR, "meta.toml"), "w") do io
    TOML.print(io, meta; sorted=true)
end
println("VALIDATED_DENSE_EXPORT Fref=$F Fprime_HF=$Fprime out=$OUTDIR"); flush(stdout)
