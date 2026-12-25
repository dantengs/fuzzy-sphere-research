module ExactLProjectionPilot

"""Minimal exact-L projection oracle for the real O(5) fuzzy-sphere model.

This pilot deliberately starts from the existing m-scheme operators and
diagonalizes L^2 to obtain exact-L projectors.  It therefore validates the
physics and measures the projected solve size, but it does not claim the
construction-time or operator-storage savings of a native coupled basis.
"""

using Dates
using FuzzifiED
using LinearAlgebra
using Printf
using SparseArrays

include(joinpath(@__DIR__, "O5Phase1Common.jl"))
using .O5Phase1Common

export decompose_exact_l, exact_l_dimension_census, compute_o5_exact_l_pilot,
       write_pilot_outputs, write_census_output

const DEFAULT_L2_TOL = 1e-8
const DEFAULT_NUMERICAL_TOL = 1e-10
const MAX_DENSE_ORACLE_DIMENSION = 6000

function _sector_spec(sector::AbstractString)
    matches = filter(spec -> spec.tag == sector, COARSE_SECTORS)
    length(matches) == 1 || error("unknown sector $sector")
    return only(matches)
end

function _o5_diagonal_quantum_numbers(N::Integer)
    nf, no = 6, 6 * Int(N)
    return [
        GetNeQNDiag(no), GetLz2QNDiag(N, nf),
        GetFlavQNDiag(N, nf, Dict(1 => 1, 2 => -1)),
        GetFlavQNDiag(N, nf, Dict(3 => 1, 4 => -1), 2),
        GetFlavQNDiag(N, nf, Dict(f => 1 for f in 1:5), 0, 2),
    ]
end

"""Count an exact-L block without constructing H or a dense L^2 matrix.

For fixed internal quantum numbers, the number of spin-L multiplets is
`dim(M=L) - dim(M=L+1)`.  Every such multiplet contributes one M=0 vector,
whose pi-rotation eigenvalue is `(-1)^L`; this makes the result directly
comparable with the existing M=0, Ry-resolved production sector.
"""
function exact_l_dimension_census(; N::Integer, sector::AbstractString="00p",
    ell::Integer=0, dense_dimension_cap::Integer=MAX_DENSE_ORACLE_DIMENSION)

    N >= 3 || error("N must be at least 3")
    6 * N <= 63 || error("O(5) Int64 bitstring encoding requires 6*N <= 63")
    ell >= 0 || error("target L must be nonnegative")
    dense_dimension_cap > 0 || error("dense dimension cap must be positive")
    spec = _sector_spec(sector)
    qnd = _o5_diagonal_quantum_numbers(N)
    no, ne = 6 * Int(N), Int(N)

    started = time_ns()
    confs_m0 = Confs(no, [ne, 0, spec.q1, spec.q2, spec.parity], qnd; disp_std=false)
    mscheme_basis = Basis(confs_m0, [spec.ry], [GetRotyQNOffd(N, 6)]; disp_std=false)
    confs_l = Confs(no, [ne, 2 * ell, spec.q1, spec.q2, spec.parity], qnd; disp_std=false)
    confs_lp1 = Confs(no, [ne, 2 * (ell + 1), spec.q1, spec.q2, spec.parity], qnd; disp_std=false)
    dim_m_l = Int(Basis(confs_l).dim)
    dim_m_lp1 = Int(Basis(confs_lp1).dim)
    exact_l_dim_unresolved_ry = dim_m_l - dim_m_lp1
    exact_l_dim_unresolved_ry >= 0 || error("fixed-M dimensions are not monotone")
    target_ry = iseven(ell) ? 1 : -1
    ry_compatible = spec.ry == target_ry
    exact_l_dim = ry_compatible ? exact_l_dim_unresolved_ry : 0
    full_dim = Int(mscheme_basis.dim)
    elapsed = (time_ns() - started) / 1e9
    dense_bytes = Base.checked_mul(8, Base.checked_mul(full_dim, full_dim))

    return Dict{String,Any}(
        "schema_version" => "o5-exact-l-dimension-census-v1",
        "status" => "computed-dimension-census-only",
        "generated_utc" => utc_now(),
        "method" => "exact spin multiplicity dim(M=L)-dim(M=L+1)",
        "claim_scope" => "exact dimension count; no Hamiltonian spectrum and no GPU-memory reduction claim",
        "model" => "O(5) fuzzy-sphere",
        "N" => Int(N),
        "sector" => String(sector),
        "target_ell" => Int(ell),
        "target_l2" => Int(ell * (ell + 1)),
        "sector_ry" => Int(spec.ry),
        "target_ry" => target_ry,
        "ry_compatible" => ry_compatible,
        "fixed_m_l_dimension" => dim_m_l,
        "fixed_m_l_plus_one_dimension" => dim_m_lp1,
        "full_mscheme_dimension" => full_dim,
        "target_exact_l_dimension" => exact_l_dim,
        "vector_dimension_reduction_factor" => exact_l_dim == 0 ? nothing : full_dim / exact_l_dim,
        "full_fp64_state_bytes" => Base.checked_mul(8, full_dim),
        "target_fp64_state_bytes" => Base.checked_mul(8, exact_l_dim),
        "full_dense_matrix_bytes" => dense_bytes,
        "full_dense_matrix_gib" => dense_bytes / 2.0^30,
        "target_dense_h_bytes" => Base.checked_mul(8, Base.checked_mul(exact_l_dim, exact_l_dim)),
        "dense_oracle_dimension_cap" => Int(dense_dimension_cap),
        "dense_projection_oracle_feasible" => full_dim <= dense_dimension_cap,
        "census_seconds" => elapsed,
        "native_exact_l_basis" => false,
        "gpu_backend" => false,
    )
end

function _checked_symmetric_dense(op, label::AbstractString; tol=DEFAULT_NUMERICAL_TOL)
    raw = Matrix{Float64}(SparseMatrixCSC(op))
    defect = norm(raw - raw') / max(norm(raw), 1.0)
    defect <= tol || error("$label is not symmetric: relative defect=$defect")
    return Matrix(Symmetric((raw + raw') / 2)), defect
end

function _ell_from_l2(value::Real; tol=DEFAULT_L2_TOL)
    value >= -tol || error("L2 has a negative eigenvalue outside tolerance: $value")
    ell = round(Int, (-1 + sqrt(max(0.0, 1 + 4 * value))) / 2)
    expected = Float64(ell * (ell + 1))
    abs(value - expected) <= tol * max(1.0, expected) ||
        error("L2 eigenvalue $value is not compatible with integer L(L+1)")
    return ell
end

function _relative_residuals(A::AbstractMatrix{Float64}, values, vectors)
    result = Float64[]
    for j in eachindex(values)
        v = view(vectors, :, j)
        av = A * v
        push!(result, norm(av - values[j] * v) /
            max(norm(av), abs(values[j]), 1.0))
    end
    return result
end

"""Decompose a finite Hamiltonian into numerical eigenspaces of exact L^2.

The returned target spectrum is lifted back to the original m-scheme space and
checked against both H and L^2.  The union of every exact-L block spectrum is
also checked against an independent dense diagonalization of the full H.
"""
function decompose_exact_l(H_input, L2_input, target_ell::Integer;
    l2_tol=DEFAULT_L2_TOL, numerical_tol=DEFAULT_NUMERICAL_TOL)

    target_ell >= 0 || error("target L must be nonnegative")
    H = Matrix{Float64}(H_input)
    L2 = Matrix{Float64}(L2_input)
    size(H, 1) == size(H, 2) || error("H must be square")
    size(L2) == size(H) || error("H and L2 dimensions differ")
    n = size(H, 1)

    h_symmetry_defect = norm(H - H') / max(norm(H), 1.0)
    l2_symmetry_defect = norm(L2 - L2') / max(norm(L2), 1.0)
    h_symmetry_defect <= numerical_tol || error("H is not symmetric")
    l2_symmetry_defect <= numerical_tol || error("L2 is not symmetric")
    H = Matrix(Symmetric((H + H') / 2))
    L2 = Matrix(Symmetric((L2 + L2') / 2))

    commutator_defect = norm(H * L2 - L2 * H) /
        max(norm(H * L2), norm(L2 * H), 1.0)
    commutator_defect <= numerical_tol ||
        error("H and L2 do not commute within tolerance: defect=$commutator_defect")

    l2_factorization = eigen(Symmetric(L2))
    groups = Dict{Int,Vector{Int}}()
    for (index, value) in enumerate(l2_factorization.values)
        ell = _ell_from_l2(value; tol=l2_tol)
        push!(get!(groups, ell, Int[]), index)
    end
    sum(length, values(groups)) == n || error("exact-L projectors are incomplete")
    haskey(groups, Int(target_ell)) ||
        error("target L=$target_ell is absent; available L=$(sort!(collect(keys(groups))))")

    all_block_values = Float64[]
    block_reports = Dict{String,Any}[]
    target_values = Float64[]
    target_vectors = zeros(Float64, n, 0)
    target_h_residuals = Float64[]
    target_l2_residuals = Float64[]
    max_block_invariance_defect = 0.0

    for ell in sort!(collect(keys(groups)))
        indices = groups[ell]
        Q = Matrix(l2_factorization.vectors[:, indices])
        orthogonality_defect = opnorm(Q' * Q - I, 2)
        orthogonality_defect <= numerical_tol ||
            error("L=$ell projector lost orthogonality: defect=$orthogonality_defect")

        raw_projected_h = Q' * H * Q
        projected_h = Matrix(Symmetric((raw_projected_h + raw_projected_h') / 2))
        invariance_defect = norm(H * Q - Q * projected_h) / max(norm(H * Q), 1.0)
        max_block_invariance_defect = max(max_block_invariance_defect, invariance_defect)
        invariance_defect <= numerical_tol ||
            error("L=$ell subspace is not H-invariant: defect=$invariance_defect")

        projected = eigen(Symmetric(projected_h))
        append!(all_block_values, projected.values)
        push!(block_reports, Dict(
            "ell" => ell,
            "l2" => ell * (ell + 1),
            "dimension" => length(indices),
            "fp64_state_bytes" => Base.checked_mul(8, length(indices)),
            "orthogonality_defect" => orthogonality_defect,
            "h_invariance_defect" => invariance_defect,
            "minimum_energy" => first(projected.values),
            "maximum_energy" => last(projected.values),
        ))

        if ell == target_ell
            target_values = Vector{Float64}(projected.values)
            target_vectors = Q * projected.vectors
            target_h_residuals = _relative_residuals(H, target_values, target_vectors)
            target_l2_residuals = _relative_residuals(
                L2, fill(Float64(ell * (ell + 1)), length(target_values)), target_vectors)
        end
    end

    sort!(all_block_values)
    full_values = eigen(Symmetric(H)).values
    length(all_block_values) == length(full_values) || error("block spectrum is incomplete")
    full_spectrum_relative_error = maximum(abs.(all_block_values - full_values) ./
        max.(1.0, abs.(full_values)))
    full_spectrum_relative_error <= numerical_tol ||
        error("union of exact-L spectra disagrees with full H: error=$full_spectrum_relative_error")

    target_dim = length(target_values)
    target_dim > 0 || error("target exact-L block is empty")
    report = Dict{String,Any}(
        "method" => "post-hoc L2 projector oracle in the existing m-scheme basis",
        "claim_scope" => "physical exact-L projected solve; no native-basis construction or GPU-memory claim",
        "full_mscheme_dimension" => n,
        "target_ell" => Int(target_ell),
        "target_l2" => Int(target_ell * (target_ell + 1)),
        "target_exact_l_dimension" => target_dim,
        "vector_dimension_reduction_factor" => n / target_dim,
        "full_fp64_state_bytes" => Base.checked_mul(8, n),
        "target_fp64_state_bytes" => Base.checked_mul(8, target_dim),
        "full_dense_h_bytes" => Base.checked_mul(8, Base.checked_mul(n, n)),
        "target_dense_h_bytes" => Base.checked_mul(8, Base.checked_mul(target_dim, target_dim)),
        "h_symmetry_defect" => h_symmetry_defect,
        "l2_symmetry_defect" => l2_symmetry_defect,
        "commutator_relative_defect" => commutator_defect,
        "max_block_invariance_defect" => max_block_invariance_defect,
        "full_spectrum_relative_error" => full_spectrum_relative_error,
        "max_target_h_residual" => maximum(target_h_residuals),
        "max_target_l2_residual" => maximum(target_l2_residuals),
        "blocks" => block_reports,
    )
    return (
        report=report,
        target_values=target_values,
        target_vectors=target_vectors,
        target_h_residuals=target_h_residuals,
        target_l2_residuals=target_l2_residuals,
        full_values=Vector{Float64}(full_values),
    )
end

"""Run the dense exact-L oracle when the m-scheme dimension is safely capped."""
function compute_o5_exact_l_pilot(; N::Integer=4, sector::AbstractString="00p",
    ell::Integer=0, nev::Integer=8,
    dense_dimension_cap::Integer=MAX_DENSE_ORACLE_DIMENSION)

    nev > 0 || error("nev must be positive")
    spec = _sector_spec(sector)
    census = exact_l_dimension_census(; N=N, sector=sector, ell=ell,
        dense_dimension_cap=dense_dimension_cap)
    census["ry_compatible"] || error("L=$ell belongs to Ry=$(census["target_ry"]), not sector $sector")
    census["dense_projection_oracle_feasible"] || error(
        "m-scheme dimension $(census["full_mscheme_dimension"]) exceeds dense oracle cap " *
        "$dense_dimension_cap; use exact_l_dimension_census instead")

    started = time_ns()
    model = build_o5_sector(N, spec; observables=true)
    build_seconds = (time_ns() - started) / 1e9
    H, h_input_symmetry_defect = _checked_symmetric_dense(model.hmat, "H")
    L2, l2_input_symmetry_defect = _checked_symmetric_dense(model.l2mat, "L2")

    solve_started = time_ns()
    result = decompose_exact_l(H, L2, ell)
    solve_seconds = (time_ns() - solve_started) / 1e9
    published = min(Int(nev), length(result.target_values))
    result.report["target_exact_l_dimension"] == census["target_exact_l_dimension"] ||
        error("L2 projector dimension disagrees with fixed-M multiplicity census")

    report = copy(result.report)
    merge!(report, Dict(
        "schema_version" => "o5-exact-l-minimal-pilot-v1",
        "status" => "computed",
        "generated_utc" => utc_now(),
        "model" => "O(5) fuzzy-sphere",
        "N" => Int(N),
        "sector" => String(sector),
        "requested_states" => Int(nev),
        "published_states" => published,
        "build_seconds" => build_seconds,
        "projection_and_solve_seconds" => solve_seconds,
        "input_h_symmetry_defect" => h_input_symmetry_defect,
        "input_l2_symmetry_defect" => l2_input_symmetry_defect,
        "dimension_census_method" => census["method"],
        "fixed_m_l_dimension" => census["fixed_m_l_dimension"],
        "fixed_m_l_plus_one_dimension" => census["fixed_m_l_plus_one_dimension"],
        "dense_oracle_dimension_cap" => Int(dense_dimension_cap),
        "native_exact_l_basis" => false,
        "gpu_backend" => false,
    ))
    return merge(result, (report=report, published=published))
end

"""Write a compact JSON report and the physically computed target-L energies."""
function write_pilot_outputs(result, output_dir::AbstractString)
    output = abspath(output_dir)
    if ispath(output)
        isdir(output) || error("output exists and is not a directory: $output")
        isempty(readdir(output)) || error("output directory must be empty: $output")
    else
        mkpath(output)
    end

    summary_path = joinpath(output, "summary.json")
    spectrum_path = joinpath(output, "exact_l_spectrum.csv")
    write_json(summary_path, result.report)
    open(spectrum_path, "w") do io
        println(io, "N,sector,L,state,energy,relative_h_residual,relative_l2_residual")
        for state in 1:result.published
            @printf(io, "%d,%s,%d,%d,%.17g,%.17g,%.17g\n",
                result.report["N"], result.report["sector"], result.report["target_ell"],
                state, result.target_values[state], result.target_h_residuals[state],
                result.target_l2_residuals[state])
        end
    end
    return (summary=summary_path, spectrum=spectrum_path)
end

"""Write a dimension-only report for sizes that the dense oracle rejects."""
function write_census_output(report::AbstractDict, output_dir::AbstractString)
    output = abspath(output_dir)
    if ispath(output)
        isdir(output) || error("output exists and is not a directory: $output")
        isempty(readdir(output)) || error("output directory must be empty: $output")
    else
        mkpath(output)
    end
    summary_path = joinpath(output, "summary.json")
    write_json(summary_path, report)
    return (summary=summary_path,)
end

end # module
