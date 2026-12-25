module OldMSchemeExactLOracle

"""Independent low-N old-m-scheme exact-L oracle for the ordinary O(5) model.

This is deliberately separate from the native J-scheme implementation.  It
constructs the six-flavour M=0/Ry block directly with FuzzifiED, materializes
each physical Hamiltonian contribution, and projects those dense matrices into
an exact-L eigenspace of the independently materialized L² operator.

The L² eigensolver can choose arbitrary coordinates inside a degenerate
eigenspace.  Consequently this oracle treats the ambient-space projector and
projected spectra as evidence.  It creates a reproducible coordinate frame by
ordered projected-coordinate Gram--Schmidt only to expose projected matrices;
it intentionally does not freeze hashes of those coordinates.
"""

using FuzzifiED
using LinearAlgebra
using Printf
using SHA
using SparseArrays

include(joinpath(@__DIR__, "O5Phase1Common.jl"))
using .O5Phase1Common: COARSE_SECTORS, write_json, utc_now

export old_mscheme_exact_l_oracle, write_old_mscheme_oracle,
       verify_oracle_mutation_guards!

const ORACLE_NUMERICAL_TOL = 1e-10
const ORACLE_L2_TOL = 1e-8

function _sector_spec(sector::AbstractString)
    matches = filter(spec -> spec.tag == sector, COARSE_SECTORS)
    length(matches) == 1 || error("unknown O(5) sector $sector")
    return only(matches)
end

function _matrix_unit(nf::Integer, i::Integer, j::Integer)
    result = zeros(Float64, nf, nf)
    result[i, j] = 1.0
    return result
end

"""Build the old M=0/Ry block without using any native exact-L code."""
function _old_mscheme_terms(N::Integer, spec)
    N == 4 || error("this deterministic low-N oracle fixture is intentionally fixed at N=4")
    nf, no, ne = 6, 6 * N, N
    FuzzifiED.ElementType = Float64
    FuzzifiED.ObsNormRadSq = N
    qnd = [
        GetNeQNDiag(no), GetLz2QNDiag(N, nf),
        GetFlavQNDiag(N, nf, Dict(1 => 1, 2 => -1)),
        GetFlavQNDiag(N, nf, Dict(3 => 1, 4 => -1), 2),
        GetFlavQNDiag(N, nf, Dict(f => 1 for f in 1:5), 0, 2),
    ]
    confs = Confs(no, [ne, 0, spec.q1, spec.q2, spec.parity], qnd; disp_std=false)
    basis = Basis(confs, [spec.ry], [GetRotyQNOffd(N, nf)]; disp_std=false)

    matu = Matrix{ComplexF64}(I, nf, nf)
    for i in (1, 3)
        matu[i:i+1, i:i+1] = [1 / sqrt(2) 1 / sqrt(2); im / sqrt(2) -im / sqrt(2)]
    end
    mat0 = _matrix_unit(nf, nf, nf)
    matv = [matu' * (_matrix_unit(nf, i, nf) + _matrix_unit(nf, nf, i)) * matu
            for i in 1:5]
    density = GetIntegral(GetDensityObs(N, nf)' * GetDensityObs(N, nf))
    gradient = GetIntegral(GetDensityObs.(N, nf, matv)' * Laplacian.(GetDensityObs.(N, nf, matv)))
    field = GetPolTerms(N, nf, mat0)
    l2 = GetL2Terms(N, nf)
    return (basis=basis, density=density, gradient=gradient, field=field, l2=l2)
end

function _dense_symmetric(basis, terms, label::AbstractString; tol=ORACLE_NUMERICAL_TOL)
    raw = Matrix{Float64}(SparseMatrixCSC(OpMat(Operator(basis, terms); disp_std=false)))
    defect = norm(raw - raw') / max(norm(raw), 1.0)
    defect <= tol || error("$label is not Hermitian in the old m-scheme: defect=$defect")
    return Matrix(Symmetric((raw + raw') / 2)), defect
end

function _ell_from_l2(value::Real; tol=ORACLE_L2_TOL)
    value >= -tol || error("L² has a negative eigenvalue outside tolerance: $value")
    ell = round(Int, (-1 + sqrt(max(0.0, 1 + 4 * value))) / 2)
    target = Float64(ell * (ell + 1))
    abs(value - target) <= tol * max(1.0, target) ||
        error("L² eigenvalue $value is not an integer L(L+1)")
    return ell
end

"""Canonical frame for a projector, invariant under rotations of input eigenvectors."""
function _canonical_subspace_basis(P::AbstractMatrix{Float64}, rank::Integer;
    tol=ORACLE_NUMERICAL_TOL)
    n = size(P, 1)
    size(P, 2) == n || error("projector must be square")
    Q = zeros(Float64, n, rank)
    count = 0
    for coordinate in 1:n
        candidate = Vector{Float64}(view(P, :, coordinate))
        for _ in 1:2 # reorthogonalize, while retaining a fixed coordinate order
            count == 0 && break
            candidate .-= Q[:, 1:count] * (Q[:, 1:count]' * candidate)
        end
        candidate_norm = norm(candidate)
        candidate_norm > tol || continue
        count += 1
        candidate ./= candidate_norm
        first_nonzero = findfirst(x -> abs(x) > tol, candidate)
        first_nonzero === nothing && error("canonical projector coordinate unexpectedly vanished")
        candidate[first_nonzero] < 0 && (candidate .*= -1)
        Q[:, count] = candidate
        count == rank && break
    end
    count == rank || error("projector rank $rank could not be recovered in canonical coordinates")
    defect = opnorm(Q' * Q - I, 2)
    defect <= 20tol || error("canonical projector frame lost orthogonality: $defect")
    return Q
end

function _exact_l_frame(L2::AbstractMatrix{Float64}, ell::Integer;
    l2_tol=ORACLE_L2_TOL, numerical_tol=ORACLE_NUMERICAL_TOL)
    decomposition = eigen(Symmetric(L2))
    indices = [i for i in eachindex(decomposition.values)
               if _ell_from_l2(decomposition.values[i]; tol=l2_tol) == ell]
    isempty(indices) && error("L=$ell is absent from this M=0/Ry block")
    raw = Matrix{Float64}(decomposition.vectors[:, indices])
    P = Matrix(Symmetric(raw * raw'))
    idempotence = norm(P * P - P) / max(norm(P), 1.0)
    idempotence <= numerical_tol || error("exact-L projector is not idempotent: $idempotence")
    Q = _canonical_subspace_basis(P, length(indices); tol=numerical_tol)
    frame_defect = norm(P - Q * Q') / max(norm(P), 1.0)
    frame_defect <= 50numerical_tol || error("canonical frame does not reproduce projector: $frame_defect")
    return (P=P, Q=Q, dimension=length(indices), idempotence=idempotence,
        canonical_frame_defect=frame_defect)
end

function _project_term(A::AbstractMatrix{Float64}, Q::AbstractMatrix{Float64},
    P::AbstractMatrix{Float64}, label::AbstractString; tol=ORACLE_NUMERICAL_TOL)
    hermiticity = norm(A - A') / max(norm(A), 1.0)
    hermiticity <= tol || error("$label mutation/non-Hermiticity guard failed: defect=$hermiticity")
    projected = Matrix(Symmetric((Q' * A * Q + (Q' * A * Q)') / 2))
    invariance = norm(A * Q - Q * projected) / max(norm(A * Q), 1.0)
    invariance <= 50tol || error("$label does not preserve the target exact-L subspace: defect=$invariance")
    projector_commutator = norm(A * P - P * A) / max(norm(A * P), norm(P * A), 1.0)
    projector_commutator <= 50tol || error("$label does not commute with the target projector: defect=$projector_commutator")
    values = Vector{Float64}(eigvals(Symmetric(projected)))
    return (matrix=projected, spectrum=values, hermiticity_defect=hermiticity,
        invariance_defect=invariance, projector_commutator_defect=projector_commutator)
end

function _stable_spectrum_sha256(values::AbstractVector{<:Real})
    io = IOBuffer()
    for value in values
        # A spectrum is basis-invariant; rounding makes its serialized fixture
        # portable across harmless BLAS/eigenvector-coordinate differences.
        @printf(io, "%.12e\n", Float64(value))
    end
    return bytes2hex(sha256(take!(io)))
end

function _term_summary(term)
    return Dict{String,Any}(
        "dimension" => size(term.matrix, 1),
        "spectrum" => term.spectrum,
        "spectrum_sha256" => _stable_spectrum_sha256(term.spectrum),
        "hermiticity_defect" => term.hermiticity_defect,
        "exact_l_invariance_defect" => term.invariance_defect,
        "projector_commutator_defect" => term.projector_commutator_defect,
        "trace" => tr(term.matrix),
        "frobenius_norm" => norm(term.matrix),
    )
end

"""Construct term-resolved N=4 old-m-scheme exact-L evidence.

`projected_matrices` is returned for direct matrix-level checks.  Persisted
outputs deliberately contain only basis-invariant spectra, signatures, and
defects: an eigensolver is free to rotate degenerate L² eigenvectors.
"""
function old_mscheme_exact_l_oracle(; N::Integer=4, sector::AbstractString="00p",
    ell::Integer=0, density_coefficient::Real=1.0,
    gradient_coefficient::Real=-0.197, field_coefficient::Real=-0.0985,
    numerical_tol=ORACLE_NUMERICAL_TOL, l2_tol=ORACLE_L2_TOL)

    ell >= 0 || error("target L must be nonnegative")
    spec = _sector_spec(sector)
    terms = _old_mscheme_terms(Int(N), spec)
    density, density_defect = _dense_symmetric(terms.basis, terms.density, "density"; tol=numerical_tol)
    gradient, gradient_defect = _dense_symmetric(terms.basis, terms.gradient, "gradient"; tol=numerical_tol)
    field, field_defect = _dense_symmetric(terms.basis, terms.field, "field"; tol=numerical_tol)
    full_terms = SimplifyTerms(density_coefficient * terms.density +
        gradient_coefficient * terms.gradient + field_coefficient * terms.field)
    full, full_defect = _dense_symmetric(terms.basis, full_terms, "full Hamiltonian"; tol=numerical_tol)
    L2, l2_defect = _dense_symmetric(terms.basis, terms.l2, "L²"; tol=numerical_tol)

    combination = density_coefficient * density + gradient_coefficient * gradient + field_coefficient * field
    combination_defect = norm(full - combination) / max(norm(full), norm(combination), 1.0)
    combination_defect <= 50numerical_tol ||
        error("term-resolved full Hamiltonian does not reconstruct: defect=$combination_defect")
    frame = _exact_l_frame(L2, ell; l2_tol=l2_tol, numerical_tol=numerical_tol)
    projected_density = _project_term(density, frame.Q, frame.P, "density"; tol=numerical_tol)
    projected_gradient = _project_term(gradient, frame.Q, frame.P, "gradient"; tol=numerical_tol)
    projected_field = _project_term(field, frame.Q, frame.P, "field"; tol=numerical_tol)
    projected_full = _project_term(full, frame.Q, frame.P, "full Hamiltonian"; tol=numerical_tol)

    report = Dict{String,Any}(
        "schema_version" => "o5-old-mscheme-term-exact-l-oracle-v1",
        "status" => "computed",
        "generated_utc" => utc_now(),
        "method" => "direct FuzzifiED M=0/Ry old-m-scheme, dense L² projector, invariant projected spectra",
        "claim_scope" => "independent low-N physical oracle for a future native J-scheme; no native operator is constructed or used",
        "coordinate_policy" => "do not freeze raw L² eigenvector coordinates or coordinate hashes; use ambient projector defects and basis-invariant projected spectra",
        "model" => "ordinary six-flavour O(5) fuzzy-sphere Hamiltonian",
        "N" => Int(N), "sector" => String(sector), "sector_ry" => Int(spec.ry),
        "target_ell" => Int(ell), "target_l2" => Int(ell * (ell + 1)),
        "full_mscheme_dimension" => Int(terms.basis.dim),
        "target_exact_l_dimension" => frame.dimension,
        "coefficients" => Dict("density" => Float64(density_coefficient),
            "gradient" => Float64(gradient_coefficient), "field" => Float64(field_coefficient)),
        "input_hermiticity_defects" => Dict("density" => density_defect,
            "gradient" => gradient_defect, "field" => field_defect,
            "full" => full_defect, "l2" => l2_defect),
        "l2_projector_idempotence_defect" => frame.idempotence,
        "canonical_frame_projector_defect" => frame.canonical_frame_defect,
        "term_reconstruction_defect" => combination_defect,
        "terms" => Dict("density" => _term_summary(projected_density),
            "gradient" => _term_summary(projected_gradient),
            "field" => _term_summary(projected_field), "full" => _term_summary(projected_full)),
    )
    return (report=report, projector=frame.P, canonical_frame=frame.Q,
        projected_matrices=Dict("density" => projected_density.matrix,
            "gradient" => projected_gradient.matrix, "field" => projected_field.matrix,
            "full" => projected_full.matrix),
        projected_terms=Dict("density" => projected_density, "gradient" => projected_gradient,
            "field" => projected_field, "full" => projected_full))
end

function _spectra_differ(A::AbstractMatrix{Float64}, reference::AbstractVector{Float64}; tol=1e-8)
    candidate = eigvals(Symmetric((A + A') / 2))
    return length(candidate) == length(reference) && maximum(abs.(candidate .- reference)) > tol
end

"""Exercise sign, scale, omission, and non-Hermiticity detection against one oracle."""
function verify_oracle_mutation_guards!(oracle; tol=1e-8)
    matrices, terms = oracle.projected_matrices, oracle.projected_terms
    D, G, F, H = matrices["density"], matrices["gradient"], matrices["field"], matrices["full"]
    reference = terms["full"].spectrum
    coefficients = oracle.report["coefficients"]
    sign_caught = _spectra_differ(H - 2 * coefficients["density"] * D, reference; tol=tol)
    scale_caught = _spectra_differ(H + 0.01 * coefficients["gradient"] * G, reference; tol=tol)
    omission_caught = _spectra_differ(H - coefficients["field"] * F, reference; tol=tol)
    nonsymmetric = copy(H); nonsymmetric[1, 2] += 0.125
    nonhermiticity_caught = try
        _project_term(nonsymmetric, oracle.canonical_frame, oracle.projector, "intentional non-Hermitian mutation")
        false
    catch err
        occursin("non-Hermiticity guard failed", sprint(showerror, err))
    end
    sign_caught || error("density-sign mutation was not detected")
    scale_caught || error("gradient-scale mutation was not detected")
    omission_caught || error("field-omission mutation was not detected")
    nonhermiticity_caught || error("non-Hermitian mutation was not detected")
    return Dict("density_sign" => sign_caught, "gradient_scale" => scale_caught,
        "field_omission" => omission_caught, "nonhermiticity" => nonhermiticity_caught)
end

"""Write invariant N=4 fixture evidence; never serialize unstable eigencoordinates."""
function write_old_mscheme_oracle(oracle, output_dir::AbstractString)
    output = abspath(output_dir)
    if ispath(output)
        isdir(output) || error("output exists and is not a directory: $output")
        isempty(readdir(output)) || error("output directory must be empty: $output")
    else
        mkpath(output)
    end
    summary = copy(oracle.report)
    summary["mutation_guards"] = verify_oracle_mutation_guards!(oracle)
    summary_path = joinpath(output, "summary.json")
    write_json(summary_path, summary)
    paths = Dict("summary" => summary_path)
    for name in ("density", "gradient", "field", "full")
        path = joinpath(output, "projected_$(name)_spectrum.csv")
        open(path, "w") do io
            println(io, "state,energy")
            for (state, energy) in enumerate(oracle.projected_terms[name].spectrum)
                @printf(io, "%d,%.17g\n", state, energy)
            end
        end
        paths[name] = path
    end
    return paths
end

end # module
