using Test
using LinearAlgebra
using Random
using SparseArrays

include(joinpath(@__DIR__, "..", "scripts", "O5NativeExactLFullCPU.jl"))
include(joinpath(@__DIR__, "..", "scripts", "OldMSchemeExactLOracle.jl"))
using .O5NativeExactLFullCPU
using .OldMSchemeExactLOracle

const SPECTRUM_TOL = 2.0e-11
const INVARIANT_TOL = 5.0e-11

_dense(A) = Matrix{Float64}(A)
_spectrum(A) = eigvals(Symmetric((_dense(A) + _dense(A)') / 2))
_reldefect(A, B) = norm(A - B) / max(norm(A), norm(B), 1.0)

function _clusters(values; tol=2.0e-10)
    ranges = UnitRange{Int}[]
    first_index = 1
    for i in 2:length(values)
        if abs(values[i] - values[first_index]) > tol
            push!(ranges, first_index:i-1)
            first_index = i
        end
    end
    push!(ranges, first_index:length(values))
    return ranges
end

function _degenerate_compressions(H, terms)
    decomposition = eigen(Symmetric((H + H') / 2))
    output = Vector{NamedTuple}()
    for indices in _clusters(decomposition.values)
        length(indices) > 1 || continue
        Q = decomposition.vectors[:, indices]
        compressed = Dict{Symbol,Vector{Float64}}()
        mixed_traces = Dict{Tuple{Symbol,Symbol},Float64}()
        for name in (:density, :gradient, :field)
            A = Q' * terms[name] * Q
            compressed[name] = eigvals(Symmetric((A + A') / 2))
        end
        for left in (:density, :gradient, :field),
            right in (:density, :gradient, :field)
            mixed_traces[(left, right)] = tr(
                (Q' * terms[left] * Q) * (Q' * terms[right] * Q))
        end
        push!(output, (range=indices, values=decomposition.values[indices],
            compressed=compressed, mixed_traces=mixed_traces))
    end
    return output
end

@testset "ordinary O(5) native exact-L full CPU Gate B" begin
    # Production-source guard: coefficient-space projections may inspect
    # FuzzifiED Terms, but the native basis/operator route must never build an
    # old configuration basis, an OpMat, or an M-scheme projection matrix.
    source_path = joinpath(@__DIR__, "..", "scripts", "O5NativeExactLFullCPU.jl")
    source = read(source_path, String)
    for forbidden in (r"\bConfs\s*\(", r"\bBasis\s*\(", r"\bOpMat\s*\(",
                      r"\bOperator\s*\(", r"\bGetL2Terms\s*\(")
        @test !occursin(forbidden, source)
    end

    native = build_native_exact_l(4)
    oracle = old_mscheme_exact_l_oracle()
    @test native.basis.dim == 20
    @test native.projection_report["basis_dimension_match"] === true
    @test native.projection_report["native_exact_l_basis"] === true
    @test native.projection_report["full_mscheme_constructed"] === false
    @test native.projection_report["passed"] === true
    @test native.projection_report["maximum_residual"] < PROJECTION_TOL
    coverage = native.projection_report["channel_coverage"]
    @test coverage["passed"] === true
    @test coverage["density_terms_classified"] ==
          native.projection_report["normal_ordered_term_counts"]["density"]
    @test coverage["gradient_terms_classified"] ==
          native.projection_report["normal_ordered_term_counts"]["gradient"]
    @test coverage["field_terms_classified"] ==
          native.projection_report["normal_ordered_term_counts"]["field"]
    @test maximum(values(native.projection_report["transfer_adjoint_residuals"])) <
          PROJECTION_TOL

    same_audit = native.projection_report["same_flavour_pair_scalar"]
    @test same_audit["density_term_count"] == 0
    @test same_audit["gradient_term_count"] == 0
    @test same_audit["coefficient"] == 0.0
    @test same_audit["residual"] == 0.0
    @test native.projection_report["transfer_two_K"] == 2 * (4 - 2)
    @test length(native.projected_coefficients.density_cross) == 15
    @test Set(keys(native.projected_coefficients.gradient_cross)) ==
          Set((a, 6) for a in 1:5)
    @test Set(keys(native.projected_coefficients.transfer)) ==
          Set(((1, 2), (3, 4), (5, 5)))

    # Independent coefficient anchors obtained from the normal-ordered Terms
    # fit.  These are checks, never inputs to the production assembly.
    @test isapprox(native.projected_coefficients.density_one[1], 1 / (4pi);
                   atol=2e-15, rtol=0)
    @test native.projected_coefficients.density_cross[(1, 2)][0] ≈
          0.159154943091895 atol=2e-15
    @test native.projected_coefficients.gradient_cross[(1, 6)][4] ≈
          -0.02387324146378432 atol=2e-15
    @test native.projected_coefficients.transfer[(1, 2)][4] ≈
          0.0675237237117830 atol=2e-15
    @test native.projected_coefficients.transfer[(5, 5)][4] ≈
          0.0477464829275686 atol=2e-15

    native_terms = Dict(name => _dense(getproperty(native, name))
                        for name in (:density, :gradient, :field, :full))
    oracle_terms = Dict(name => oracle.projected_matrices[String(name)]
                        for name in (:density, :gradient, :field, :full))

    for name in (:density, :gradient, :field, :full)
        A = native_terms[name]
        B = oracle_terms[name]
        @test size(A) == (20, 20)
        @test all(isfinite, A)
        @test _reldefect(A, A') < 2e-13
        @test maximum(abs.(_spectrum(A) .- _spectrum(B))) < SPECTRUM_TOL
        for power in 1:4
            @test abs(tr(A^power) - tr(B^power)) <=
                  INVARIANT_TOL * max(abs(tr(B^power)), 1.0)
        end
    end

    reconstructed = DENSITY_COEFFICIENT .* native_terms[:density] .+
                    GRADIENT_COEFFICIENT .* native_terms[:gradient] .+
                    FIELD_COEFFICIENT .* native_terms[:field]
    @test _reldefect(reconstructed, native_terms[:full]) < 2e-14

    # A deterministic family of generic combinations tests the joint operator
    # representation.  Individual spectra alone would miss a relative basis
    # rotation or a compensating channel error.
    rng = MersenneTwister(0x05b)
    for _ in 1:8
        weights = randn(rng, 3)
        A = weights[1] .* native_terms[:density] .+
            weights[2] .* native_terms[:gradient] .+
            weights[3] .* native_terms[:field]
        B = weights[1] .* oracle_terms[:density] .+
            weights[2] .* oracle_terms[:gradient] .+
            weights[3] .* oracle_terms[:field]
        @test maximum(abs.(_spectrum(A) .- _spectrum(B))) < SPECTRUM_TOL
        @test abs(tr(A * A * A) - tr(B * B * B)) <=
              INVARIANT_TOL * max(abs(tr(B * B * B)), 1.0)
    end

    # Compare the observable compressions inside every degenerate eigenspace
    # of the frozen full Hamiltonian.  These quantities are invariant under
    # the unrelated coordinate frames used by the native and old-M oracles.
    native_clusters = _degenerate_compressions(native_terms[:full], native_terms)
    oracle_clusters = _degenerate_compressions(oracle_terms[:full], oracle_terms)
    @test length(native_clusters) == length(oracle_clusters)
    @test !isempty(native_clusters)
    for (a, b) in zip(native_clusters, oracle_clusters)
        @test length(a.range) == length(b.range)
        @test maximum(abs.(a.values .- b.values)) < SPECTRUM_TOL
        for name in (:density, :gradient, :field)
            @test maximum(abs.(a.compressed[name] .- b.compressed[name])) <
                  INVARIANT_TOL
        end
        for key in keys(a.mixed_traces)
            @test abs(a.mixed_traces[key] - b.mixed_traces[key]) <=
                  INVARIANT_TOL * max(abs(b.mixed_traces[key]), 1.0)
        end
    end

    # Sparse production matrices must expose the ordinary matrix/matvec API.
    vector = randn(MersenneTwister(0x284), native.basis.dim)
    for name in (:density, :gradient, :field, :full)
        A = getproperty(native, name)
        output = zeros(native.basis.dim)
        mul!(output, A, vector)
        @test output ≈ _dense(A) * vector atol=2e-14 rtol=2e-14
    end

    native6 = build_native_exact_l(6)
    @test native6.basis.dim == 284
    @test size(native6.full) == (284, 284)
    @test native6.projection_report["maximum_residual"] < PROJECTION_TOL
    @test native6.projection_report["transfer_two_K"] == 2 * (6 - 2)
    @test native6.projection_report["full_mscheme_constructed"] === false
    @test native6.projection_report["channel_coverage"]["passed"] === true
    @test maximum(values(native6.projection_report["transfer_adjoint_residuals"])) <
          PROJECTION_TOL
    for name in (:density, :gradient, :field, :full)
        A = getproperty(native6, name)
        @test all(isfinite, nonzeros(A))
        @test _reldefect(A, A') < 2e-12
    end
    @test _reldefect(native6.full,
        DENSITY_COEFFICIENT .* native6.density .+
        GRADIENT_COEFFICIENT .* native6.gradient .+
        FIELD_COEFFICIENT .* native6.field) < 2e-14
end
