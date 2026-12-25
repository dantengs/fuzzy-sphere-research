#!/usr/bin/env julia
# Independent, stdlib-only review. No FuzzifiED load, ED, N6 solve, or main-file edits.
# Run: julia --startup-file=no --history-file=no validate_o5_fitzpatrick_continuation.jl
# Production function ASTs are extracted unchanged; only Operator is replaced by
# an explicitly supplied small matrix. This checks algebra, not physical sectors.
# Passing tests establish the listed local checks, not physical acceptance.

using Test, LinearAlgebra, SHA, TOML

const GENERATOR_FILE = joinpath(@__DIR__, "o5_fitzpatrick_generator.jl")
const CACHE_FILE = joinpath(@__DIR__, "o5_fitzpatrick_eigencache.jl")
const GENERATOR_SOURCE = read(GENERATOR_FILE, String)

function extracted_function(path, name)
    tree = Meta.parseall(read(path, String))
    for expression in tree.args
        expression isa Expr && expression.head == :function || continue
        signature = expression.args[1]
        signature isa Expr && signature.head == :call || continue
        signature.args[1] == name && return expression
    end
    error("Production function not found: $name")
end

module ReviewKernels
using LinearAlgebra, SHA, TOML
near(x, y; atol=2e-4) = abs(real(x)-y) < atol
Operator(::Nothing, ::Nothing, matrix::AbstractMatrix; red_q=1) = matrix
Operator(source::Symbol, target::Symbol, terms::NamedTuple; red_q=1) =
    source == :source ? terms.forward : terms.backward
_fitz_ec_require(ok, message) = ok || error("Fitzpatrick eigencache: " * message)
end

for name in (:scalar_k_projection, :overlap2, :atomic_fitz_write,
             :write_rows, :write_projection_artifacts, :generator_conjugacy_error)
    Core.eval(ReviewKernels, extracted_function(GENERATOR_FILE, name))
end
# Execute the production model/sector/input guards, stopping before Basis
# fingerprinting or project inspection. This keeps the test purely structural.
cache_guard = extracted_function(CACHE_FILE, :_fitz_ec_identity)
guard_body = cache_guard.args[2]
guard_end = findfirst(guard_body.args) do expression
    expression isa Expr && expression.head == :(=) && expression.args[1] == :count
end
guard_end === nothing && error("Cache guard boundary not found")
guard_body.args = vcat(guard_body.args[1:guard_end-1], [:(return true)])
Core.eval(ReviewKernels, cache_guard)

# Extract the actual local-acceptance gate, without solving any sectors.
gate_start = findfirst("    rejection_reasons = String[]", GENERATOR_SOURCE)
gate_start === nothing && error("Production rejection gate not found")
gate_end = findnext("    row = (", GENERATOR_SOURCE, last(gate_start))
gate_end === nothing && error("Production rejection gate boundary not found")
gate_body = GENERATOR_SOURCE[first(gate_start):prevind(GENERATOR_SOURCE, first(gate_end))]
Core.eval(ReviewKernels, Meta.parse("""
function local_gate(fit_accepted, projections, conjugacy_improved,
                    lev_00_p, lev_00_m, lev_10_p, lev_10_m, lev_20_p, lev_20_m;
                    current=nothing)
$gate_body
    return rejection_reasons
end
"""))

function model_projection(; shift=0.0, amplitude=1e-8, mixed=false,
                          threshold=0.25, window=4.2, requested=1)
    source_basis = Matrix{Float64}(I, 4, 4)
    target_basis = Matrix{Float64}(I, 3, 3)
    sources = [(energy=e+shift, ell=i == 4 ? 2 : 0, c2=2.0, state=source_basis[:, i])
               for (i,e) in enumerate((0.5, 2.5, 3.5, 6.0))]
    targets = [(energy=e+shift, ell=i == 3 ? 2 : 1, c2=2.0, state=target_basis[:, i])
               for (i,e) in enumerate((1.5, 2.0, 6.0))]
    lowering = zeros(ComplexF64, 3, 4)
    if mixed
        lowering[2, 2:3] .= (0.4, 1.0)
    else
        lowering[1, 2] = amplitude * cis(0.37)
        lowering[2, 3] = inv(sqrt(3))
    end
    return ReviewKernels.scalar_k_projection(
        lowering, (basis=nothing,), (basis=nothing,), sources, targets, 2.0, requested;
        k2_threshold=threshold, reference_descendant=targets[1], primary_reference=sources[1],
        vacuum_energy=shift, alpha=1.0, scalar_delta_max=window,
    )
end

const GOOD_LABEL = (ell=0, l2_residual=0.0, c2_residual=0.0)
function gate(projection; fit=true, conjugacy=0.0, bad_labels=false, current=nothing)
    labels = [(ell=0, l2_residual=bad_labels ? 0.1 : 0.0, c2_residual=0.0)]
    projections = (singlet=projection, vector=projection, t2=projection)
    return ReviewKernels.local_gate(fit, projections, conjugacy,
                                   labels, labels, labels, labels, labels, labels;
                                   current)
end

println("Independent matrix review; no N4/N6 eigensolve")
println("generator_sha256=", bytes2hex(sha256(GENERATOR_SOURCE)))
println("cache_sha256=", bytes2hex(sha256(read(CACHE_FILE))))

@testset "Fitzpatrick continuation independent review" begin
    @testset "Conjugacy contractions after operator-image reuse" begin
        forward = ComplexF64[1+im 2-im -0.5; 0.3im -2 1+2im]
        source_basis = Matrix{ComplexF64}(I,3,3)
        target_basis = Matrix{ComplexF64}(I,2,2)
        sources = [(state=source_basis[:,j],) for j in 1:3]
        targets = [(state=target_basis[:,i],) for i in 1:2]
        for backward in (Matrix(forward'), cis(0.7)*Matrix(forward'),
                         Matrix(forward') .+ ComplexF64[0.1 0; 0 0.2im; 0.3 0])
            for ncheck in (1,2,6)
                source_q = source_basis[:,1:min(ncheck,3)]
                target_q = target_basis[:,1:min(ncheck,2)]
                f = target_q' * forward * source_q
                b = (source_q' * backward * target_q)'
                overlap = sum(conj.(b).*f)
                phase = abs(overlap) > 0 ? overlap/abs(overlap) : 1.0
                expected = norm(f-phase*b)/max(norm(f),norm(b),eps())
                actual = ReviewKernels.generator_conjugacy_error(
                    (forward=forward,backward=backward),
                    (basis=:source,),(basis=:target,),sources,targets; ncheck)
                @test actual ≈ expected atol=1e-14 rtol=1e-14
            end
        end
    end

    @testset "Near-null descendant and unresolved zero limit" begin
        projection = model_projection()
        @test projection.projection_accepted
        @test projection.window_covered
        @test projection.k2_eigenvalues[2] < 1e-12
        @test projection.classifications[1].identity == "lowest_primary_candidate"
        @test projection.classifications[2].identity == "level2_descendant_candidate"
        @test projection.classifications[2].level2_fidelity ≈ 1.0 atol=1e-12
        @test projection.classifications[2].gap_from_primary ≈ 2.0 atol=1e-12
        for amplitude in (1e-11, 0.0)
            unresolved = model_projection(; amplitude)
            @test isnan(unresolved.classifications[2].level2_fidelity)
            @test unresolved.classifications[2].identity == "small_k_candidate"
        end
    end

    @testset "Energy-origin shift with genuine mixing/variance" begin
        original = model_projection(mixed=true)
        shifted = model_projection(mixed=true, shift=1e6)
        @test original.states[2].energy_variance > 0.01
        @test original.primary_invariance_defect > 1e-3
        @test original.k2_eigenvalues ≈ shifted.k2_eigenvalues atol=1e-13
        @test original.primary_projector ≈ shifted.primary_projector atol=1e-13
        @test original.primary_invariance_defect ≈ shifted.primary_invariance_defect atol=1e-13
        for (a,b) in zip(original.states, shifted.states)
            @test a.energy ≈ b.energy-1e6 atol=1e-9
            @test a.energy_variance ≈ b.energy_variance atol=1e-12
            @test abs(dot(a.state,b.state)) ≈ 1.0 atol=1e-12
        end
        @test original.discarded_energy ≈ shifted.discarded_energy-1e6 atol=1e-9
        @test original.discarded_energy_variance ≈ shifted.discarded_energy_variance atol=1e-12
    end

    @testset "Projection and local rejection gates" begin
        @test_throws ErrorException model_projection(threshold=-1.0)
        @test_throws ErrorException model_projection(requested=4)
        all_kept = model_projection(threshold=2.0)
        @test !all_kept.projection_accepted
        @test "projection_vector" in gate(all_kept)
        infinite = model_projection(window=Inf)
        @test !infinite.window_covered
        @test "window_vector" in gate(infinite)
        valid = model_projection()
        @test isempty(gate(valid))
        @test "generator_fit" in gate(valid, fit=false)
        @test "generator_conjugacy" in gate(valid, conjugacy=NaN)
        @test "quantum_labels" in gate(valid, bad_labels=true)
        bad_current = (ell=1, c2=3.0, l2_residual=0.1, c2_residual=0.1)
        # Verify the main agent's current-anchor gate fix observed during review.
        @test "quantum_labels" in gate(valid; current=bad_current)
        good_current = (ell=1, c2=3.0, l2_residual=0.0, c2_residual=0.0)
        @test isempty(gate(valid; current=good_current))
    end

    @testset "Current cache integration model/sector guards" begin
        workspace = (nf=6, ne=4, nm=4, no=24, sector_mode=:highest)
        sector = (q1=1, q2=1, parity=0, ry=-1, z1=0, z2=0, x=0,
                  basis=(cfs=(no=24,),))
        # The main agent added this sector while the review was running.
        # Check the current guard, not the superseded three-sector whitelist.
        @test ReviewKernels._fitz_ec_identity(workspace, sector, (u1=.197,h1=-.0985);
                                              nstates=8,eig_tol=1e-8,ncv=0)
        @test_throws ErrorException ReviewKernels._fitz_ec_identity(
            workspace, merge(sector,(q1=9,)), (u1=.197,h1=-.0985);
            nstates=8,eig_tol=1e-8,ncv=0)
    end

    @testset "Publication, quoting, completion markers and refusal" begin
        mktempdir() do directory
            path = joinpath(directory, "quoted.csv")
            rows = [(nm=4,label="a,\"b\"\nline",accepted=false)]
            ReviewKernels.write_rows(path,rows)
            original = read(path)
            @test occursin("\"a,\"\"b\"\"\nline\"",String(copy(original)))
            @test strip(read(path*".complete.sha256",String)) == bytes2hex(sha256(original))
            @test_throws ErrorException ReviewKernels.write_rows(path,rows)
            @test read(path) == original
            @test !ispath(path*".lock")
            invalid = joinpath(directory,"invalid.csv")
            @test_throws ErrorException ReviewKernels.write_rows(invalid,[(a=1,),(b=2,)])
            @test !ispath(invalid)
            @test !ispath(invalid*".complete.sha256")
            @test !ispath(invalid*".lock")
            @test_throws ErrorException ReviewKernels.write_rows(joinpath(directory,"empty.csv"),[])

            p = model_projection()
            summary = (u1=.197,h1=-.0985,scale="current",alpha=1.0,vacuum_energy=0.0,
                       coeff_density=1.0,coeff_gradient=2.0,coeff_field=3.0)
            ReviewKernels.write_projection_artifacts(directory,4,summary,(vector=p,))
            compact = TOML.parsefile(joinpath(directory,"n4_projection.toml"))
            encoded = compact["vector"]["lowering_matrix"]
            recovered = reshape(encoded["real_column_major"] .+ im.*encoded["imag_column_major"],
                                encoded["rows"],encoded["cols"])
            @test recovered ≈ p.lowering_matrix atol=1e-13
            @test compact["vector"]["window_covered"]
            @test isfile(joinpath(directory,"n4_projected_states.csv.complete.sha256"))
            @test isfile(joinpath(directory,"n4_projection.toml.complete.sha256"))

            orphan = joinpath(directory,"orphan.csv")
            write(orphan*".complete.sha256","preexisting marker\n")
            @test_throws Exception ReviewKernels.write_rows(orphan,[(nm=4,)])
            @test read(orphan*".complete.sha256",String) == "preexisting marker\n"
            # A preexisting completion marker must reject before publishing data.
            @test !ispath(orphan)
            @test !ispath(orphan*".lock")
        end
    end
end
