using Test
using LinearAlgebra
using SparseArrays

include(joinpath(@__DIR__, "..", "scripts", "O5NativeExactLFullCPU.jl"))
import .O5NativeExactLFullCPU
include(joinpath(@__DIR__, "..", "scripts", "O5NativeExactLRecoupled.jl"))
import .O5NativeExactLRecoupled

const GateB = O5NativeExactLFullCPU
const Fast = O5NativeExactLRecoupled

function _matrix_defect(A, B)
    return (maximum=maximum(abs, A - B),
            relative=norm(A - B) / max(norm(A), 1.0))
end

@testset "recursive 9j exact-L assembly" begin
    source = read(joinpath(@__DIR__, "..", "scripts",
                           "O5NativeExactLRecoupled.jl"), String)
    for banned in (r"\bConfs\(", r"\bBasis\(", r"\bOpMat\(",
                   r"\bOperator\(", r"\bGetL2Terms\(")
        @test !occursin(banned, source)
    end

    # N=4 and N=6 are the frozen explicit-CG oracle sizes.  This is a strict
    # entrywise gate for every physical term, not a spectrum-only comparison.
    for N in (4, 6)
        oracle = GateB.build_native_exact_l(N)
        fast = Fast.build_native_exact_l_recoupled(N; clear_caches=true)
        @test fast.dimension == oracle.dimension
        for name in (:density, :gradient, :field, :full)
            defect = _matrix_defect(getproperty(fast, name),
                                    getproperty(oracle, name))
            @test defect.maximum < 2.0e-13
            @test defect.relative < 2.0e-13
            @test nnz(getproperty(fast, name)) == nnz(getproperty(oracle, name))
        end
        @test fast.projection["maximum_residual"] < GateB.PROJECTION_TOL
        @test fast.projection["full_mscheme_constructed"] === false
        @test maximum(values(fast.projection[
            "assembly_hermiticity_defects"])) < Fast.HERMITICITY_TOL
        if N == 6
            full_only = Fast.build_native_exact_l_recoupled(
                N; clear_caches=true, full_only=true)
            @test full_only.density === nothing
            @test full_only.gradient === nothing
            @test full_only.field === nothing
            @test maximum(abs, full_only.full - fast.full) < 2.0e-13
            @test nnz(full_only.full) == nnz(fast.full)
        end
    end

    # Mutation guard: a rank-zero *active* density tensor is not the identity
    # spectator.  Erasing that distinction must change an angular entry.
    b4 = Fast._basis(4, "00p", 0)
    amps = [Fast.C._coupled_amplitudes(s, 0) for s in b4.states]
    pair = (1, 2)
    leaf, nodes, active = Fast._cross_rank_profile(pair, 0)
    found = false
    for ii in eachindex(b4.states), oo in eachindex(b4.states)
        Fast.C._spectators_match(b4.states[oo], b4.states[ii], pair) || continue
        explicit = Fast.C._angular_factor(b4.states[oo], b4.states[ii], pair,
            (0, 0), Fast.C._components_cross(1, 2, 0), amps[oo], amps[ii])
        correct = Fast.recoupled_angular_factor(
            b4.states[oo], b4.states[ii], leaf, nodes, active)
        mutated = Fast.recoupled_angular_factor(
            b4.states[oo], b4.states[ii], leaf, nodes,
            ntuple(_ -> false, Fast.NF))
        abs(explicit - correct) < 2.0e-13 || continue
        abs(correct - mutated) > 1.0e-3 || continue
        found = true
        break
    end
    @test found

    # Fail closed on an unsupported transfer topology and on a deliberately
    # non-Hermitian triplet stream.
    @test_throws ErrorException Fast._transfer_distinct_profile((1,3), 5, 8)
    bad = Fast._Triplets()
    Fast._push!(bad, 1, 2, 1.0)
    @test_throws ErrorException Fast._finalize(bad, 2, "mutated")

    # N=7 is the first timing/scaling gate.  It must assemble natively in a
    # practical single-core interval and retain a sparse full Hamiltonian.
    n7 = Fast.build_native_exact_l_recoupled(7; clear_caches=true)
    @test n7.dimension == 1456
    @test nnz(n7.full) == 91218
    @test n7.timings["operator"] < 30.0
    @test n7.timings["total"] < 60.0
    @test n7.projection["maximum_residual"] < GateB.PROJECTION_TOL
    @test n7.projection["cache_sizes"]["full_angular"] == 0
end
