using Test
using LinearAlgebra
using Random
using SparseArrays

include(joinpath(@__DIR__, "..", "scripts", "O5NativeExactLFullGPU.jl"))
using .O5NativeExactLFullGPU

@testset "ordinary O(5) native exact-L full CUDA path" begin
    # This is deliberately an N=6 smoke/integrity gate: it exercises the
    # production sparse native construction and never permits an M-scheme
    # operator to stand in for the new route.
    native = build_native_exact_l_full_gpu(6; solve=false)
    @test native.dimension == 284
    @test native.report["native_exact_l_basis"] === true
    @test native.report["full_mscheme_constructed"] === false
    @test native.report["assembly_storage"] ==
          "indexed-spectator-buckets+sparse-triplets"
    @test native.report["angular_contraction"] ==
          "recursive-balanced-tree-9j"
    @test native.report["full_only"] === true
    @test native.report["hermiticity_relative_defect"] < 2e-10
    @test all(isfinite, nonzeros(native.full))
    x = randn(MersenneTwister(0x05), native.dimension)
    @test native.full * x ≈ Matrix(native.full) * x atol=2e-12 rtol=2e-12

    if cuda_available()
        result = build_native_exact_l_full_gpu(6; nev=8, solve_states=16,
            ncv=80, eig_tol=1e-8, validate_cpu=true)
        @test result.report["status"] == "computed"
        @test result.report["solver"]["solve_states"] == 16
        @test result.report["solver"]["reported_states"] == 8
        @test result.report["validation"]["gpu_cpu_matvec_relative_error"] < 2e-11
        @test result.report["validation"]["max_residual"] < 2e-7
        @test result.report["validation"]["orthogonality_defect"] < 2e-7
        @test length(result.values) == 8
    end
end
