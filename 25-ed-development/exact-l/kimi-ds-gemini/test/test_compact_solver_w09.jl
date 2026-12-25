include(joinpath(@__DIR__, "..", "scripts", "load.jl"))
using FuzzySphereCore, SO5DQCP, LinearAlgebra, Test

BLAS.set_num_threads(1)

function dense_action(A)
    M = Matrix{Float64}(undef, size(A, 1), size(A, 2))
    eye = Matrix{Float64}(I, size(A, 2), size(A, 2))
    for j in axes(eye, 2)
        mul!(view(M, :, j), A, view(eye, :, j))
    end
    M
end

function dense_isometry(U)
    M = Matrix{Float64}(undef, size(U, 1), size(U, 2))
    eye = Matrix{Float64}(I, size(U, 2), size(U, 2))
    for j in axes(eye, 2)
        mul!(view(M, :, j), U, view(eye, :, j))
    end
    M
end

function dense_casimir(sector)
    C = zeros(Float64, sector.dim, sector.dim)
    input = zeros(Float64, sector.dim)
    for j in 1:sector.dim
        input[j] = 1.0
        SO5DQCP.apply_so5_casimir_streamed!(view(C, :, j), sector, input; parallel=false)
        input[j] = 0.0
    end
    C
end

@testset "W09 compact DQCP solver" begin
    sector = build_sector(4; two_L=0)
    U = compact_isometry(sector; C=1, X1=1, X2=1, X=1)
    Um = dense_isometry(U)
    @test U.full_dimension == sector.dim
    @test norm(Um' * Um - I) < 1e-10

    H = hamiltonian(sector, -0.915; parallel=false)
    Hm = dense_action(H)
    Hcompact = Um' * Hm * Um
    @test norm(Hm * Um - Um * Hcompact) < 1e-9

    Cfull = dense_casimir(sector)
    @test norm(Cfull - Cfull') < 1e-9
    Ccompact = Um' * Cfull * Um
    @test norm(Cfull * Um - Um * Ccompact) < 1e-9

    # The selected compact eigenpair must also be an eigenpair in the full
    # C2=0 basis, and the public result vectors remain in the full sector.
    solution = solve_dqcp_sector(sector, 1.0, -0.915;
        target_casimir=0.0, nev=1, tol=1e-8, tol_casimir=1e-8,
        compact=true, particle_hole_parity=1, X1=1, X2=1, X=1,
        m_krylov=U.compact_dimension, block_seeds=4, window_guard=1,
        maxiter=100, parallel=false)
    @test solution.status == :converged
    @test solution.representation_status == :verified
    # Compact solves return lifted full-sector basis vectors to preserve the
    # public solver result convention.
    @test size(solution.vectors) == (sector.dim, 1)
    @test solution.info.compact
    @test solution.info.full_dimension == sector.dim
    @test solution.info.compact_dimension == U.compact_dimension
    @test solution.info.selected_characters ==
        (particle_hole_parity=1, C=1, X1=1, X2=1, X=1)
    @test solution.info.return_basis == :full
    @test maximum(solution.residuals) <= 1e-8
    @test maximum(solution.casimir_residuals) <= 1e-8
    @test norm(Hm * solution.vectors - solution.vectors * Diagonal(solution.values)) < 1e-8
    @test norm(Cfull * solution.vectors) < 1e-8

    C_eigen = eigen(Symmetric(Cfull))
    singlets = C_eigen.vectors[:, findall(abs.(C_eigen.values) .<= 1e-8)]
    @test size(singlets, 2) > 0
    full_singlet_energies = eigvals(Symmetric(singlets' * Hm * singlets))

    full_solution = solve_dqcp_sector(sector, 1.0, -0.915;
        target_casimir=0.0, nev=1, tol=1e-8, tol_casimir=1e-8,
        m_krylov=sector.dim, block_seeds=4, window_guard=1,
        maxiter=100, parallel=false)
    @test full_solution.status == :converged
    @test !full_solution.info.compact
    @test size(full_solution.vectors) == (sector.dim, 1)
    @test full_solution.info.selected_characters ==
        (particle_hole_parity=nothing, C=nothing, X1=nothing, X2=nothing, X=nothing)
    @test full_solution.values[1] ≈ minimum(full_singlet_energies) atol=1e-8

    @test minimum(abs.(full_singlet_energies .- solution.values[1])) < 1e-8

    @test_throws ArgumentError solve_dqcp_sector(sector; compact=true, nev=1)
    charged = build_sector(4; two_L=0, q1=1, q2=1)
    @test_throws ArgumentError solve_dqcp_sector(charged; compact=true, X1=1, nev=1)
end

@testset "W09 rectangular compact matrix elements" begin
    source = build_sector(4; two_L=0)
    target = build_sector(4; two_L=2)
    source_U = compact_isometry(source; C=1)
    target_U = compact_isometry(target; C=-1)
    source_matrix = dense_isometry(source_U)
    target_matrix = dense_isometry(target_U)

    operator = density_tensor(source, target; two_rank=2,
        flavour_weights=(1.0, -1.0, -1.0, 1.0), parallel=false)
    full_operator = dense_action(operator)
    reduced_operator = FuzzySphereCore.IsometryAction(operator, source_U, target_U)
    @test dense_action(reduced_operator) ≈ target_matrix' * full_operator * source_matrix atol=1e-10
    @test_throws DimensionMismatch FuzzySphereCore.IsometryAction(operator, target_U, source_U)
end
