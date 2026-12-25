using Test
using Random

include(joinpath(@__DIR__, "..", "o5_run", "o5_sector_task.jl"))

@testset "sector/block low-memory solver matches monolithic kernel" begin
    nm = 4
    nstates = 14
    eig_tol = 1e-9
    ncv = 36
    num_th = 2
    point = (u1=0.197, h1=-0.0985)
    FuzzifiED.NumThreads = num_th
    workspace = build_workspace(
        nm; sector_mode=:highest, materialize_sectors=false, num_th=num_th
    )
    conventional_raw = NamedTuple[]
    phased_raw = NamedTuple[]

    for (sector_index, entry) in enumerate(flattened_sectors(workspace))
        block, sector = entry.block, entry.sector
        cfs = Confs(
            workspace.no,
            [workspace.ne, 0, block.q1, block.q2, block.parity],
            workspace.qnd;
            num_th=num_th, disp_std=false,
        )
        basis = if workspace.sector_mode == :highest
            Basis(cfs, [sector.ry], [workspace.qnf[1]];
                  num_th=num_th, disp_std=false)
        else
            Basis(
                cfs, [sector.ry, sector.z1, sector.z2, sector.x], workspace.qnf;
                num_th=num_th, disp_std=false,
            )
        end
        basis.dim <= 2 && continue
        initvec = randn(MersenneTwister(10_000 + sector_index), basis.dim)
        initvec ./= norm(initvec)
        h_terms = SimplifyTerms(
            workspace.density_terms - point.u1 * workspace.gradient_terms +
            point.h1 * workspace.field_terms
        )
        energies, states = let hmat = OpMat(
                Operator(basis, h_terms); num_th=num_th, disp_std=false
            )
            safe_get_eigensystem(
                hmat, min(nstates, basis.dim - 2);
                tol=eig_tol,
                ncv=effective_ncv(ncv, min(nstates, basis.dim - 2), basis.dim),
                initvec=copy(initvec), num_th=num_th, disp_std=false,
            )
        end
        @test size(parent(states), 2) == size(states, 2) + 1
        l2mat = OpMat(
            Operator(basis, workspace.l2_terms);
            num_th=num_th, disp_std=false,
        )
        c2mat = OpMat(
            Operator(basis, workspace.c2_terms);
            num_th=num_th, disp_std=false,
        )
        sector_conventional = NamedTuple[]
        for i in eachindex(energies)
            state = view(states, :, i)
            l2state = Base.:*(l2mat, Vector{Float64}(state); num_th=num_th)
            c2state = Base.:*(c2mat, Vector{Float64}(state); num_th=num_th)
            l2 = real(dot(state, l2state))
            c2 = real(dot(state, c2state))
            push!(sector_conventional, (
                energy=real(energies[i]), l2=l2, ell=spin_from_l2(l2),
                c2=c2, representation=casimir_label(c2),
                l2_residual=norm(l2state - l2 * state),
                c2_residual=norm(c2state - c2 * state),
                vector_parity=sector.parity, ry=sector.ry,
                charge_q1=sector.q1, charge_q2=sector.q2,
                weyl_z1=sector.z1, weyl_z2=sector.z2, weyl_x=sector.x,
                basis_dimension=basis.dim,
            ))
        end
        sector_phased = classify_eigensystem_low_memory(
            workspace, basis, sector, energies, states; num_th=num_th
        )
        @test length(sector_conventional) == length(sector_phased)
        for (left, right) in zip(sector_conventional, sector_phased)
            @test left.energy ≈ right.energy atol=2e-12 rtol=0
            @test left.l2 ≈ right.l2 atol=2e-11 rtol=0
            @test left.c2 ≈ right.c2 atol=2e-11 rtol=0
            @test left.ell == right.ell
            @test left.representation == right.representation
            @test left.vector_parity == right.vector_parity
            @test left.ry == right.ry
            @test left.charge_q1 == right.charge_q1
            @test left.charge_q2 == right.charge_q2
            @test left.basis_dimension == right.basis_dimension
        end
        append!(conventional_raw, sector_conventional)
        append!(phased_raw, sector_phased)
    end

    @test length(conventional_raw) == 111
    @test length(phased_raw) == 111
    standard_levels = deduplicate_levels(conventional_raw)
    phased_levels = deduplicate_levels(phased_raw)
    @test length(standard_levels) == length(phased_levels)
    @test length(standard_levels) == 53
    for (left, right) in zip(standard_levels, phased_levels)
        @test left.energy ≈ right.energy atol=2e-12 rtol=0
        @test left.l2 ≈ right.l2 atol=2e-11 rtol=0
        @test left.c2 ≈ right.c2 atol=2e-11 rtol=0
        @test left.ell == right.ell
        @test left.representation == right.representation
        @test left.vector_parity == right.vector_parity
        @test left.sector_multiplicity == right.sector_multiplicity
    end
    standard_data = identify_cft_data(standard_levels)
    phased_data = identify_cft_data(phased_levels)
    @test standard_data.valid && phased_data.valid
    @test standard_data.cost_full ≈ phased_data.cost_full atol=2e-12 rtol=0
    @test standard_data.alpha ≈ phased_data.alpha atol=2e-12 rtol=0
end

@testset "sector checkpoint signature, digest, and seed recovery" begin
    num_th = 1
    FuzzifiED.NumThreads = num_th
    workspace = build_workspace(
        4; sector_mode=:highest, materialize_sectors=false, num_th=num_th
    )
    entry = flattened_sectors(workspace)[1]
    sector = entry.sector
    point = (u1=0.197, h1=-0.0985)

    mktempdir() do outdir
        opt = parse_sector_cli([
            "--nm=4", "--sector-mode=highest", "--sector-index=1",
            "--states=8", "--eig-tol=1e-9", "--ncv=24", "--num-th=1",
            "--u-values=0.197", "--h-values=-0.0985",
            "--save-ground=true", "--seed-noise=1e-6", "--outdir=$outdir",
        ])
        signature = worker_run_signature(workspace, opt)
        cfs = Confs(
            workspace.no,
            [workspace.ne, 0, entry.block.q1, entry.block.q2, entry.block.parity],
            workspace.qnd; num_th=num_th, disp_std=false,
        )
        basis = Basis(
            cfs, [sector.ry], [workspace.qnf[1]];
            num_th=num_th, disp_std=false,
        )
        state = ones(Float64, basis.dim)
        state ./= norm(state)
        seed_file = worker_seed_path(opt, workspace, sector)
        write_canonical_ground_seed(
            seed_file, workspace, sector, point, basis, state
        )
        @test isfile(seed_file)

        # This is the critical interruption window: the seed is durable, but
        # the point marker has not yet been published.  Resume must recompute.
        @test !checkpoint_complete(opt, 1, point, entry, signature)
        csv_path = point_csv_path(opt, 1)
        done_path = point_done_path(opt, 1)
        write_sector_part(csv_path, NamedTuple[], opt, 1, point)
        @test !checkpoint_complete(opt, 1, point, entry, signature)
        write_done_marker(
            done_path, csv_path, opt, 1, point, entry, NamedTuple[], signature
        )
        @test checkpoint_complete(opt, 1, point, entry, signature)

        open(csv_path, "a") do io
            println(io, "tampered")
        end
        @test !checkpoint_complete(opt, 1, point, entry, signature)

        write_sector_part(csv_path, NamedTuple[], opt, 1, point)
        write_done_marker(
            done_path, csv_path, opt, 1, point, entry, NamedTuple[], signature
        )
        changed_signature = worker_run_signature(
            workspace, merge(opt, (nstates=9,))
        )
        @test !checkpoint_complete(opt, 1, point, entry, changed_signature)

        # Missing-field payloads are optional acceleration artifacts and must
        # fail soft rather than aborting the scientific run.
        malformed_canonical = joinpath(outdir, "malformed_canonical.jls")
        atomic_serialize(malformed_canonical, (kind=:o5_canonical_ground_seed,))
        @test load_canonical_ground_seed(
            malformed_canonical, workspace, sector, basis
        ) === nothing
        malformed_legacy = joinpath(outdir, "malformed_legacy.jls")
        atomic_serialize(malformed_legacy, (kind=:o5_ground_seed,))
        @test load_ground_seed(
            malformed_legacy, workspace, sector, basis
        ) === nothing

        seeded_a = copy(state)
        seeded_b = copy(state)
        prepare_solver_seed!(seeded_a, workspace, sector, point, opt.seed_noise)
        prepare_solver_seed!(seeded_b, workspace, sector, point, opt.seed_noise)
        @test seeded_a == seeded_b
        @test seeded_a != state
        @test norm(seeded_a) ≈ 1.0 atol=2e-15

        # Exercise the fail-soft boundary around an odd/source-size workspace
        # failure without constructing a large odd-N target Basis.
        fake_workspace = (
            nm=7, sector_mode=:highest, nf=6, no=42, ne=21, qnd=nothing,
        )
        fake_basis = (dim=1,)
        fake_opt = merge(opt, (
            cross_n_checkpoint_dir=outdir,
            cross_n_relative_sign=1.0,
        ))
        throwing_builder(args...; kwargs...) = error("synthetic odd-source failure")
        @test initial_worker_seed(
            fake_opt, fake_workspace, fake_basis, sector;
            source_workspace_builder=throwing_builder,
        ) === nothing
        FuzzifiED.ObsNormRadSq = workspace.nm
    end
end
