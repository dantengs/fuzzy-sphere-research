#!/usr/bin/env julia

# Isolated small-N affine reduced-basis/eigenvector-continuation pilot for the
# ordinary six-flavour O(5) fuzzy-sphere Hamiltonian.  The production source is
# included read-only so that the basis and operator definitions cannot drift.

include(normpath(joinpath(@__DIR__, "..", "o5_vector_scan.jl")))

using LinearAlgebra
using Printf
using Random

BLAS.set_num_threads(1)
FuzzifiED.NumThreads = 1
FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

const PILOT_NM = 4
const U_VALUES = collect(range(0.237, 0.257; length=21))
const H_VALUES = collect(range(-0.126, -0.106; length=21))
const SNAPSHOT_INDICES = (1, 6, 11, 16, 21)
const HOLDOUT_INDICES = (
    (3, 5), (4, 16), (6, 9), (7, 19),
    (9, 3), (10, 14), (12, 7), (13, 18),
    (15, 11), (17, 4), (18, 15), (20, 8),
)
const SNAPSHOT_RELATIVE_CUTOFF = 1.0e-12
const FD_STEP = 2.5e-4

function parse_pilot_cli(args)
    opts = Dict("mode" => "rb", "outdir" => joinpath(@__DIR__, "results"))
    for arg in args
        startswith(arg, "--") || error("unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    mode = Symbol(opts["mode"])
    mode in (:direct, :rb) || error("--mode must be direct or rb")
    return (mode=mode, outdir=abspath(opts["outdir"]))
end

function write_csv(path, columns, rows)
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, join(string.(columns), ','))
        for row in rows
            println(io, join((getproperty(row, column) for column in columns), ','))
        end
    end
end

function build_affine_components()
    started = time_ns()
    workspace = build_workspace(
        PILOT_NM;
        sector_mode=:highest,
        highest_weights=((0, 0, 0),),
    )
    selected = filter(workspace.sectors) do sector
        sector.q1 == 0 && sector.q2 == 0 && sector.parity == 0 && sector.ry == 1
    end
    length(selected) == 1 || error("expected exactly one singlet Ry=+1 pilot sector")
    sector = only(selected)

    dense(terms) = Matrix(OpMat(Operator(sector.basis, terms); disp_std=false))
    raw_a0 = dense(workspace.density_terms)
    raw_au = -dense(workspace.gradient_terms)
    raw_ah = dense(workspace.field_terms)
    raw_absolute_error(matrix) = norm(matrix - matrix')
    raw_relative_error(matrix) = raw_absolute_error(matrix) / max(norm(matrix), 1.0)
    a0_raw_hermiticity_absolute_error = raw_absolute_error(raw_a0)
    au_raw_hermiticity_absolute_error = raw_absolute_error(raw_au)
    ah_raw_hermiticity_absolute_error = raw_absolute_error(raw_ah)
    a0_raw_hermiticity_relative_error = raw_relative_error(raw_a0)
    au_raw_hermiticity_relative_error = raw_relative_error(raw_au)
    ah_raw_hermiticity_relative_error = raw_relative_error(raw_ah)
    a0 = (raw_a0 + raw_a0') / 2
    au = (raw_au + raw_au') / 2
    ah = (raw_ah + raw_ah') / 2
    setup_seconds = (time_ns() - started) / 1.0e9
    return (
        workspace=workspace,
        sector=sector,
        a0=a0,
        au=au,
        ah=ah,
        setup_seconds=setup_seconds,
        a0_raw_hermiticity_absolute_error=a0_raw_hermiticity_absolute_error,
        au_raw_hermiticity_absolute_error=au_raw_hermiticity_absolute_error,
        ah_raw_hermiticity_absolute_error=ah_raw_hermiticity_absolute_error,
        max_raw_hermiticity_absolute_error=maximum((
            a0_raw_hermiticity_absolute_error,
            au_raw_hermiticity_absolute_error,
            ah_raw_hermiticity_absolute_error,
        )),
        a0_raw_hermiticity_relative_error=a0_raw_hermiticity_relative_error,
        au_raw_hermiticity_relative_error=au_raw_hermiticity_relative_error,
        ah_raw_hermiticity_relative_error=ah_raw_hermiticity_relative_error,
        max_raw_hermiticity_relative_error=maximum((
            a0_raw_hermiticity_relative_error,
            au_raw_hermiticity_relative_error,
            ah_raw_hermiticity_relative_error,
        )),
    )
end

hamiltonian(components, u1, h1) =
    components.a0 + u1 * components.au + h1 * components.ah

function exact_ground(components, u1, h1; need_gap=false)
    hmat = Hermitian(hamiltonian(components, u1, h1))
    count = need_gap ? 2 : 1
    decomposition = eigen(hmat, 1:count)
    energy = real(decomposition.values[1])
    state = decomposition.vectors[:, 1]
    gap = need_gap ? real(decomposition.values[2] - decomposition.values[1]) : NaN
    return energy, state, gap
end

function direct_operator_from_production(components, u1, h1)
    workspace = components.workspace
    terms = SimplifyTerms(
        workspace.density_terms - u1 * workspace.gradient_terms +
        h1 * workspace.field_terms,
    )
    result = Matrix(OpMat(Operator(components.sector.basis, terms); disp_std=false))
    return (result + result') / 2
end

function run_direct(outdir)
    total_started = time_ns()
    components = build_affine_components()
    grid_started = time_ns()
    rows = NamedTuple[]
    for u1 in U_VALUES, h1 in H_VALUES
        energy, _, _ = exact_ground(components, u1, h1)
        push!(rows, (u1=u1, h1=h1, exact_energy=energy))
    end
    grid_seconds = (time_ns() - grid_started) / 1.0e9
    write_csv(
        joinpath(outdir, "direct_grid.csv"),
        (:u1, :h1, :exact_energy),
        rows,
    )
    internal_seconds = (time_ns() - total_started) / 1.0e9
    summary = [(
        mode="direct",
        nm=PILOT_NM,
        basis_dimension=components.sector.basis.dim,
        requested_grid_points=length(rows),
        setup_seconds=components.setup_seconds,
        grid_seconds=grid_seconds,
        validation_seconds=0.0,
        internal_seconds=internal_seconds,
        a0_raw_hermiticity_absolute_error=components.a0_raw_hermiticity_absolute_error,
        au_raw_hermiticity_absolute_error=components.au_raw_hermiticity_absolute_error,
        ah_raw_hermiticity_absolute_error=components.ah_raw_hermiticity_absolute_error,
        max_raw_hermiticity_absolute_error=components.max_raw_hermiticity_absolute_error,
        a0_raw_hermiticity_relative_error=components.a0_raw_hermiticity_relative_error,
        au_raw_hermiticity_relative_error=components.au_raw_hermiticity_relative_error,
        ah_raw_hermiticity_relative_error=components.ah_raw_hermiticity_relative_error,
        max_raw_hermiticity_relative_error=components.max_raw_hermiticity_relative_error,
        julia_version=string(VERSION),
        fuzzified_version=string(Base.pkgversion(FuzzifiED)),
        julia_threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),
        fuzzified_threads=FuzzifiED.NumThreads,
        blas_vendor=string(BLAS.vendor()),
        blas_config=replace(replace(string(BLAS.get_config()), ',' => ';'), '\n' => " | "),
    )]
    write_csv(
        joinpath(outdir, "direct_internal_summary.csv"),
        propertynames(first(summary)),
        summary,
    )
    @printf("DIRECT grid=%d dim=%d setup=%.6f grid_time=%.6f internal=%.6f\n",
        length(rows), components.sector.basis.dim, components.setup_seconds,
        grid_seconds, internal_seconds)
end

function build_reduced_basis(components)
    points = [(U_VALUES[i], H_VALUES[j]) for i in SNAPSHOT_INDICES for j in SNAPSHOT_INDICES]
    states = Matrix{Float64}(undef, components.sector.basis.dim, length(points))
    energies = Vector{Float64}(undef, length(points))
    for (index, (u1, h1)) in enumerate(points)
        energy, state, _ = exact_ground(components, u1, h1)
        energies[index] = energy
        states[:, index] = state
    end
    decomposition = svd(states)
    cutoff = SNAPSHOT_RELATIVE_CUTOFF * first(decomposition.S)
    rank = count(value -> value >= cutoff, decomposition.S)
    rank >= 1 || error("snapshot SVD retained no vectors")
    basis = decomposition.U[:, 1:rank]
    retained_condition = first(decomposition.S) / decomposition.S[rank]
    raw_condition = last(decomposition.S) == 0 ? Inf :
        first(decomposition.S) / last(decomposition.S)
    return (
        points=points,
        energies=energies,
        singular_values=decomposition.S,
        basis=basis,
        rank=rank,
        retained_condition=retained_condition,
        raw_condition=raw_condition,
        orthogonality_error=norm(basis' * basis - I, Inf),
    )
end

function affine_checks(components)
    rng = MersenneTwister(260911675)
    points = (
        (U_VALUES[2], H_VALUES[20]),
        (U_VALUES[10], H_VALUES[4]),
        (U_VALUES[19], H_VALUES[13]),
    )
    rows = NamedTuple[]
    for (point_index, (u1, h1)) in enumerate(points)
        direct = direct_operator_from_production(components, u1, h1)
        affine = hamiltonian(components, u1, h1)
        matrix_relative_error = norm(direct - affine) / max(norm(direct), 1.0)
        for vector_index in 1:3
            vector = randn(rng, size(affine, 1))
            vector ./= norm(vector)
            direct_action = direct * vector
            action_relative_error = norm(direct_action - affine * vector) /
                max(norm(direct_action), 1.0)
            push!(rows, (
                point_index=point_index,
                vector_index=vector_index,
                u1=u1,
                h1=h1,
                matrix_relative_error=matrix_relative_error,
                action_relative_error=action_relative_error,
            ))
        end
    end
    return rows
end

function reduced_operators(components, basis)
    a0v = components.a0 * basis
    auv = components.au * basis
    ahv = components.ah * basis
    relative_leakage(image) = norm(image - basis * (basis' * image)) /
        max(norm(image), 1.0)
    return (
        a0=basis' * a0v,
        au=basis' * auv,
        ah=basis' * ahv,
        a0v=a0v,
        auv=auv,
        ahv=ahv,
        z=hcat(a0v, auv, ahv, basis),
        a0_invariance_error=relative_leakage(a0v),
        au_invariance_error=relative_leakage(auv),
        ah_invariance_error=relative_leakage(ahv),
    )
end

function ritz_ground(reduced, u1, h1)
    hred = Hermitian(reduced.a0 + u1 * reduced.au + h1 * reduced.ah)
    decomposition = eigen(hred, 1:1)
    return real(decomposition.values[1]), decomposition.vectors[:, 1]
end

function float_offline_residual(reduced, gram, energy, vector, u1, h1)
    coefficients = vcat(vector, u1 * vector, h1 * vector, -energy * vector)
    squared = real(coefficients' * gram * coefficients)
    scale = max(real(coefficients' * coefficients), 1.0)
    return squared < -1.0e-11 * scale ? NaN : sqrt(max(squared, 0.0))
end

function big_offline_gram(z)
    setprecision(BigFloat, 256) do
        zbig = BigFloat.(z)
        return zbig' * zbig
    end
end

function big_offline_residual(gram, energy, vector, u1, h1)
    setprecision(BigFloat, 256) do
        vbig = BigFloat.(vector)
        coefficients = vcat(vbig, BigFloat(u1) * vbig, BigFloat(h1) * vbig,
            -BigFloat(energy) * vbig)
        squared = real(coefficients' * gram * coefficients)
        squared >= 0 || error("negative 256-bit Gram residual square: $squared")
        return Float64(sqrt(squared))
    end
end

function five_point_derivative(f, x, step)
    return (-f(x + 2step) + 8f(x + step) - 8f(x - step) + f(x - 2step)) /
        (12step)
end

function stable_fd_derivative(f, x)
    coarse = five_point_derivative(f, x, FD_STEP)
    fine = five_point_derivative(f, x, FD_STEP / 2)
    extrapolated = (16fine - coarse) / 15
    return extrapolated, coarse, fine, abs(fine - coarse)
end

within_mixed_tolerance(value, reference) =
    abs(value - reference) <= 1.0e-9 ||
    abs(value - reference) / max(abs(reference), 1.0e-30) <= 1.0e-7

function run_rb(outdir)
    total_started = time_ns()
    components = build_affine_components()

    validation_started = time_ns()
    affine_rows = affine_checks(components)
    affine_seconds = (time_ns() - validation_started) / 1.0e9

    snapshot_started = time_ns()
    snapshots = build_reduced_basis(components)
    reduced = reduced_operators(components, snapshots.basis)
    gram_float = reduced.z' * reduced.z
    gram_big = big_offline_gram(reduced.z)
    snapshot_projection_seconds = (time_ns() - snapshot_started) / 1.0e9

    grid_started = time_ns()
    grid_rows = NamedTuple[]
    for u1 in U_VALUES, h1 in H_VALUES
        energy, vector = ritz_ground(reduced, u1, h1)
        residual = float_offline_residual(reduced, gram_float, energy, vector, u1, h1)
        push!(grid_rows, (
            u1=u1,
            h1=h1,
            ritz_energy=energy,
            offline_gram_residual_float=residual,
        ))
    end
    reduced_grid_seconds = (time_ns() - grid_started) / 1.0e9

    holdout_started = time_ns()
    holdout_rows = NamedTuple[]
    slope_rows = NamedTuple[]
    for (holdout_index, (iu, ih)) in enumerate(HOLDOUT_INDICES)
        u1 = U_VALUES[iu]
        h1 = H_VALUES[ih]
        ritz_energy, reduced_state = ritz_ground(reduced, u1, h1)
        ritz_state = snapshots.basis * reduced_state
        exact_energy, exact_state, exact_gap = exact_ground(components, u1, h1; need_gap=true)
        direct_residual = norm(
            hamiltonian(components, u1, h1) * ritz_state -
            ritz_energy * ritz_state,
        )
        gram_residual = big_offline_residual(
            gram_big, ritz_energy, reduced_state, u1, h1,
        )
        energy_error = ritz_energy - exact_energy
        upper_bound_ok = energy_error >= -1.0e-10
        residual_match_ok = abs(direct_residual - gram_residual) <= 1.0e-11 ||
            abs(direct_residual - gram_residual) /
                max(direct_residual, gram_residual, 1.0e-30) <= 1.0e-8
        push!(holdout_rows, (
            holdout_index=holdout_index,
            grid_u_index=iu,
            grid_h_index=ih,
            u1=u1,
            h1=h1,
            exact_energy=exact_energy,
            ritz_energy=ritz_energy,
            ritz_minus_exact=energy_error,
            exact_gap=exact_gap,
            ritz_direct_residual=direct_residual,
            ritz_offline_gram_residual=gram_residual,
            residual_absolute_difference=abs(direct_residual - gram_residual),
            upper_bound_ok=upper_bound_ok,
            residual_match_ok=residual_match_ok,
        ))

        exact_hf_u = real(exact_state' * components.au * exact_state)
        exact_hf_h = real(exact_state' * components.ah * exact_state)
        rb_hf_u = real(reduced_state' * reduced.au * reduced_state)
        rb_hf_h = real(reduced_state' * reduced.ah * reduced_state)
        energy_u(value) = first(exact_ground(components, value, h1))
        energy_h(value) = first(exact_ground(components, u1, value))
        fd_u, fd_u_coarse, fd_u_fine, fd_u_stability =
            stable_fd_derivative(energy_u, u1)
        fd_h, fd_h_coarse, fd_h_fine, fd_h_stability =
            stable_fd_derivative(energy_h, h1)
        nondegenerate = exact_gap > 1.0e-8
        u_ok = !nondegenerate || (
            within_mixed_tolerance(exact_hf_u, fd_u) &&
            within_mixed_tolerance(rb_hf_u, exact_hf_u)
        )
        h_ok = !nondegenerate || (
            within_mixed_tolerance(exact_hf_h, fd_h) &&
            within_mixed_tolerance(rb_hf_h, exact_hf_h)
        )
        push!(slope_rows, (
            holdout_index=holdout_index,
            u1=u1,
            h1=h1,
            nondegenerate=nondegenerate,
            exact_gap=exact_gap,
            exact_hf_u=exact_hf_u,
            rb_analytic_u=rb_hf_u,
            finite_difference_u=fd_u,
            finite_difference_u_coarse=fd_u_coarse,
            finite_difference_u_fine=fd_u_fine,
            finite_difference_u_stability=fd_u_stability,
            rb_vs_exact_u_abs=abs(rb_hf_u - exact_hf_u),
            exact_vs_fd_u_abs=abs(exact_hf_u - fd_u),
            u_slope_ok=u_ok,
            exact_hf_h=exact_hf_h,
            rb_analytic_h=rb_hf_h,
            finite_difference_h=fd_h,
            finite_difference_h_coarse=fd_h_coarse,
            finite_difference_h_fine=fd_h_fine,
            finite_difference_h_stability=fd_h_stability,
            rb_vs_exact_h_abs=abs(rb_hf_h - exact_hf_h),
            exact_vs_fd_h_abs=abs(exact_hf_h - fd_h),
            h_slope_ok=h_ok,
        ))
    end
    holdout_slope_seconds = (time_ns() - holdout_started) / 1.0e9

    write_csv(
        joinpath(outdir, "affine_checks.csv"),
        propertynames(first(affine_rows)),
        affine_rows,
    )
    write_csv(
        joinpath(outdir, "rb_grid.csv"),
        propertynames(first(grid_rows)),
        grid_rows,
    )
    write_csv(
        joinpath(outdir, "holdouts.csv"),
        propertynames(first(holdout_rows)),
        holdout_rows,
    )
    write_csv(
        joinpath(outdir, "slopes.csv"),
        propertynames(first(slope_rows)),
        slope_rows,
    )
    singular_rows = [(
        index=index,
        singular_value=value,
        retained=index <= snapshots.rank,
    ) for (index, value) in enumerate(snapshots.singular_values)]
    write_csv(
        joinpath(outdir, "snapshot_singular_values.csv"),
        propertynames(first(singular_rows)),
        singular_rows,
    )

    max_affine = maximum(row.action_relative_error for row in affine_rows)
    max_energy_error = maximum(row.ritz_minus_exact for row in holdout_rows)
    min_energy_error = minimum(row.ritz_minus_exact for row in holdout_rows)
    max_direct_residual = maximum(row.ritz_direct_residual for row in holdout_rows)
    max_residual_difference = maximum(row.residual_absolute_difference for row in holdout_rows)
    max_rb_slope_error = maximum(vcat(
        [row.rb_vs_exact_u_abs for row in slope_rows],
        [row.rb_vs_exact_h_abs for row in slope_rows],
    ))
    max_exact_fd_error = maximum(vcat(
        [row.exact_vs_fd_u_abs for row in slope_rows],
        [row.exact_vs_fd_h_abs for row in slope_rows],
    ))
    max_component_invariance_error = maximum((
        reduced.a0_invariance_error,
        reduced.au_invariance_error,
        reduced.ah_invariance_error,
    ))
    affine_gate = max_affine <= 1.0e-12
    upper_bound_gate = all(row.upper_bound_ok for row in holdout_rows)
    residual_gate = all(row.residual_match_ok for row in holdout_rows)
    slope_gate = all(row.u_slope_ok && row.h_slope_ok for row in slope_rows)
    rank_gate = snapshots.rank < length(grid_rows) / 2
    holdout_gate = length(holdout_rows) >= 10
    validation_seconds = affine_seconds + holdout_slope_seconds
    internal_seconds = (time_ns() - total_started) / 1.0e9
    summary = [(
        mode="rb",
        nm=PILOT_NM,
        basis_dimension=components.sector.basis.dim,
        requested_grid_points=length(grid_rows),
        snapshot_count=length(snapshots.points),
        retained_rank=snapshots.rank,
        retained_snapshot_condition=snapshots.retained_condition,
        raw_snapshot_condition=snapshots.raw_condition,
        reduced_basis_orthogonality_error=snapshots.orthogonality_error,
        holdout_count=length(holdout_rows),
        setup_seconds=components.setup_seconds,
        snapshot_projection_seconds=snapshot_projection_seconds,
        reduced_grid_seconds=reduced_grid_seconds,
        validation_seconds=validation_seconds,
        internal_seconds=internal_seconds,
        max_affine_action_relative_error=max_affine,
        min_ritz_minus_exact=min_energy_error,
        max_ritz_minus_exact=max_energy_error,
        max_ritz_direct_residual=max_direct_residual,
        max_direct_vs_gram_residual_difference=max_residual_difference,
        max_rb_vs_exact_hf_slope_abs=max_rb_slope_error,
        max_exact_hf_vs_fd_slope_abs=max_exact_fd_error,
        a0_subspace_invariance_relative_error=reduced.a0_invariance_error,
        au_subspace_invariance_relative_error=reduced.au_invariance_error,
        ah_subspace_invariance_relative_error=reduced.ah_invariance_error,
        max_component_subspace_invariance_relative_error=max_component_invariance_error,
        a0_raw_hermiticity_absolute_error=components.a0_raw_hermiticity_absolute_error,
        au_raw_hermiticity_absolute_error=components.au_raw_hermiticity_absolute_error,
        ah_raw_hermiticity_absolute_error=components.ah_raw_hermiticity_absolute_error,
        max_raw_hermiticity_absolute_error=components.max_raw_hermiticity_absolute_error,
        a0_raw_hermiticity_relative_error=components.a0_raw_hermiticity_relative_error,
        au_raw_hermiticity_relative_error=components.au_raw_hermiticity_relative_error,
        ah_raw_hermiticity_relative_error=components.ah_raw_hermiticity_relative_error,
        max_raw_hermiticity_relative_error=components.max_raw_hermiticity_relative_error,
        julia_version=string(VERSION),
        fuzzified_version=string(Base.pkgversion(FuzzifiED)),
        julia_threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),
        fuzzified_threads=FuzzifiED.NumThreads,
        blas_vendor=string(BLAS.vendor()),
        blas_config=replace(replace(string(BLAS.get_config()), ',' => ';'), '\n' => " | "),
        affine_gate=affine_gate,
        holdout_count_gate=holdout_gate,
        upper_bound_gate=upper_bound_gate,
        residual_gate=residual_gate,
        slope_gate=slope_gate,
        rank_gate=rank_gate,
        protected_dimensions_status="unmeasured_ground_sector_only",
        tuning_cost_status="unmeasured_ground_sector_only",
    )]
    write_csv(
        joinpath(outdir, "rb_internal_summary.csv"),
        propertynames(first(summary)),
        summary,
    )
    @printf(
        "RB grid=%d dim=%d snapshots=%d rank=%d holdouts=%d internal=%.6f max_dE=%.3e max_residual=%.3e\n",
        length(grid_rows), components.sector.basis.dim, length(snapshots.points),
        snapshots.rank, length(holdout_rows), internal_seconds,
        max_energy_error, max_direct_residual,
    )
    @printf(
        "GATES affine=%s holdouts=%s upper=%s residual=%s slopes=%s rank=%s\n",
        affine_gate, holdout_gate, upper_bound_gate, residual_gate, slope_gate,
        rank_gate,
    )
end

function main(args=ARGS)
    opt = parse_pilot_cli(args)
    mkpath(opt.outdir)
    println("O(5) affine RBM pilot: mode=$(opt.mode), Julia=$(VERSION), FuzzifiED=$(Base.pkgversion(FuzzifiED))")
    println("Production convention: H(U1,h1)=H_density-U1*H_gradient+h1*H_field")
    if opt.mode == :direct
        run_direct(opt.outdir)
    else
        run_rb(opt.outdir)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
