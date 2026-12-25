#!/usr/bin/env julia

# Memory-bounded SO(5) DQCP OPE calculation.
#
# At half filling and Lz=0 the weight-(1,1) Hilbert space is invariant under
# three of the five Z2 symmetries used at zero Cartan weight: particle-hole,
# flavour-pair exchange and pi rotation about y.  Eight independent sector
# jobs diagonalize those blocks.  A final merge job reconstructs only the
# selected bases and evaluates density matrix elements without materializing
# another Hamiltonian.

include(joinpath(@__DIR__, "so5_dqcp_ope.jl"))
using Serialization

const WEIGHT11_SECTORS = (
    (particle_hole=1, exchange_x=1, rotation_y=1),
    (particle_hole=1, exchange_x=1, rotation_y=-1),
    (particle_hole=1, exchange_x=-1, rotation_y=1),
    (particle_hole=1, exchange_x=-1, rotation_y=-1),
    (particle_hole=-1, exchange_x=1, rotation_y=1),
    (particle_hole=-1, exchange_x=1, rotation_y=-1),
    (particle_hole=-1, exchange_x=-1, rotation_y=1),
    (particle_hole=-1, exchange_x=-1, rotation_y=-1),
)

function parse_bool(name, raw)
    value = lowercase(strip(raw))
    value in ("1", "true", "yes") && return true
    value in ("0", "false", "no") && return false
    error("--$name must be true or false")
end

function parse_block_cli(args)
    opts = Dict(
        "stage" => "zero",
        "nm" => "6",
        "states" => "8",
        "u0" => "1.0",
        "v0" => "auto",
        "sector-index" => "1",
        "num-th" => "1",
        "eig-tol" => "1e-8",
        "ncv" => "0",
        "save-all-states" => "false",
        "outdir" => joinpath(@__DIR__, "results", "block_ope_nm6"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    nm = parse(Int, opts["nm"])
    v0 = opts["v0"] == "auto" ? -get(TUNED_V_OVER_U, nm, TUNED_V_OVER_U[6]) : parse(Float64, opts["v0"])
    result = (
        stage=opts["stage"],
        nm=nm,
        nstates=parse(Int, opts["states"]),
        u0=parse(Float64, opts["u0"]),
        v0=v0,
        sector_index=parse(Int, opts["sector-index"]),
        num_th=parse(Int, opts["num-th"]),
        eig_tol=parse(Float64, opts["eig-tol"]),
        ncv=parse(Int, opts["ncv"]),
        save_all_states=parse_bool("save-all-states", opts["save-all-states"]),
        outdir=abspath(opts["outdir"]),
    )
    result.stage in ("zero", "sector", "merge") || error("--stage must be zero, sector, or merge")
    1 <= result.sector_index <= length(WEIGHT11_SECTORS) || error("--sector-index must be in 1:8")
    result.nstates >= 4 || error("--states must be at least 4")
    result.num_th >= 1 || error("--num-th must be positive")
    return result
end

function dqcp_qnd(nm, nf=4)
    no = nf * nm
    return [
        GetNeQNDiag(no),
        GetLz2QNDiag(nm, nf),
        GetFlavQNDiag(nm, nf, Dict(1 => 1, 3 => -1)),
        GetFlavQNDiag(nm, nf, Dict(2 => 1, 4 => -1), 2),
    ]
end

function dqcp_qnf(nm, nf=4)
    return [
        GetParityQNOffd(nm, nf, [3, 4, 1, 2], Dict(1 => -1, 2 => -1)),
        GetFlavPermQNOffd(nm, nf, [[1, 3]], Dict(1 => -1)),
        GetFlavPermQNOffd(nm, nf, [[2, 4]], Dict(2 => -1)),
        GetFlavPermQNOffd(nm, nf, [2, 1, 4, 3]),
        GetRotyQNOffd(nm, nf),
    ]
end

weight11_qnf(nm, nf=4) = dqcp_qnf(nm, nf)[[1, 4, 5]]

function atomic_write(writer, path)
    ispath(path) && error("Refusing to overwrite existing output: $path")
    mkpath(dirname(path))
    temp_path, temp_io = mktemp(dirname(path); cleanup=false)
    try
        writer(temp_io)
        flush(temp_io)
        close(temp_io)
        ispath(path) && error("Refusing to overwrite existing output: $path")
        mv(temp_path, path; force=false)
    catch
        isopen(temp_io) && close(temp_io)
        ispath(temp_path) && rm(temp_path; force=true)
        rethrow()
    end
    return path
end

function atomic_serialize(path, value)
    return atomic_write(path) do io
        serialize(io, value)
    end
end

function write_rows(path, rows)
    isempty(rows) && error("Cannot write an empty table to $path")
    columns = propertynames(first(rows))
    atomic_write(path) do io
        println(io, join(columns, ','))
        for row in rows
            println(io, join((getproperty(row, column) for column in columns), ','))
        end
    end
end

function read_one_row(path)
    lines = readlines(path)
    length(lines) == 2 || error("Expected one data row in $path")
    names = Symbol.(split(lines[1], ','))
    values = split(lines[2], ',')
    length(names) == length(values) || error("Malformed CSV row in $path")
    return Dict(names .=> values)
end

function diagonalize_block(basis, h_terms, l2_terms, c2_terms, nstates; eig_tol=1e-8, ncv=0, num_th=1)
    count = min(nstates, basis.dim - 2)
    count >= 4 || error("Basis dimension $(basis.dim) is too small")
    hmat = OpMat(Operator(basis, h_terms))
    h_nnz = hmat.nel
    krylov = ncv == 0 ? min(max(2 * count, count + 10), basis.dim) : min(ncv, basis.dim)
    energies, states = GetEigensystem(hmat, count; tol=eig_tol, ncv=krylov, num_th=num_th)
    residuals = [norm(hmat * states[:, i] - energies[i] * states[:, i]) for i in eachindex(energies)]

    # Release the dominant Hamiltonian before constructing the much smaller
    # diagnostic matrices.  This is essential for a bounded peak at N=10.
    hmat = nothing
    GC.gc(true)
    l2mat = OpMat(Operator(basis, l2_terms))
    l2_values = [real(states[:, i]' * l2mat * states[:, i]) for i in eachindex(energies)]
    l2_nnz = l2mat.nel
    l2mat = nothing
    GC.gc(true)
    c2mat = OpMat(Operator(basis, c2_terms))
    c2_values = [real(states[:, i]' * c2mat * states[:, i]) for i in eachindex(energies)]
    c2_nnz = c2mat.nel
    c2mat = nothing
    GC.gc(true)

    labels = [(
        index=i,
        energy=real(energies[i]),
        state=states[:, i],
        ell=spin_from_l2(l2_values[i]),
        l2=l2_values[i],
        c2=c2_values[i],
        h_residual=residuals[i],
    ) for i in eachindex(energies)]
    return labels, (h_nnz=h_nnz, l2_nnz=l2_nnz, c2_nnz=c2_nnz, ncv=krylov)
end

function run_zero_stage(opt)
    nf = 4
    no = nf * opt.nm
    ne = 2 * opt.nm
    qnd = dqcp_qnd(opt.nm, nf)
    qnf = dqcp_qnf(opt.nm, nf)
    cfs00 = Confs(no, [ne, 0, 0, 0], qnd)
    basis_even = Basis(cfs00, [1, 1, 1, 1, 1], qnf)
    basis_phi00 = Basis(cfs00, [-1, 1, 1, -1, 1], qnf)
    h_terms = hamiltonian_terms(opt.nm, opt.u0, opt.v0)
    l2_terms = GetL2Terms(opt.nm, nf)
    c2_terms = GetC2Terms(opt.nm, nf, :Sp)

    even, even_stats = diagonalize_block(
        basis_even, h_terms, l2_terms, c2_terms, opt.nstates;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    phi_labels, phi_stats = diagonalize_block(
        basis_phi00, h_terms, l2_terms, c2_terms, opt.nstates;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    vacuum = pick(even, 0, 0; index=1, label="vacuum")
    singlet = pick(even, 0, 0; index=2, label="singlet S")
    stress = pick(even, 2, 0; index=1, label="stress tensor")
    phi00 = pick(phi_labels, 0, 2; index=1, label="phi(0,0)")

    density = GetDensityObs(opt.nm, nf, GAMMA2)
    n00_terms = SimplifyTerms(GetComponent(density, 0.0, 0.0))
    n20_terms = SimplifyTerms(GetComponent(density, 2.0, 0.0))
    n00_even_to_phi = Operator(basis_even, basis_phi00, n00_terms; red_q=1)
    n20_even_to_phi = Operator(basis_even, basis_phi00, n20_terms; red_q=1)
    n00_phi_to_even = Operator(basis_phi00, basis_even, n00_terms; red_q=1)
    n20_phi_to_even = Operator(basis_phi00, basis_even, n20_terms; red_q=1)
    normalization = phi00.state' * n00_even_to_phi * vacuum.state
    normalization_back = vacuum.state' * n00_phi_to_even * phi00.state

    row = (
        nm=opt.nm,
        u0=opt.u0,
        v0=opt.v0,
        basis_even_dim=basis_even.dim,
        basis_phi00_dim=basis_phi00.dim,
        h_nnz_even=even_stats.h_nnz,
        h_nnz_phi00=phi_stats.h_nnz,
        vacuum_energy=vacuum.energy,
        phi00_energy=phi00.energy,
        singlet_energy=singlet.energy,
        stress_energy=stress.energy,
        density_normalization=real(normalization),
        normalization_back=real(normalization_back),
        f_phi_phi_s=abs(phi00.state' * n00_even_to_phi * singlet.state / normalization),
        f_phi_phi_s_back=abs(singlet.state' * n00_phi_to_even * phi00.state / normalization_back),
        f_phi_phi_stress=sqrt(15 / 8) * abs(phi00.state' * n20_even_to_phi * stress.state / normalization),
        f_phi_phi_stress_back=sqrt(15 / 8) * abs(stress.state' * n20_phi_to_even * phi00.state / normalization_back),
        max_h_residual=max(maximum(x.h_residual for x in even), maximum(x.h_residual for x in phi_labels)),
    )
    path = joinpath(opt.outdir, "zero.csv")
    write_rows(path, [row])
    println("zero stage wrote $path")
end

function target_name(label)
    label.ell == 0 && near(label.c2, 2) && return "phi"
    label.ell == 1 && near(label.c2, 3) && return "current"
    label.ell == 0 && near(label.c2, 5) && return "tensor"
    return ""
end

function run_sector_stage(opt)
    sector = WEIGHT11_SECTORS[opt.sector_index]
    data_path = joinpath(opt.outdir, @sprintf("weight11_sector_%d.jls", opt.sector_index))
    states_path = joinpath(opt.outdir, @sprintf("weight11_sector_%d_states.jls", opt.sector_index))
    meta_path = joinpath(opt.outdir, @sprintf("weight11_sector_%d.csv", opt.sector_index))
    final_paths = opt.save_all_states ? (states_path, data_path, meta_path) : (data_path, meta_path)
    for path in final_paths
        ispath(path) && error("Refusing to overwrite existing sector output: $path")
    end

    nf = 4
    no = nf * opt.nm
    ne = 2 * opt.nm
    cfs11 = Confs(no, [ne, 0, 1, 1], dqcp_qnd(opt.nm, nf))
    basis = Basis(
        cfs11,
        [sector.particle_hole, sector.exchange_x, sector.rotation_y],
        weight11_qnf(opt.nm, nf),
    )
    labels, stats = diagonalize_block(
        basis,
        hamiltonian_terms(opt.nm, opt.u0, opt.v0),
        GetL2Terms(opt.nm, nf),
        GetC2Terms(opt.nm, nf, :Sp),
        opt.nstates;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    candidates = NamedTuple[]
    for label in labels
        target = target_name(label)
        isempty(target) && continue
        push!(candidates, (
            target=target,
            state_index=label.index,
            energy=label.energy,
            ell=label.ell,
            l2=label.l2,
            c2=label.c2,
            h_residual=label.h_residual,
            state=copy(label.state),
        ))
    end
    isempty(candidates) && @warn "No phi/current/tensor candidate found in sector $(opt.sector_index)"
    saved_levels = opt.save_all_states ? [(
        operator_id=@sprintf("nm%d_w11_s%d_k%d", opt.nm, opt.sector_index, label.index),
        state_index=label.index,
        energy=label.energy,
        ell=label.ell,
        l2=label.l2,
        c2=label.c2,
        h_residual=label.h_residual,
        state=copy(label.state),
    ) for label in labels] : NamedTuple[]
    compact_data = (
        nm=opt.nm,
        u0=opt.u0,
        v0=opt.v0,
        sector_index=opt.sector_index,
        sector=sector,
        basis_dim=basis.dim,
        h_nnz=stats.h_nnz,
        l2_nnz=stats.l2_nnz,
        c2_nnz=stats.c2_nnz,
        ncv=stats.ncv,
        candidates=candidates,
    )

    # Publish the large state file first, then the compact checkpoint, and the
    # metadata CSV last.  The CSV is the completion marker for the sector.
    # Every final file appears only after its same-directory temporary file is
    # closed, so interruption cannot leave a half-written final path.
    if opt.save_all_states
        atomic_serialize(states_path, (
            nm=opt.nm,
            u0=opt.u0,
            v0=opt.v0,
            sector_index=opt.sector_index,
            sector=sector,
            basis_dim=basis.dim,
            levels=saved_levels,
        ))
        println("saved_all_states=$(length(saved_levels)) path=$states_path")
    end
    atomic_serialize(data_path, compact_data)
    rows = [(
        nm=opt.nm,
        operator_id=@sprintf("nm%d_w11_s%d_k%d", opt.nm, opt.sector_index, label.index),
        sector_index=opt.sector_index,
        particle_hole=sector.particle_hole,
        exchange_x=sector.exchange_x,
        rotation_y=sector.rotation_y,
        basis_dim=basis.dim,
        h_nnz=stats.h_nnz,
        state_index=label.index,
        energy=label.energy,
        ell=label.ell,
        l2=label.l2,
        c2=label.c2,
        target=target_name(label),
        classification="U",
        classification_label="raw_weight11_low_energy_state",
        h_residual=label.h_residual,
    ) for label in labels]
    write_rows(meta_path, rows)
    @printf("sector=%d labels=(%d,%d,%d) dim=%d H_nnz=%d candidates=%d wrote=%s\n",
        opt.sector_index, sector.particle_hole, sector.exchange_x, sector.rotation_y, basis.dim,
        stats.h_nnz, length(candidates), data_path)
end

function load_sector_data(outdir)
    return [open(joinpath(outdir, @sprintf("weight11_sector_%d.jls", index)), "r") do io
        deserialize(io)
    end for index in eachindex(WEIGHT11_SECTORS)]
end

function select_candidate(data, target)
    found = NamedTuple[]
    for sector_data in data, candidate in sector_data.candidates
        candidate.target == target || continue
        push!(found, merge(candidate, (
            sector_index=sector_data.sector_index,
            sector=sector_data.sector,
            basis_dim=sector_data.basis_dim,
        )))
    end
    isempty(found) && error("No $target candidate found; increase --states")
    sort!(found; by=x -> x.energy)
    return first(found)
end

function validate_target_sectors(phi, current, tensor)
    expected = Dict(
        "phi" => (particle_hole=-1, exchange_x=-1, rotation_y=1),
        "current" => (particle_hole=1, exchange_x=1, rotation_y=-1),
        "tensor" => (particle_hole=1, exchange_x=1, rotation_y=1),
    )
    actual = Dict("phi" => phi.sector, "current" => current.sector, "tensor" => tensor.sector)
    for name in keys(expected)
        actual[name] == expected[name] || error(
            "$name selected in sector $(actual[name]), expected $(expected[name]); " *
            "increase --states or audit a near-degenerate subspace",
        )
    end
end

function run_merge_stage(opt)
    zero = read_one_row(joinpath(opt.outdir, "zero.csv"))
    data = load_sector_data(opt.outdir)
    any(x.nm != opt.nm for x in data) && error("Sector N does not match --nm=$(opt.nm)")
    phi = select_candidate(data, "phi")
    current = select_candidate(data, "current")
    tensor = select_candidate(data, "tensor")
    validate_target_sectors(phi, current, tensor)

    nf = 4
    no = nf * opt.nm
    ne = 2 * opt.nm
    cfs11 = Confs(no, [ne, 0, 1, 1], dqcp_qnd(opt.nm, nf))
    qnf11 = weight11_qnf(opt.nm, nf)
    selected = Dict("phi" => phi, "current" => current, "tensor" => tensor)
    bases = Dict{String, Any}()
    for (name, candidate) in selected
        sec = candidate.sector
        bases[name] = Basis(
            cfs11,
            [sec.particle_hole, sec.exchange_x, sec.rotation_y],
            qnf11,
        )
        bases[name].dim == length(candidate.state) || error("Saved $name vector has the wrong dimension")
    end

    density = GetDensityObs(opt.nm, nf, GAMMA2)
    n00_terms = SimplifyTerms(GetComponent(density, 0.0, 0.0))
    n10_terms = SimplifyTerms(GetComponent(density, 1.0, 0.0))
    n00_t_to_phi = Operator(bases["tensor"], bases["phi"], n00_terms; red_q=1)
    n00_phi_to_t = Operator(bases["phi"], bases["tensor"], n00_terms; red_q=1)
    n10_j_to_phi = Operator(bases["current"], bases["phi"], n10_terms; red_q=1)
    n10_phi_to_j = Operator(bases["phi"], bases["current"], n10_terms; red_q=1)
    normalization = parse(Float64, zero[:density_normalization])
    normalization_back = parse(Float64, zero[:normalization_back])
    f_t = sqrt(2) * abs(phi.state' * n00_t_to_phi * tensor.state / normalization)
    f_t_back = sqrt(2) * abs(tensor.state' * n00_phi_to_t * phi.state / normalization_back)
    f_j = sqrt(3) * abs(phi.state' * n10_j_to_phi * current.state / normalization)
    f_j_back = sqrt(3) * abs(current.state' * n10_phi_to_j * phi.state / normalization_back)

    vacuum_energy = parse(Float64, zero[:vacuum_energy])
    current_scale = (current.energy - vacuum_energy) / 2
    f_s = parse(Float64, zero[:f_phi_phi_s])
    f_s_back = parse(Float64, zero[:f_phi_phi_s_back])
    f_stress = parse(Float64, zero[:f_phi_phi_stress])
    f_stress_back = parse(Float64, zero[:f_phi_phi_stress_back])
    residuals = [parse(Float64, zero[:max_h_residual])]
    append!(residuals, [candidate.h_residual for candidate in values(selected)])
    sector_dims = [x.basis_dim for x in data]
    sector_nnz = [x.h_nnz for x in data]
    row = (
        nm=opt.nm,
        u0=parse(Float64, zero[:u0]),
        v0=parse(Float64, zero[:v0]),
        basis_even_dim=parse(Int, zero[:basis_even_dim]),
        basis_phi00_dim=parse(Int, zero[:basis_phi00_dim]),
        basis_weight11_dim=sum(sector_dims),
        max_weight11_sector_dim=maximum(sector_dims),
        weight11_sector_dims=join(sector_dims, ';'),
        sum_weight11_h_nnz=sum(sector_nnz),
        max_weight11_h_nnz=maximum(sector_nnz),
        phi_sector=phi.sector_index,
        current_sector=current.sector_index,
        tensor_sector=tensor.sector_index,
        delta_phi=(parse(Float64, zero[:phi00_energy]) - vacuum_energy) / current_scale,
        delta_s=(parse(Float64, zero[:singlet_energy]) - vacuum_energy) / current_scale,
        delta_t=(tensor.energy - vacuum_energy) / current_scale,
        delta_j=(current.energy - vacuum_energy) / current_scale,
        delta_stress=(parse(Float64, zero[:stress_energy]) - vacuum_energy) / current_scale,
        f_phi_phi_s=f_s,
        f_phi_phi_j=f_j,
        f_phi_phi_t=f_t,
        f_phi_phi_stress=f_stress,
        f_phi_phi_s_back=f_s_back,
        f_phi_phi_j_back=f_j_back,
        f_phi_phi_t_back=f_t_back,
        f_phi_phi_stress_back=f_stress_back,
        density_normalization=abs(normalization),
        normalization_back=abs(normalization_back),
        normalization="paper_unit_2pt",
        block_method="weight11_particle_hole_exchange_x_rotation_y",
        conjugacy_error=maximum((
            abs(abs(normalization) - abs(normalization_back)),
            abs(f_s - f_s_back), abs(f_j - f_j_back),
            abs(f_t - f_t_back), abs(f_stress - f_stress_back),
        )),
        max_h_residual=maximum(residuals),
    )
    out = joinpath(opt.outdir, @sprintf("so5_dqcp_ope_nm%d_blocked.csv", opt.nm))
    write_rows(out, [row])
    @printf("blocked Delta(phi,S,T,J,stress) = %.8f %.8f %.8f %.8f %.8f\n",
        row.delta_phi, row.delta_s, row.delta_t, row.delta_j, row.delta_stress)
    @printf("blocked f(S,J,T,stress) = %.8f %.8f %.8f %.8f; conjugacy=%.3e\n",
        row.f_phi_phi_s, row.f_phi_phi_j, row.f_phi_phi_t,
        row.f_phi_phi_stress, row.conjugacy_error)
    println("merge stage wrote $out")
end

function block_main(args=ARGS)
    opt = parse_block_cli(args)
    FuzzifiED.NumThreads = opt.num_th
    mkpath(opt.outdir)
    println("SO(5) DQCP blocked OPE stage=$(opt.stage) N=$(opt.nm) states=$(opt.nstates) threads=$(opt.num_th)")
    opt.stage == "zero" && return run_zero_stage(opt)
    opt.stage == "sector" && return run_sector_stage(opt)
    return run_merge_stage(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && block_main()
