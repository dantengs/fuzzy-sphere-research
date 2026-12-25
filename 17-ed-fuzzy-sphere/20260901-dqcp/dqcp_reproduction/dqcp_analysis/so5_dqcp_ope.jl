#!/usr/bin/env julia

# Low-N implementation of the four OPE ratios in Appendix D of
# Zhou, Hu, Zhu and He, Phys. Rev. X 14, 021044 (2024).
#
# The script intentionally computes only published-normalisation quantities.
# New sss/stt/ttt measurements require additional microscopic singlet/tensor
# operators and are not silently inferred from these vector-density matrix elements.

using FuzzifiED
using LinearAlgebra
using Printf

FuzzifiED.ElementType = Float64

# N=6..10 are the paper values.  N=5 is reconstructed locally by solving
# Delta_stress(V/U)=3, because the paper uses N=5 in its OPE extrapolation but
# does not tabulate the corresponding coupling.
const TUNED_V_OVER_U = Dict(5 => 0.86429, 6 => 0.8617, 7 => 0.8717, 8 => 0.8904, 9 => 0.9150, 10 => 0.9437)

const TAUX = [0.0 1.0; 1.0 0.0]
const TAUY = [0.0 -im; im 0.0]
const TAUZ = [1.0 0.0; 0.0 -1.0]
const ID2 = Matrix{Float64}(I, 2, 2)

# Paper Appendix: gamma^2 = I tensor tau^z is the zero-Cartan-weight vector density.
const GAMMA2 = real.(kron(ID2, TAUZ))

function parse_cli(args)
    opts = Dict(
        "nm" => "4",
        "states" => "24",
        "num-th" => "1",
        "u0" => "1.0",
        "v0" => "auto",
        "out" => joinpath(@__DIR__, "results", "dqcp_ope_nm4.csv"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    nm = parse(Int, opts["nm"])
    nm >= 3 || error("--nm must be at least 3")
    v0 = if opts["v0"] == "auto"
        haskey(TUNED_V_OVER_U, nm) || error("No tuned V/U is registered for N=$nm; pass --v0 explicitly")
        -TUNED_V_OVER_U[nm]
    else
        parse(Float64, opts["v0"])
    end
    return (
        nm=nm,
        nstates=parse(Int, opts["states"]),
        num_th=parse(Int, opts["num-th"]),
        u0=parse(Float64, opts["u0"]),
        v0=v0,
        out=abspath(opts["out"]),
    )
end

near(x, y; atol=8e-4) = abs(real(x) - y) < atol

function spin_from_l2(l2)
    value = max(real(l2), 0.0)
    candidate = round(Int, (-1 + sqrt(1 + 4value)) / 2)
    return near(value, candidate * (candidate + 1)) ? candidate : -1
end

function hamiltonian_terms(nm, u0, v0)
    nf = 4
    omega = [i - j == nf / 2 ? 1 : 0 for i in 1:nf, j in 1:nf]
    return SimplifyTerms(
        GetDenIntTerms(nm, nf, [u0]) + GetPairIntTerms(nm, nf, [v0], omega)
    )
end

function label_states(basis, h_terms, l2_terms, c2_terms, nstates; stats=nothing)
    count = min(nstates, basis.dim - 2)
    count >= 4 || error("Basis dimension $(basis.dim) is too small")
    hmat = OpMat(Operator(basis, h_terms))
    stats !== nothing && (stats[:h_nnz] = hmat.nel)
    energies, states = GetEigensystem(hmat, count)
    l2mat = OpMat(Operator(basis, l2_terms))
    stats !== nothing && (stats[:l2_nnz] = l2mat.nel)
    c2mat = OpMat(Operator(basis, c2_terms))
    stats !== nothing && (stats[:c2_nnz] = c2mat.nel)
    return [begin
        state = states[:, i]
        l2 = real(state' * l2mat * state)
        c2 = real(state' * c2mat * state)
        (
            energy=real(energies[i]),
            state=state,
            ell=spin_from_l2(l2),
            l2=l2,
            c2=c2,
            h_residual=norm(hmat * state - energies[i] * state),
        )
    end for i in eachindex(energies)]
end

function pick(labels, ell, c2; index=1, label="state")
    candidates = filter(labels) do row
        row.ell == ell && near(row.c2, c2)
    end
    length(candidates) >= index || error(
        "Missing $label: ell=$ell C2=$c2 index=$index, found $(length(candidates)); increase --states"
    )
    return candidates[index]
end

function write_single_row(path, row)
    mkpath(dirname(path))
    names = propertynames(row)
    open(path, "w") do io
        println(io, join(names, ','))
        println(io, join((getproperty(row, name) for name in names), ','))
    end
end

function write_level_audit(path, groups)
    open(path, "w") do io
        println(io, "group,index,energy,ell,l2,c2,h_residual")
        for (group, labels) in groups
            for (index, row) in enumerate(labels)
                println(io, join((group, index, row.energy, row.ell, row.l2, row.c2, row.h_residual), ','))
            end
        end
    end
end

function measure_dqcp_ope(nm, u0, v0; nstates=24)
    nf = 4
    no = nf * nm
    ne = 2 * nm
    qnd = [
        GetNeQNDiag(no),
        GetLz2QNDiag(nm, nf),
        GetFlavQNDiag(nm, nf, Dict(1 => 1, 3 => -1)),
        GetFlavQNDiag(nm, nf, Dict(2 => 1, 4 => -1), 2),
    ]
    qnf = [
        GetParityQNOffd(nm, nf, [3, 4, 1, 2], Dict(1 => -1, 2 => -1)),
        GetFlavPermQNOffd(nm, nf, [[1, 3]], Dict(1 => -1)),
        GetFlavPermQNOffd(nm, nf, [[2, 4]], Dict(2 => -1)),
        GetFlavPermQNOffd(nm, nf, [2, 1, 4, 3]),
        GetRotyQNOffd(nm, nf),
    ]
    h_terms = hamiltonian_terms(nm, u0, v0)
    l2_terms = GetL2Terms(nm, nf)
    c2_terms = GetC2Terms(nm, nf, :Sp)

    # Zero-weight states.  These exact blocks are the same blocks identified in
    # the Table-II reproduction and avoid arbitrary mixtures of zero-weight copies.
    cfs00 = Confs(no, [ne, 0, 0, 0], qnd)
    basis_even = Basis(cfs00, [1, 1, 1, 1, 1], qnf)
    basis_phi00 = Basis(cfs00, [-1, 1, 1, -1, 1], qnf)
    even_stats = Dict{Symbol, Int}()
    phi00_stats = Dict{Symbol, Int}()
    weight11_stats = Dict{Symbol, Int}()
    even = label_states(basis_even, h_terms, l2_terms, c2_terms, nstates; stats=even_stats)
    phi00_sector = label_states(basis_phi00, h_terms, l2_terms, c2_terms, nstates; stats=phi00_stats)

    vacuum = pick(even, 0, 0; index=1, label="vacuum")
    singlet = pick(even, 0, 0; index=2, label="singlet S")
    stress = pick(even, 2, 0; index=1, label="stress tensor")
    phi00 = pick(phi00_sector, 0, 2; index=1, label="phi(0,0)")

    # The (sigma1,sigma2)=(1,1) component has weight multiplicity one for the
    # low 5, 10 and 14 representations.  We keep the full basis at low N and
    # identify states by exact L^2 and Casimir, not by an energy ordinal alone.
    cfs11 = Confs(no, [ne, 0, 1, 1], qnd)
    basis11 = Basis(cfs11)
    weight11 = label_states(basis11, h_terms, l2_terms, c2_terms, nstates; stats=weight11_stats)
    phi11 = pick(weight11, 0, 2; index=1, label="phi(1,1)")
    current11 = pick(weight11, 1, 3; index=1, label="J(1,1)")
    tensor11 = pick(weight11, 0, 5; index=1, label="T(1,1)")

    density = GetDensityObs(nm, nf, GAMMA2)
    n00_terms = SimplifyTerms(GetComponent(density, 0.0, 0.0))
    n10_terms = SimplifyTerms(GetComponent(density, 1.0, 0.0))
    n20_terms = SimplifyTerms(GetComponent(density, 2.0, 0.0))

    n00_even_to_phi = Operator(basis_even, basis_phi00, n00_terms; red_q=1)
    n20_even_to_phi = Operator(basis_even, basis_phi00, n20_terms; red_q=1)
    n00_phi_to_even = Operator(basis_phi00, basis_even, n00_terms; red_q=1)
    n20_phi_to_even = Operator(basis_phi00, basis_even, n20_terms; red_q=1)
    n00_11 = Operator(basis11, n00_terms)
    n10_11 = Operator(basis11, n10_terms)

    normalization = phi00.state' * n00_even_to_phi * vacuum.state
    normalization_back = vacuum.state' * n00_phi_to_even * phi00.state

    f_phi_phi_s = abs(phi00.state' * n00_even_to_phi * singlet.state / normalization)
    f_phi_phi_stress = sqrt(15 / 8) * abs(
        phi00.state' * n20_even_to_phi * stress.state / normalization
    )
    f_phi_phi_j = sqrt(3) * abs(
        phi11.state' * n10_11 * current11.state / normalization
    )
    f_phi_phi_t = sqrt(2) * abs(
        phi11.state' * n00_11 * tensor11.state / normalization
    )

    f_phi_phi_s_back = abs(singlet.state' * n00_phi_to_even * phi00.state / normalization_back)
    f_phi_phi_stress_back = sqrt(15 / 8) * abs(
        stress.state' * n20_phi_to_even * phi00.state / normalization_back
    )
    f_phi_phi_j_back = sqrt(3) * abs(
        current11.state' * n10_11 * phi11.state / normalization_back
    )
    f_phi_phi_t_back = sqrt(2) * abs(
        tensor11.state' * n00_11 * phi11.state / normalization_back
    )

    current_scale = (current11.energy - vacuum.energy) / 2
    all_labels = vcat(even, phi00_sector, weight11)
    row = (
        nm=nm,
        u0=u0,
        v0=v0,
        basis_even_dim=basis_even.dim,
        basis_phi00_dim=basis_phi00.dim,
        basis_weight11_dim=basis11.dim,
        h_nnz_even=even_stats[:h_nnz],
        h_nnz_phi00=phi00_stats[:h_nnz],
        h_nnz_weight11=weight11_stats[:h_nnz],
        l2_nnz_weight11=weight11_stats[:l2_nnz],
        c2_nnz_weight11=weight11_stats[:c2_nnz],
        delta_phi=(phi00.energy - vacuum.energy) / current_scale,
        delta_s=(singlet.energy - vacuum.energy) / current_scale,
        delta_t=(tensor11.energy - vacuum.energy) / current_scale,
        delta_j=(current11.energy - vacuum.energy) / current_scale,
        delta_stress=(stress.energy - vacuum.energy) / current_scale,
        f_phi_phi_s=f_phi_phi_s,
        f_phi_phi_j=f_phi_phi_j,
        f_phi_phi_t=f_phi_phi_t,
        f_phi_phi_stress=f_phi_phi_stress,
        f_phi_phi_s_back=f_phi_phi_s_back,
        f_phi_phi_j_back=f_phi_phi_j_back,
        f_phi_phi_t_back=f_phi_phi_t_back,
        f_phi_phi_stress_back=f_phi_phi_stress_back,
        density_normalization=abs(normalization),
        normalization_back=abs(normalization_back),
        normalization="paper_unit_2pt",
        conjugacy_error=maximum((
            abs(abs(normalization) - abs(normalization_back)),
            abs(f_phi_phi_s - f_phi_phi_s_back),
            abs(f_phi_phi_j - f_phi_phi_j_back),
            abs(f_phi_phi_t - f_phi_phi_t_back),
            abs(f_phi_phi_stress - f_phi_phi_stress_back),
        )),
        max_h_residual=maximum(row.h_residual for row in all_labels),
    )
    groups = [("zero_even", even), ("zero_phi", phi00_sector), ("weight_11", weight11)]
    return row, groups
end

function main(args=ARGS)
    opt = parse_cli(args)
    opt.num_th >= 1 || error("--num-th must be at least 1")
    FuzzifiED.NumThreads = opt.num_th
    println("SO(5) DQCP low-N OPE check")
    println("N_orb=$(opt.nm), U0=$(opt.u0), package V0=$(opt.v0), states=$(opt.nstates), threads=$(opt.num_th)")
    row, groups = measure_dqcp_ope(opt.nm, opt.u0, opt.v0; nstates=opt.nstates)
    write_single_row(opt.out, row)
    audit = endswith(lowercase(opt.out), ".csv") ? opt.out[1:end-4] * "_levels.csv" : opt.out * "_levels.csv"
    write_level_audit(audit, groups)
    @printf("Delta(phi,S,T,J,stress) = %.6f %.6f %.6f %.6f %.6f\n",
        row.delta_phi, row.delta_s, row.delta_t, row.delta_j, row.delta_stress)
    @printf("f(phi phi S,J,T,stress) = %.6f %.6f %.6f %.6f\n",
        row.f_phi_phi_s, row.f_phi_phi_j, row.f_phi_phi_t, row.f_phi_phi_stress)
    @printf("conjugacy error = %.3e; max H residual = %.3e\n",
        row.conjugacy_error, row.max_h_residual)
    println("wrote $(opt.out)")
    println("wrote $audit")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
