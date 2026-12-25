#!/usr/bin/env julia

# DQCP-specific conformal-generator and K^dagger K prototype.
#
# MODEL BOUNDARY (do not relax silently):
#   SO(5) DQCP: four fermion flavours, half filling Ne=2*N_orb,
#   Sp(2)~=Spin(5), density plus symplectic-pair Hamiltonian.
#
# This is not the six-flavour, filling-nu=1 O(5) vector model implemented in
# ../o5_run.  No fitted O(5)-vector-model coefficient or state is imported.

using FuzzifiED
using LinearAlgebra
using Printf
using Random

FuzzifiED.ElementType = Float64

const MODEL_ID = "so5_dqcp_sp4_half_filled"
const MODEL_FAMILY = "SO(5) DQCP"
const NF_DQCP = 4
const TUNED_V_OVER_U = Dict(
    5 => 0.86429,
    6 => 0.8617,
    7 => 0.8717,
    8 => 0.8904,
    9 => 0.9150,
    10 => 0.9437,
)

const TAUX = ComplexF64[0 1; 1 0]
const TAUY = ComplexF64[0 -im; im 0]
const TAUZ = ComplexF64[1 0; 0 -1]
const ID2 = Matrix{ComplexF64}(I, 2, 2)
const SO5_GAMMAS = (
    kron(ID2, TAUX),
    kron(ID2, TAUZ),
    kron(TAUX, TAUY),
    kron(TAUY, TAUY),
    kron(TAUZ, TAUY),
)

near(x, y; atol=8e-4) = abs(real(x) - y) < atol

# Keep rectangular FuzzifiED maps explicit.  In particular, do not form
# `bra' * operator * ket`: FuzzifiED implements the physical map as
# `operator * ket`, while an `Adjoint * Operator` product is not a supported
# contraction in all package versions.
operator_matrix_element(bra, operator, ket) = dot(bra, operator * ket)

function validate_eigenpair_buffer(tag, basis_dimension, count, energies, states)
    length(energies) == count || error(
        "Sector $tag returned $(length(energies)) eigenvalues; expected $count",
    )
    size(states, 1) == basis_dimension && size(states, 2) == count || error(
        "Sector $tag returned eigenvector array $(size(states)); expected $(basis_dimension)x$count",
    )
    all(isfinite, energies) || error("Sector $tag returned non-finite eigenvalues")
    all(isfinite, states) || error("Sector $tag returned non-finite eigenvector entries")
    nothing
end

function assert_selected_state_diagnostics(
    tag, max_h_residual, max_l2_residual, max_c2_residual, max_state_norm_error;
    eig_tol,
)
    h_residual_limit = max(100eig_tol, 1e-9)
    symmetry_residual_limit = max(1000eig_tol, 1e-7)
    normalization_limit = max(100eig_tol, 1e-9)
    max_h_residual <= h_residual_limit || error(
        "Sector $tag H residual $max_h_residual exceeds $h_residual_limit",
    )
    max_l2_residual <= symmetry_residual_limit || error(
        "Sector $tag L2 residual $max_l2_residual exceeds $symmetry_residual_limit",
    )
    max_c2_residual <= symmetry_residual_limit || error(
        "Sector $tag C2 residual $max_c2_residual exceeds $symmetry_residual_limit",
    )
    max_state_norm_error <= normalization_limit || error(
        "Sector $tag state-norm error $max_state_norm_error exceeds $normalization_limit",
    )
    return (h_residual_limit=h_residual_limit,
            symmetry_residual_limit=symmetry_residual_limit,
            normalization_limit=normalization_limit)
end

function parse_bool(name, raw)
    value = lowercase(strip(raw))
    value in ("1", "true", "yes") && return true
    value in ("0", "false", "no") && return false
    error("--$name must be true or false")
end

function parse_cli(args)
    opts = Dict(
        "nm" => "5",
        "u0" => "1.0",
        "v0" => "auto",
        "states" => "24",
        "target-states" => "36",
        "num-th" => "4",
        "eig-tol" => "1e-9",
        "ncv" => "0",
        "k2-threshold" => "0.25",
        "include-gradient" => "false",
        "max-fit-condition" => "1e5",
        "outdir" => joinpath(@__DIR__, "results", "nm5"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    nm = parse(Int, opts["nm"])
    nm >= 4 || error("--nm must be at least 4 for the DQCP generator test")
    v0 = if lowercase(opts["v0"]) == "auto"
        haskey(TUNED_V_OVER_U, nm) || error(
            "No tuned DQCP V/U is registered for N=$nm; pass --v0 explicitly",
        )
        -TUNED_V_OVER_U[nm]
    else
        parse(Float64, opts["v0"])
    end
    result = (
        nm=nm,
        u0=parse(Float64, opts["u0"]),
        v0=v0,
        nstates=parse(Int, opts["states"]),
        target_nstates=parse(Int, opts["target-states"]),
        num_th=parse(Int, opts["num-th"]),
        eig_tol=parse(Float64, opts["eig-tol"]),
        ncv=parse(Int, opts["ncv"]),
        k2_threshold=parse(Float64, opts["k2-threshold"]),
        include_gradient=parse_bool("include-gradient", opts["include-gradient"]),
        max_fit_condition=parse(Float64, opts["max-fit-condition"]),
        outdir=abspath(opts["outdir"]),
    )
    result.nstates >= 8 || error("--states must be at least 8")
    result.target_nstates >= result.nstates || error(
        "--target-states must be at least --states",
    )
    result.num_th >= 1 || error("--num-th must be positive")
    result.eig_tol > 0 || error("--eig-tol must be positive")
    result.ncv >= 0 || error("--ncv must be non-negative")
    result.k2_threshold >= 0 || error("--k2-threshold must be non-negative")
    result.max_fit_condition > 1 || error("--max-fit-condition must exceed one")
    return result
end

function dqcp_model_spec(nm, u0, v0)
    omega = [i - j == NF_DQCP / 2 ? 1.0 : 0.0 for i in 1:NF_DQCP, j in 1:NF_DQCP]
    return (
        model_id=MODEL_ID,
        model_family=MODEL_FAMILY,
        nm=Int(nm),
        nf=NF_DQCP,
        ne=2 * Int(nm),
        filling=2.0,
        symmetry="Sp(2)~=Spin(5); bosonic SO(5)=Sp(2)/Z2",
        hamiltonian="GetDenIntTerms + GetPairIntTerms",
        u0=Float64(u0),
        v0=Float64(v0),
        omega=omega,
    )
end

function assert_dqcp_model(spec)
    spec.model_id == MODEL_ID || error("Wrong model_id=$(spec.model_id)")
    spec.nf == 4 || error(
        "DQCP K projection requires four flavours; got nf=$(spec.nf). " *
        "The six-flavour O(5) vector model belongs in o5_run.",
    )
    spec.ne == 2 * spec.nm || error(
        "DQCP K projection requires half filling Ne=2*N_orb; got Ne=$(spec.ne)",
    )
    spec.filling == 2.0 || error("DQCP filling contract changed")
    size(spec.omega) == (4, 4) || error("DQCP symplectic form has the wrong size")
    count(value -> !iszero(value), spec.omega) == 2 || error(
        "Use the package-compatible triangular Sp(2) pairing matrix",
    )
    return true
end

function dqcp_qnd(nm)
    no = NF_DQCP * nm
    return [
        GetNeQNDiag(no),
        GetLz2QNDiag(nm, NF_DQCP),
        GetFlavQNDiag(nm, NF_DQCP, Dict(1 => 1, 3 => -1)),
        GetFlavQNDiag(nm, NF_DQCP, Dict(2 => 1, 4 => -1), 2),
    ]
end

function dqcp_qnf(nm)
    return [
        GetParityQNOffd(nm, NF_DQCP, [3, 4, 1, 2], Dict(1 => -1, 2 => -1)),
        GetFlavPermQNOffd(nm, NF_DQCP, [[1, 3]], Dict(1 => -1)),
        GetFlavPermQNOffd(nm, NF_DQCP, [[2, 4]], Dict(2 => -1)),
        GetFlavPermQNOffd(nm, NF_DQCP, [2, 1, 4, 3]),
        GetRotyQNOffd(nm, NF_DQCP),
    ]
end

function build_workspace(spec)
    assert_dqcp_model(spec)
    no = spec.nm * spec.nf
    qnd = dqcp_qnd(spec.nm)
    qnf00 = dqcp_qnf(spec.nm)
    qnf11 = qnf00[[1, 4, 5]]
    cfs00 = Confs(no, [spec.ne, 0, 0, 0], qnd)
    cfs11 = Confs(no, [spec.ne, 0, 1, 1], qnd)

    sectors = (
        singlet_source=(
            tag="q00_P+_W+++_Ry+", basis=Basis(cfs00, [1, 1, 1, 1, 1], qnf00),
        ),
        singlet_target=(
            tag="q00_P+_W+++_Ry-", basis=Basis(cfs00, [1, 1, 1, 1, -1], qnf00),
        ),
        phi_source=(
            tag="q11_P-_X-_Ry+", basis=Basis(cfs11, [-1, -1, 1], qnf11),
        ),
        phi_target=(
            tag="q11_P-_X-_Ry-", basis=Basis(cfs11, [-1, -1, -1], qnf11),
        ),
        tensor_source=(
            tag="q11_P+_X+_Ry+", basis=Basis(cfs11, [1, 1, 1], qnf11),
        ),
        tensor_target=(
            tag="q11_P+_X+_Ry-", basis=Basis(cfs11, [1, 1, -1], qnf11),
        ),
    )
    any(sector.basis.dim == 0 for sector in sectors) && error("A required DQCP sector is empty")

    h_terms = SimplifyTerms(
        GetDenIntTerms(spec.nm, spec.nf, [spec.u0]) +
        GetPairIntTerms(spec.nm, spec.nf, [spec.v0], spec.omega),
    )
    return (
        spec=spec,
        qnd=qnd,
        qnf00=qnf00,
        qnf11=qnf11,
        cfs00=cfs00,
        cfs11=cfs11,
        sectors=sectors,
        h_terms=h_terms,
        l2_terms=GetL2Terms(spec.nm, spec.nf),
        c2_terms=GetC2Terms(spec.nm, spec.nf, :Sp),
    )
end

function spin_from_l2(l2)
    value = max(real(l2), 0.0)
    candidate = round(Int, (-1 + sqrt(1 + 4value)) / 2)
    return near(value, candidate * (candidate + 1)) ? candidate : -1
end

function diagonalize_sector(
    sector, h_terms, l2_terms, c2_terms, nstates;
    eig_tol=1e-9, ncv=0, num_th=1,
)
    started = time_ns()
    count = min(nstates, sector.basis.dim - 2)
    count >= 4 || error("Sector $(sector.tag) is too small: dim=$(sector.basis.dim)")
    krylov = ncv == 0 ? min(max(2count, count + 12), sector.basis.dim) :
        min(ncv, sector.basis.dim)
    hmat = OpMat(Operator(sector.basis, h_terms); num_th=num_th, disp_std=false)
    energies, states = GetEigensystem(
        hmat, count; tol=eig_tol, ncv=krylov, num_th=num_th, disp_std=false,
    )
    validate_eigenpair_buffer(sector.tag, sector.basis.dim, count, energies, states)
    order = sortperm(real.(energies))
    energies = real.(energies[order])
    states = states[:, order]
    l2mat = OpMat(Operator(sector.basis, l2_terms); num_th=num_th, disp_std=false)
    c2mat = OpMat(Operator(sector.basis, c2_terms); num_th=num_th, disp_std=false)
    levels = NamedTuple[]
    max_h_residual = 0.0
    max_l2_residual = 0.0
    max_c2_residual = 0.0
    max_state_norm_error = 0.0
    for i in eachindex(energies)
        state = states[:, i]
        state_norm_error = abs(norm(state) - 1)
        max_state_norm_error = max(max_state_norm_error, state_norm_error)
        hstate = hmat * state
        l2state = l2mat * state
        c2state = c2mat * state
        l2 = real(state' * l2state)
        c2 = real(state' * c2state)
        h_residual = norm(hstate - energies[i] * state) /
            max(norm(hstate), abs(energies[i]), 1.0)
        max_h_residual = max(max_h_residual, h_residual)
        l2_residual = norm(l2state - l2 * state)
        c2_residual = norm(c2state - c2 * state)
        max_l2_residual = max(max_l2_residual, l2_residual)
        max_c2_residual = max(max_c2_residual, c2_residual)
        push!(levels, (
            index=i,
            energy=energies[i],
            state=state,
            ell=spin_from_l2(l2),
            l2=l2,
            c2=c2,
            h_residual=h_residual,
            l2_residual=l2_residual,
            c2_residual=c2_residual,
        ))
    end
    limits = assert_selected_state_diagnostics(
        sector.tag, max_h_residual, max_l2_residual, max_c2_residual,
        max_state_norm_error; eig_tol=eig_tol,
    )
    diagnostics = (
        tag=sector.tag,
        basis_dimension=sector.basis.dim,
        state_count=count,
        ncv=krylov,
        h_nnz=hmat.nel,
        l2_nnz=l2mat.nel,
        c2_nnz=c2mat.nel,
        max_h_residual=max_h_residual,
        max_l2_residual=max_l2_residual,
        max_c2_residual=max_c2_residual,
        max_state_norm_error=max_state_norm_error,
        h_residual_limit=limits.h_residual_limit,
        symmetry_residual_limit=limits.symmetry_residual_limit,
        normalization_limit=limits.normalization_limit,
        seconds=(time_ns() - started) / 1e9,
    )
    @printf(
        "  %-21s dim=%-7d states=%-3d max_H_res=%.3e time=%.2fs\n",
        sector.tag, sector.basis.dim, count, max_h_residual, diagnostics.seconds,
    )
    return levels, diagnostics
end

function pick(levels, ell, c2; index=1, label="state")
    candidates = filter(levels) do row
        row.ell == ell && near(row.c2, c2)
    end
    sort!(candidates; by=row -> row.energy)
    length(candidates) >= index || error(
        "Missing $label: ell=$ell C2=$c2 index=$index; found $(length(candidates))",
    )
    return candidates[index]
end

function pick_nearest_dimension(levels, ell, c2, e0, alpha, target; label="state")
    candidates = filter(levels) do row
        row.ell == ell && near(row.c2, c2)
    end
    isempty(candidates) && error("Missing $label: ell=$ell C2=$c2")
    distances = [abs(alpha * (row.energy - e0) - target) for row in candidates]
    chosen = candidates[argmin(distances)]
    return chosen, minimum(distances)
end

function dqcp_local_generator_candidates(spec; include_gradient=true)
    assert_dqcp_model(spec)
    FuzzifiED.ObsNormRadSq = spec.nm
    density = GetDensityObs(spec.nm, spec.nf)
    # FuzzifiED 1.3.0 initialises GetPairingObs with positive monopole charge.
    # Its default mom_incr=true electron modes carry the opposite charge and
    # trigger a SphereObs addition failure.  mom_incr=false is the internally
    # consistent branch; the integral-to-Hamiltonian check below verifies its
    # normalization and operator content before the l=1 component is accepted.
    pairing = GetPairingObs(
        spec.nm, spec.nf, spec.omega; mom_incr=false,
    )
    density_local = StoreComps(density' * density)
    pairing_local = StoreComps(pairing' * pairing)
    names = ["density_squared", "symplectic_pair_squared"]
    observables = Any[density_local, pairing_local]

    if include_gradient
        phi_obs = GetDensityObs.(spec.nm, spec.nf, collect(SO5_GAMMAS))
        lap_phi = Laplacian.(phi_obs)
        gradient_local = StoreComps(reduce(+, [
            (phi_obs[i]' * lap_phi[i] + lap_phi[i]' * phi_obs[i]) / 2
            for i in eachindex(phi_obs)
        ]))
        push!(names, "so5_vector_gradient")
        push!(observables, gradient_local)
    end

    components = [
        SimplifyTerms(GetComponent(observable, 1.0, 0.0))
        for observable in observables
    ]
    integrals = [SimplifyTerms(GetIntegral(observable)) for observable in observables]
    return (names=names, components=components, integrals=integrals)
end

function affine_operator_match(local_terms, reference_terms, basis; num_th=1, seed=20260901)
    local_mat = OpMat(Operator(basis, local_terms); num_th=num_th, disp_std=false)
    reference_mat = OpMat(Operator(basis, reference_terms); num_th=num_th, disp_std=false)
    rng = MersenneTwister(seed)
    nprobe = min(4, basis.dim)
    probes = [begin
        vector = randn(rng, basis.dim)
        vector /= norm(vector)
        vector
    end for _ in 1:nprobe]
    lhs = vcat((reference_mat * vector for vector in probes)...)
    local_images = vcat((local_mat * vector for vector in probes)...)
    identity_images = vcat(probes...)
    design = hcat(local_images, identity_images)
    coefficient = design \ lhs
    residual = norm(design * coefficient - lhs) / max(norm(lhs), eps())
    return (
        scale=real(coefficient[1]),
        shift=real(coefficient[2]),
        relative_residual=residual,
        local_nnz=local_mat.nel,
        reference_nnz=reference_mat.nel,
    )
end

function phase_fixed_real(values)
    pivot = argmax(abs.(values))
    abs(values[pivot]) > 1e-14 || error("All generator calibration matrix elements vanished")
    phased = values .* exp(-im * angle(values[pivot]))
    imaginary_fraction = norm(imag.(phased)) / max(norm(phased), eps())
    return real.(phased), imaginary_fraction
end

function fit_generator(
    candidate_terms, source_sector, target_sector, vacuum, singlet, dsinglet, delta_s,
)
    operators = [
        Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
        for terms in candidate_terms
    ]
    images = hcat((operator * vacuum.state for operator in operators)...)
    gram = Hermitian(real.(images' * images))
    calibration_complex = [
        operator_matrix_element(dsinglet.state, operator, singlet.state) for operator in operators
    ]
    calibration, imaginary_fraction = phase_fixed_real(calibration_complex)
    gram_decomposition = eigen(gram)
    gram_values = gram_decomposition.values
    gram_scale = maximum(abs.(gram_values))
    rtol = max(size(gram)...) * eps(Float64) * max(gram_scale, eps())
    target = sqrt(2delta_s)
    null_indices = findall(value -> abs(value) <= rtol, gram_values)
    null_basis = gram_decomposition.vectors[:, null_indices]
    null_calibration = isempty(null_indices) ? Float64[] : null_basis' * calibration
    if !isempty(null_calibration) && norm(null_calibration) > 1e-12 * max(norm(calibration), 1.0)
        # If the calibration has support in ker(A), satisfy it entirely in the
        # exact zero-vacuum-leakage subspace.  A Moore-Penrose inverse alone
        # would incorrectly discard this physically preferred solution.
        direction = null_basis * null_calibration
        denominator = dot(calibration, direction)
        fit_strategy = "calibrated_gram_nullspace"
    else
        gram_inverse = pinv(Matrix(gram); rtol=rtol / max(gram_scale, eps()))
        direction = gram_inverse * calibration
        denominator = dot(calibration, direction)
        fit_strategy = "minimum_leakage_pseudoinverse"
    end
    abs(denominator) > 1e-14 || error("Constrained vacuum-leakage fit is singular")
    coefficients = target * direction / denominator
    terms = SimplifyTerms(coefficients' * candidate_terms)
    leakage = real(coefficients' * gram * coefficients)
    calibration_residual = dot(calibration, coefficients) - target
    effective_rank = count(value -> abs(value) > rtol, gram_values)
    nonzero = filter(value -> abs(value) > rtol, gram_values)
    condition = isempty(nonzero) ? Inf : maximum(abs.(nonzero)) / minimum(abs.(nonzero))
    return terms, coefficients, (
        gram_eigenvalues=real.(gram_values),
        gram_rank=effective_rank,
        gram_nullity=length(candidate_terms) - effective_rank,
        gram_condition=condition,
        fit_strategy=fit_strategy,
        vacuum_leakage=leakage,
        calibration_residual=calibration_residual,
        calibration_imaginary_fraction=imaginary_fraction,
        accepted=effective_rank == length(candidate_terms) &&
            abs(calibration_residual) <= 1e-8 * max(target, 1.0) &&
            imaginary_fraction <= 1e-8,
    )
end

function normalize_generator(
    terms, source_sector, target_sector, singlet, dsinglet, delta_s,
)
    operator = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    matrix_element = operator_matrix_element(dsinglet.state, operator, singlet.state)
    abs(matrix_element) > 1e-14 || error("Generator normalization matrix element vanished")
    return SimplifyTerms((sqrt(2delta_s) / matrix_element) * terms)
end

function action_metrics(
    terms, source_sector, target_sector, primary, descendant, delta_primary,
)
    operator = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    image = operator * primary.state
    norm2 = max(real(image' * image), 0.0)
    amplitude = descendant.state' * image
    target = sqrt(2delta_primary)
    fidelity = norm2 > eps() ? clamp(abs2(amplitude) / norm2, 0.0, 1.0) : 0.0
    return (
        norm2=norm2,
        amplitude=abs(amplitude),
        amplitude_relative_error=abs(abs(amplitude) - target) / max(target, eps()),
        fidelity=fidelity,
        leakage=1 - fidelity,
    )
end

function vacuum_leakage(terms, source_sector, target_sector, vacuum)
    operator = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    image = operator * vacuum.state
    return max(real(image' * image), 0.0)
end

function conjugacy_error(
    terms, source_sector, target_sector, source_levels, target_levels; ncheck=6,
)
    forward = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    backward = Operator(target_sector.basis, source_sector.basis, terms; red_q=1)
    sources = source_levels[1:min(ncheck, length(source_levels))]
    targets = target_levels[1:min(ncheck, length(target_levels))]
    forward_images = [forward * source.state for source in sources]
    backward_images = [backward * target.state for target in targets]
    fmat = [dot(target.state, forward_images[j]) for target in targets, j in eachindex(sources)]
    bdag = [conj(dot(source.state, backward_images[i])) for i in eachindex(targets), source in sources]
    overlap = sum(conj.(bdag) .* fmat)
    phase = abs(overlap) > 1e-14 ? overlap / abs(overlap) : one(overlap)
    return norm(fmat - phase * bdag) / max(norm(fmat), norm(bdag), eps())
end

function k2_closure_levels(source_levels, target_levels, c2)
    vectors = sort(
        filter(row -> row.ell == 1 && near(row.c2, c2), target_levels);
        by=row -> row.energy,
    )
    isempty(vectors) && error("K2 closure has no eligible spin-one C2=$c2 target states")
    # The closure ceiling is a property of the target space that can actually
    # receive K|scalar>.  A higher wrong-spin/wrong-irrep level must never
    # admit an otherwise unclosed scalar into K†K.
    target_ceiling = maximum(row.energy for row in vectors)
    scalars_all = sort(
        filter(row -> row.ell == 0 && near(row.c2, c2), source_levels);
        by=row -> row.energy,
    )
    scalars = filter(row -> row.energy < target_ceiling - 1e-8, scalars_all)
    return (vectors=vectors, scalars_all=scalars_all, scalars=scalars,
            target_ceiling=target_ceiling)
end

function prepare_k2_analysis(
    terms, source_sector, target_sector, source_levels, target_levels, c2,
    primary_count; channel="",
)
    closure = k2_closure_levels(source_levels, target_levels, c2)
    target_ceiling = closure.target_ceiling
    scalars_all = closure.scalars_all
    scalars = closure.scalars
    vectors = closure.vectors
    length(scalars) >= primary_count || error(
        "$channel: need $primary_count scalar states, found $(length(scalars))",
    )
    operator = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    lambda = Matrix{ComplexF64}(undef, length(vectors), length(scalars))
    for j in eachindex(scalars)
        image = operator * scalars[j].state
        for i in eachindex(vectors)
            element = dot(vectors[i].state, image)
            lambda[i, j] = vectors[i].energy < scalars[j].energy - 1e-10 ? element : 0
        end
    end
    k2 = Hermitian(3lambda' * lambda)
    decomposition = eigen(k2)
    order = sortperm(real.(decomposition.values))
    values = real.(decomposition.values[order])
    vectors_k = decomposition.vectors[:, order]
    return (
        target_ceiling=target_ceiling,
        scalars_all=scalars_all,
        scalars=scalars,
        vectors=vectors,
        k2=k2,
        values=values,
        vectors_k=vectors_k,
    )
end

function k2_analysis(
    terms, source_sector, target_sector, source_levels, target_levels, c2,
    primary_count; threshold=0.25, channel="", prepared=nothing,
)
    kernel = isnothing(prepared) ? prepare_k2_analysis(
        terms, source_sector, target_sector, source_levels, target_levels, c2,
        primary_count; channel=channel,
    ) : prepared
    target_ceiling = kernel.target_ceiling
    scalars_all = kernel.scalars_all
    scalars = kernel.scalars
    vectors = kernel.vectors
    k2 = kernel.k2
    values = kernel.values
    vectors_k = kernel.vectors_k
    length(scalars) >= primary_count || error(
        "$channel: need $primary_count scalar states, found $(length(scalars))",
    )
    threshold_count = count(value -> value <= threshold, values)
    keep_count = min(max(threshold_count, primary_count), length(scalars))
    q = vectors_k[:, 1:keep_count]
    hdiag = Diagonal([row.energy for row in scalars])
    heff = Hermitian(q' * hdiag * q)
    hdecomp = eigen(heff)
    horder = sortperm(real.(hdecomp.values))
    projected_coefficients = q * hdecomp.vectors[:, horder]
    projected = [begin
        coeff = projected_coefficients[:, i]
        energy = real(hdecomp.values[horder[i]])
        energy2 = real(coeff' * hdiag * hdiag * coeff)
        (
            index=i,
            energy=energy,
            energy_variance=max(energy2 - energy^2, 0.0),
            k2=real(coeff' * k2 * coeff),
            dominant_raw_index=argmax(abs2.(coeff)),
            dominant_raw_weight=maximum(abs2.(coeff)),
            coefficients=coeff,
        )
    end for i in 1:keep_count]
    rows = NamedTuple[]
    for i in eachindex(values)
        coeff = vectors_k[:, i]
        energy = real(coeff' * hdiag * coeff)
        energy2 = real(coeff' * hdiag * hdiag * coeff)
        push!(rows, (
            model_id=MODEL_ID,
            channel=channel,
            c2=c2,
            mode_index=i,
            k2=values[i],
            energy=energy,
            energy_variance=max(energy2 - energy^2, 0.0),
            dominant_raw_index=argmax(abs2.(coeff)),
            dominant_raw_weight=maximum(abs2.(coeff)),
            raw_mixing=join(abs2.(coeff), ';'),
            below_threshold=values[i] <= threshold,
        ))
    end
    return (
        rows=rows,
        projected=projected,
        scalar_levels=scalars,
        k2_matrix=Matrix(k2),
        retained_projector=q * q',
        scalar_count=length(scalars),
        scalar_count_unfiltered=length(scalars_all),
        vector_count=length(vectors),
        threshold_count=threshold_count,
        keep_count=keep_count,
        accepted=threshold_count >= primary_count,
        kept_max=values[keep_count],
        discarded_min=keep_count < length(values) ? values[keep_count + 1] : Inf,
        target_ceiling=target_ceiling,
        closure_margin=target_ceiling - maximum(row.energy for row in scalars),
    )
end

function write_rows(path, rows)
    isempty(rows) && error("Cannot write an empty table to $path")
    mkpath(dirname(path))
    columns = propertynames(first(rows))
    temporary = path * @sprintf(".tmp.%d", getpid())
    open(temporary, "w") do io
        println(io, join(columns, ','))
        for row in rows
            println(io, join((getproperty(row, column) for column in columns), ','))
        end
    end
    mv(temporary, path; force=true)
end

function run(opt; return_context=false)
    started = time_ns()
    FuzzifiED.NumThreads = opt.num_th
    spec = dqcp_model_spec(opt.nm, opt.u0, opt.v0)
    assert_dqcp_model(spec)
    println("DQCP-specific K projection")
    println("model_id=$(spec.model_id)")
    println(
        "N_orb=$(spec.nm), N_f=$(spec.nf), N_e=$(spec.ne), filling=$(spec.filling), " *
        "U0=$(spec.u0), package_V0=$(spec.v0)",
    )
    println("building six DQCP symmetry sectors ...")
    workspace = build_workspace(spec)
    sectors = workspace.sectors

    source_count = opt.nstates
    target_count = opt.target_nstates
    singlet_source, diag_ss = diagonalize_sector(
        sectors.singlet_source, workspace.h_terms, workspace.l2_terms,
        workspace.c2_terms, source_count;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    singlet_target, diag_st = diagonalize_sector(
        sectors.singlet_target, workspace.h_terms, workspace.l2_terms,
        workspace.c2_terms, target_count;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    phi_source, diag_ps = diagonalize_sector(
        sectors.phi_source, workspace.h_terms, workspace.l2_terms,
        workspace.c2_terms, source_count;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    phi_target, diag_pt = diagonalize_sector(
        sectors.phi_target, workspace.h_terms, workspace.l2_terms,
        workspace.c2_terms, target_count;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    tensor_source, diag_ts = diagonalize_sector(
        sectors.tensor_source, workspace.h_terms, workspace.l2_terms,
        workspace.c2_terms, source_count;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    tensor_target, diag_tt = diagonalize_sector(
        sectors.tensor_target, workspace.h_terms, workspace.l2_terms,
        workspace.c2_terms, target_count;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    diagnostics = (diag_ss, diag_st, diag_ps, diag_pt, diag_ts, diag_tt)

    vacuum = pick(singlet_source, 0, 0; index=1, label="vacuum")
    singlet = pick(singlet_source, 0, 0; index=2, label="S")
    stress = pick(singlet_source, 2, 0; index=1, label="stress")
    phi = pick(phi_source, 0, 2; index=1, label="phi")
    dphi = pick(phi_target, 1, 2; index=1, label="partial phi")
    tensor = pick(tensor_source, 0, 5; index=1, label="T")
    dtensor = pick(tensor_target, 1, 5; index=1, label="partial T")
    current = pick(tensor_target, 1, 3; index=1, label="current")

    alpha = 2 / (current.energy - vacuum.energy)
    delta_s = alpha * (singlet.energy - vacuum.energy)
    delta_phi = alpha * (phi.energy - vacuum.energy)
    delta_tensor = alpha * (tensor.energy - vacuum.energy)
    delta_stress = alpha * (stress.energy - vacuum.energy)
    dsinglet, dsinglet_mismatch = pick_nearest_dimension(
        singlet_target, 1, 0, vacuum.energy, alpha, delta_s + 1;
        label="partial S",
    )

    println("building DQCP local density candidates ...")
    candidates = dqcp_local_generator_candidates(
        spec; include_gradient=opt.include_gradient,
    )
    den_reference = GetDenIntTerms(spec.nm, spec.nf, [1.0])
    pair_reference = GetPairIntTerms(spec.nm, spec.nf, [1.0], spec.omega)
    den_match = affine_operator_match(
        candidates.integrals[1], den_reference, sectors.singlet_source.basis;
        num_th=opt.num_th, seed=20260901,
    )
    pair_match = affine_operator_match(
        candidates.integrals[2], pair_reference, sectors.singlet_source.basis;
        num_th=opt.num_th, seed=20260902,
    )
    max_local_match_residual = max(
        den_match.relative_residual, pair_match.relative_residual,
    )
    max_local_match_residual <= 1e-8 || error(
        "Local DQCP energy-density matching failed: residual=$max_local_match_residual",
    )
    raw_terms = SimplifyTerms(
        spec.u0 * den_match.scale * candidates.components[1] +
        spec.v0 * pair_match.scale * candidates.components[2],
    )
    raw_terms = normalize_generator(
        raw_terms, sectors.singlet_source, sectors.singlet_target,
        singlet, dsinglet, delta_s,
    )
    improved_terms, coefficients, fit = fit_generator(
        candidates.components, sectors.singlet_source, sectors.singlet_target,
        vacuum, singlet, dsinglet, delta_s,
    )

    raw_s = action_metrics(
        raw_terms, sectors.singlet_source, sectors.singlet_target,
        singlet, dsinglet, delta_s,
    )
    improved_s = action_metrics(
        improved_terms, sectors.singlet_source, sectors.singlet_target,
        singlet, dsinglet, delta_s,
    )
    raw_phi = action_metrics(
        raw_terms, sectors.phi_source, sectors.phi_target,
        phi, dphi, delta_phi,
    )
    improved_phi = action_metrics(
        improved_terms, sectors.phi_source, sectors.phi_target,
        phi, dphi, delta_phi,
    )
    raw_tensor = action_metrics(
        raw_terms, sectors.tensor_source, sectors.tensor_target,
        tensor, dtensor, delta_tensor,
    )
    improved_tensor = action_metrics(
        improved_terms, sectors.tensor_source, sectors.tensor_target,
        tensor, dtensor, delta_tensor,
    )

    raw_vacuum_leakage = vacuum_leakage(
        raw_terms, sectors.singlet_source, sectors.singlet_target, vacuum,
    )
    improved_vacuum_leakage = vacuum_leakage(
        improved_terms, sectors.singlet_source, sectors.singlet_target, vacuum,
    )
    holdout_gate = improved_phi.fidelity >= 0.9 && improved_tensor.fidelity >= 0.9
    nonregression_gate = improved_vacuum_leakage <= raw_vacuum_leakage * (1 + 1e-8)
    condition_gate = fit.gram_condition <= opt.max_fit_condition
    use_fitted_generator = fit.accepted && holdout_gate && nonregression_gate && condition_gate
    selected_terms = use_fitted_generator ? improved_terms : raw_terms
    selected_generator = use_fitted_generator ? "fitted_dqcp_generator" : "raw_dqcp_energy_density"
    status = use_fitted_generator ?
        "dqcp_generator_fit_passed_pending_ope" :
        "raw_dqcp_generator_retained_fit_rejected"

    k_singlet = k2_analysis(
        selected_terms, sectors.singlet_source, sectors.singlet_target,
        singlet_source, singlet_target, 0.0, 2;
        threshold=opt.k2_threshold, channel="singlet_1",
    )
    k_phi = k2_analysis(
        selected_terms, sectors.phi_source, sectors.phi_target,
        phi_source, phi_target, 2.0, 1;
        threshold=opt.k2_threshold, channel="vector_5",
    )
    k_tensor = k2_analysis(
        selected_terms, sectors.tensor_source, sectors.tensor_target,
        tensor_source, tensor_target, 5.0, 1;
        threshold=opt.k2_threshold, channel="tensor_14",
    )

    raw_conjugacy = conjugacy_error(
        raw_terms, sectors.singlet_source, sectors.singlet_target,
        singlet_source, singlet_target,
    )
    improved_conjugacy = conjugacy_error(
        improved_terms, sectors.singlet_source, sectors.singlet_target,
        singlet_source, singlet_target,
    )
    summary = (
        model_id=spec.model_id,
        model_family=spec.model_family,
        nm=spec.nm,
        nf=spec.nf,
        ne=spec.ne,
        filling=spec.filling,
        u0=spec.u0,
        v0=spec.v0,
        generator_candidate_count=length(candidates.names),
        generator_candidates=join(candidates.names, ';'),
        include_gradient=opt.include_gradient,
        density_integral_scale=den_match.scale,
        density_integral_shift=den_match.shift,
        density_integral_residual=den_match.relative_residual,
        pair_integral_scale=pair_match.scale,
        pair_integral_shift=pair_match.shift,
        pair_integral_residual=pair_match.relative_residual,
        alpha_current=alpha,
        delta_phi=delta_phi,
        delta_s=delta_s,
        delta_t=delta_tensor,
        delta_current=2.0,
        delta_stress=delta_stress,
        dsinglet_dimension_mismatch=dsinglet_mismatch,
        generator_coefficients=join(coefficients, ';'),
        generator_fit_rank=fit.gram_rank,
        generator_fit_nullity=fit.gram_nullity,
        generator_fit_condition=fit.gram_condition,
        generator_fit_strategy=fit.fit_strategy,
        generator_fit_accepted=fit.accepted,
        generator_holdout_gate=holdout_gate,
        generator_nonregression_gate=nonregression_gate,
        generator_condition_gate=condition_gate,
        max_fit_condition=opt.max_fit_condition,
        selected_generator=selected_generator,
        generator_fit_calibration_residual=fit.calibration_residual,
        generator_fit_imaginary_fraction=fit.calibration_imaginary_fraction,
        vacuum_leakage_raw=raw_vacuum_leakage,
        vacuum_leakage_improved=improved_vacuum_leakage,
        vacuum_leakage_selected=use_fitted_generator ?
            improved_vacuum_leakage : raw_vacuum_leakage,
        fidelity_s_raw=raw_s.fidelity,
        fidelity_s_improved=improved_s.fidelity,
        fidelity_phi_raw=raw_phi.fidelity,
        fidelity_phi_improved=improved_phi.fidelity,
        fidelity_t_raw=raw_tensor.fidelity,
        fidelity_t_improved=improved_tensor.fidelity,
        amplitude_error_phi_raw=raw_phi.amplitude_relative_error,
        amplitude_error_phi_improved=improved_phi.amplitude_relative_error,
        amplitude_error_t_raw=raw_tensor.amplitude_relative_error,
        amplitude_error_t_improved=improved_tensor.amplitude_relative_error,
        conjugacy_error_raw=raw_conjugacy,
        conjugacy_error_improved=improved_conjugacy,
        k2_threshold=opt.k2_threshold,
        k2_singlet_scalar_count=k_singlet.scalar_count,
        k2_singlet_vector_count=k_singlet.vector_count,
        k2_singlet_threshold_count=k_singlet.threshold_count,
        k2_singlet_accepted=k_singlet.accepted,
        k2_singlet_kept_max=k_singlet.kept_max,
        k2_singlet_discarded_min=k_singlet.discarded_min,
        k2_vector_threshold_count=k_phi.threshold_count,
        k2_vector_accepted=k_phi.accepted,
        k2_tensor_threshold_count=k_tensor.threshold_count,
        k2_tensor_accepted=k_tensor.accepted,
        closure_margin_singlet=k_singlet.closure_margin,
        closure_margin_vector=k_phi.closure_margin,
        closure_margin_tensor=k_tensor.closure_margin,
        max_h_residual=maximum(diag.max_h_residual for diag in diagnostics),
        max_l2_residual=maximum(diag.max_l2_residual for diag in diagnostics),
        max_c2_residual=maximum(diag.max_c2_residual for diag in diagnostics),
        max_state_norm_error=maximum(diag.max_state_norm_error for diag in diagnostics),
        compute_seconds=(time_ns() - started) / 1e9,
        status=status,
    )
    mkpath(opt.outdir)
    write_rows(joinpath(opt.outdir, "summary.csv"), [summary])
    write_rows(
        joinpath(opt.outdir, "k2_spectrum.csv"),
        vcat(k_singlet.rows, k_phi.rows, k_tensor.rows),
    )
    coefficient_rows = [(
        model_id=spec.model_id,
        candidate_index=i,
        candidate_name=candidates.names[i],
        fitted_coefficient=coefficients[i],
    ) for i in eachindex(coefficients)]
    write_rows(joinpath(opt.outdir, "generator_coefficients.csv"), coefficient_rows)
    sector_rows = [(
        model_id=spec.model_id,
        sector=diag.tag,
        basis_dimension=diag.basis_dimension,
        state_count=diag.state_count,
        ncv=diag.ncv,
        h_nnz=diag.h_nnz,
        l2_nnz=diag.l2_nnz,
        c2_nnz=diag.c2_nnz,
        max_h_residual=diag.max_h_residual,
        max_l2_residual=diag.max_l2_residual,
        max_c2_residual=diag.max_c2_residual,
        max_state_norm_error=diag.max_state_norm_error,
        h_residual_limit=diag.h_residual_limit,
        symmetry_residual_limit=diag.symmetry_residual_limit,
        normalization_limit=diag.normalization_limit,
        seconds=diag.seconds,
    ) for diag in diagnostics]
    write_rows(joinpath(opt.outdir, "sector_diagnostics.csv"), sector_rows)

    @printf(
        "Delta(phi,S,T,stress) = %.6f %.6f %.6f %.6f\n",
        delta_phi, delta_s, delta_tensor, delta_stress,
    )
    @printf(
        "vacuum leakage raw/improved = %.6e / %.6e\n",
        summary.vacuum_leakage_raw, summary.vacuum_leakage_improved,
    )
    @printf(
        "holdout fidelity phi raw/improved = %.6f / %.6f\n",
        raw_phi.fidelity, improved_phi.fidelity,
    )
    @printf(
        "holdout fidelity T raw/improved = %.6f / %.6f\n",
        raw_tensor.fidelity, improved_tensor.fidelity,
    )
    @printf(
        "K2 threshold counts singlet/vector/tensor = %d / %d / %d\n",
        k_singlet.threshold_count, k_phi.threshold_count, k_tensor.threshold_count,
    )
    println("selected generator = $selected_generator; status=$status")
    summary_path = joinpath(opt.outdir, "summary.csv")
    println("wrote $summary_path")
    if return_context
        return (
            summary=summary,
            workspace=workspace,
            levels=(
                singlet_source=singlet_source,
                singlet_target=singlet_target,
                phi_source=phi_source,
                phi_target=phi_target,
                tensor_source=tensor_source,
                tensor_target=tensor_target,
            ),
            anchors=(
                vacuum=vacuum,
                singlet=singlet,
                stress=stress,
                phi=phi,
                current=current,
                tensor=tensor,
            ),
            projections=(
                singlet=k_singlet,
                phi=k_phi,
                tensor=k_tensor,
            ),
            selected_terms=selected_terms,
            selected_generator=selected_generator,
            use_fitted_generator=use_fitted_generator,
            diagnostics=diagnostics,
        )
    end
    return summary
end

function main(args=ARGS)
    opt = parse_cli(args)
    run(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
