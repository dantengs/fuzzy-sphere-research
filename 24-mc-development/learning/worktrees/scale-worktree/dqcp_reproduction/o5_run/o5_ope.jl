#!/usr/bin/env julia

# Finite-size OPE matrix elements for the independently implemented O(5)
# fuzzy-sphere model.  The ratios follow the radial-quantization prescription
# used by FuzzifiED's Ising OPE example, generalized to O(5) highest weights.

include(joinpath(@__DIR__, "o5_vector_scan.jl"))

function find_sector(workspace, q1, q2, parity, ry)
    matches = filter(workspace.sectors) do sector
        sector.q1 == q1 && sector.q2 == q2 &&
        sector.parity == parity && sector.ry == ry
    end
    length(matches) == 1 || error("Expected one sector for ($q1,$q2,$parity,$ry)")
    return only(matches)
end

function diagonalize_sector(sector, h_terms; nstates=18)
    count = min(nstates, sector.basis.dim - 2)
    count >= 2 || error("Sector is too small")
    hmat = OpMat(Operator(sector.basis, h_terms); disp_std=false)
    energies, states = safe_get_eigensystem(hmat, count; disp_std=false)
    labels = [begin
        state = states[:, i]
        l2 = real(state' * sector.l2mat * state)
        c2 = real(state' * sector.c2mat * state)
        (energy=real(energies[i]), ell=spin_from_l2(l2), c2=c2, state=state)
    end for i in eachindex(energies)]
    return labels
end

function pick(labels, ell, c2; index=1)
    selected = filter(labels) do row
        row.ell == ell && near(row.c2, c2; atol=8e-4)
    end
    length(selected) >= index || error("Missing state ell=$ell C2=$c2 index=$index")
    return selected[index]
end

function raising_vector_terms(nm)
    nf = 6
    # In the charge basis V_+=(V_1+iV_2)/sqrt(2) raises q1 by one.
    # The matrix is real but non-Hermitian; source/target charge sectors make
    # the radial-quantization matrix elements well defined.
    mat_vplus = zeros(nf, nf)
    mat_vplus[1, nf] = 1.0
    mat_vplus[nf, 2] = 1.0
    obs_v1 = GetDensityObs(nm, nf, mat_vplus)
    return SimplifyTerms(GetComponent(obs_v1, 0.0, 0.0))
end

function lowering_vector_terms(nm)
    nf = 6
    mat_vminus = zeros(nf, nf)
    mat_vminus[2, nf] = 1.0
    mat_vminus[nf, 1] = 1.0
    return SimplifyTerms(GetComponent(GetDensityObs(nm, nf, mat_vminus), 0.0, 0.0))
end

function measure_ope(nm, u1, h1; nstates=18)
    workspace = build_workspace(nm; sector_mode=:highest)
    h_terms = SimplifyTerms(
        workspace.density_terms - u1 * workspace.gradient_terms + h1 * workspace.field_terms
    )
    sec_00 = find_sector(workspace, 0, 0, 0, 1)
    sec_10 = find_sector(workspace, 1, 0, 1, 1)
    sec_20 = find_sector(workspace, 2, 0, 0, 1)
    lev_00 = diagonalize_sector(sec_00, h_terms; nstates)
    lev_10 = diagonalize_sector(sec_10, h_terms; nstates)
    lev_20 = diagonalize_sector(sec_20, h_terms; nstates)

    vacuum = pick(lev_00, 0, 0; index=1)
    singlet = pick(lev_00, 0, 0; index=2)
    phi = pick(lev_10, 0, 2; index=1)
    tensor2 = pick(lev_20, 0, 5; index=1)

    vector_terms = raising_vector_terms(nm)
    lower_terms = lowering_vector_terms(nm)
    op_00_to_10 = Operator(sec_00.basis, sec_10.basis, vector_terms; red_q=1)
    op_10_to_20 = Operator(sec_10.basis, sec_20.basis, vector_terms; red_q=1)
    op_10_to_00 = Operator(sec_10.basis, sec_00.basis, lower_terms; red_q=1)
    op_20_to_10 = Operator(sec_20.basis, sec_10.basis, lower_terms; red_q=1)
    normalization = phi.state' * op_00_to_10 * vacuum.state
    lambda_s = abs(phi.state' * op_00_to_10 * singlet.state / normalization)
    lambda_t2_projector = abs(tensor2.state' * op_10_to_20 * phi.state / normalization)
    lambda_t2_bootstrap = lambda_t2_projector / sqrt(2)
    normalization_back = vacuum.state' * op_10_to_00 * phi.state
    lambda_s_back = abs(singlet.state' * op_10_to_00 * phi.state / normalization_back)
    lambda_t2_back = abs(phi.state' * op_20_to_10 * tensor2.state / normalization_back)
    conjugacy_error = max(
        abs(lambda_s - lambda_s_back),
        abs(lambda_t2_projector - lambda_t2_back),
        abs(abs(normalization) - abs(normalization_back)),
    )
    return (
        nm=nm, u1=u1, h1=h1,
        lambda_phi_phi_s=lambda_s,
        lambda_phi_phi_t2_projector=lambda_t2_projector,
        lambda_phi_phi_t2_bootstrap=lambda_t2_bootstrap,
        normalization=abs(normalization),
        conjugacy_error=conjugacy_error,
    )
end

function main(args=ARGS)
    nms = isempty(args) ? [4, 5, 6, 7] : parse.(Int, args)
    u1, h1 = 0.197, -0.0985
    rows = NamedTuple[]
    for nm in nms
        @printf("OPE N_orb=%d ... ", nm)
        row = measure_ope(nm, u1, h1)
        push!(rows, row)
        @printf("λ_phi_phi_S=%.8f  λ_phi_phi_T2(bootstrap)=%.8f\n",
            row.lambda_phi_phi_s, row.lambda_phi_phi_t2_bootstrap)
    end
    outpath = joinpath(@__DIR__, "results_extended", "ope_fixed.csv")
    mkpath(dirname(outpath))
    open(outpath, "w") do io
        println(io, "nm,u1,h1,lambda_phi_phi_s,lambda_phi_phi_t2_projector,lambda_phi_phi_t2_bootstrap,normalization,conjugacy_error")
        for row in rows
            println(io, join(row, ','))
        end
    end
    println("OPE data: $outpath")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
