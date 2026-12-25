#!/usr/bin/env julia

"""Run one immutable external-OPE cache shard through a site-specific adapter.

The adapter is deliberately explicit because a serialized FuzzifiED payload is
not a stable public API.  It must return a NamedTuple with the keys documented
below.  This separation prevents a plausible-looking but wrong basis rebuild
from silently producing three-point data.
"""

include(joinpath(@__DIR__, "external_ope_cache_core.jl"))
using .ExternalOPECacheCore
using TOML
using Printf
using SHA
using LinearAlgebra

const REQUIRED_ADAPTER_KEYS = Set((:contract, :vacuum, :singlet, :stress, :vector, :tensor_legs,
    :candidate_response, :singlet_candidate_apply_for_leg, :singlet_candidate_vacuum_expectation_for_leg,
    :candidate_l0_applies, :candidate_l2_applies, :hamiltonian_candidate_coefficients,
    :tensor_probe_applies, :lambda_vvt, :stt_permutation_values,
    :forbidden_values, :checks, :projection_contract_sha256, :provenance_json))

function usage()
    error("usage: external_ope_cache_worker.jl --adapter PATH --task-manifest PATH --staging-root NEW_DIRECTORY --output-root FINAL_DIRECTORY")
end

function parse_cli(args)
    length(args) == 8 || usage()
    pairs = Dict(args[index] => args[index + 1] for index in 1:2:length(args))
    all(key -> haskey(pairs, key), ("--adapter", "--task-manifest", "--staging-root", "--output-root")) || usage()
    return pairs
end

function required_bool(checks, key)
    haskey(checks, key) || error("adapter omitted mandatory gate $key")
    checks[key] === true || error("mandatory gate failed: $key")
end

function require_nearly_real(value, label; tolerance=1e-8)
    abs(imag(value)) / max(abs(value), eps(Float64)) <= tolerance || error("$label has unresolved imaginary part")
    return real(value)
end

function require_stt_permutations(values)
    length(values) >= 2 || error("two independent STT permutations are required")
    parsed = Float64[]
    for (index, value) in enumerate(values)
        push!(parsed, require_nearly_real(value, "STT permutation $index"))
    end
    maximum(abs.(parsed .- parsed[1])) <= 1e-8 || error("STT permutation component gate failed")
    return parsed
end

function require_forbidden_controls(values)
    required = Set(("lambda_VVV", "lambda_VSS", "lambda_VST", "lambda_VTT", "lambda_SST"))
    ids = Set(String(row.id) for row in values)
    ids == required || error("forbidden-control set mismatch")
    for row in values
        normalized_forbidden_ok(row.value, row.normalized_solver_residual) ||
            error("forbidden control failed: $(row.id)")
    end
    return true
end

function csv_escape(value)
    field = string(value)
    return occursin(r"[\",\n]", field) ? "\"" * replace(field, "\"" => "\"\"") * "\"" : field
end

function csv_line(values)
    return join(csv_escape.(values), ",") * "\n"
end
function require_manifest_contract(manifest, contract, projection_contract_sha256)
    declared = manifest["cache_files"]
    length(declared) == length(contract.cache_paths) || error("manifest/cache-contract count mismatch")
    for index in eachindex(declared)
        String(declared[index]["path"]) == contract.cache_paths[index] || error("manifest/cache path mismatch at $index")
        lowercase(String(declared[index]["sha256"])) == lowercase(contract.cache_sha256[index]) || error("manifest/cache SHA mismatch at $index")
        lowercase(String(declared[index]["basis_sha256"])) == lowercase(contract.basis_hashes[index]) || error("manifest/basis SHA mismatch at $index")
    end
    lowercase(String(manifest["operator_contract_sha256"])) == lowercase(contract.source_hash) || error("manifest/operator source mismatch")
    lowercase(String(manifest["projection_contract_sha256"])) == lowercase(String(projection_contract_sha256)) || error("manifest/projection contract mismatch")
    return true
end

function replay_candidate_response(adapter)
    length(adapter.candidate_l0_applies) == 2 == length(adapter.candidate_l2_applies) || error("candidate action count mismatch")
    length(adapter.hamiltonian_candidate_coefficients) == 2 || error("Hamiltonian candidate count mismatch")
    l0_images = [apply(adapter.vacuum.state) for apply in adapter.candidate_l0_applies]
    l2_images = [apply(adapter.vacuum.state) for apply in adapter.candidate_l2_applies]
    all(length(x) == length(adapter.vacuum.state) for x in l0_images) || error("candidate L0 endpoint mismatch")
    all(length(x) == length(adapter.stress.state) for x in l2_images) || error("candidate L2 endpoint mismatch")
    stress = ComplexF64[dot(adapter.stress.state, x) for x in l2_images]
    singlet = ComplexF64[dot(adapter.singlet.state, x) for x in l0_images]
    action_norms = Float64[hypot(norm(l0_images[i]), norm(l2_images[i])) for i in 1:2]
    hstress = sum(adapter.hamiltonian_candidate_coefficients[i] * stress[i] for i in 1:2)
    raw = CandidateResponse(copy(adapter.candidate_response.candidate_names), stress, singlet, action_norms, hstress, 0.0)
    base = isolate_primary_singlet(raw)
    scale = [0.7, 1.3]
    scaled = CandidateResponse(copy(raw.candidate_names), raw.stress_amplitudes .* scale,
        raw.singlet_amplitudes .* scale, raw.action_norms .* abs.(scale), raw.hamiltonian_stress_amplitude, 0.0)
    scaled_iso = isolate_primary_singlet(scaled)
    base_image = sum((base.coefficients[i] .* l0_images[i] for i in 1:2); init=zeros(ComplexF64, length(adapter.vacuum.state)))
    replay_image = sum((scaled_iso.coefficients[i] * scale[i] .* l0_images[i] for i in 1:2); init=zeros(ComplexF64, length(adapter.vacuum.state)))
    replay_error = norm(base_image-replay_image) / max(norm(base_image), eps(Float64))
    response = CandidateResponse(raw.candidate_names, stress, singlet, action_norms, hstress, replay_error)
    reference = adapter.candidate_response
    reference.candidate_names == response.candidate_names || error("adapter candidate-name audit mismatch")
    maximum(abs.(reference.stress_amplitudes-response.stress_amplitudes)) <= 1e-12 || error("adapter stress-response audit mismatch")
    maximum(abs.(reference.singlet_amplitudes-response.singlet_amplitudes)) <= 1e-12 || error("adapter singlet-response audit mismatch")
    maximum(abs.(reference.action_norms-response.action_norms)) <= 1e-12 || error("adapter action-norm audit mismatch")
    abs(reference.hamiltonian_stress_amplitude-response.hamiltonian_stress_amplitude) <= 1e-12 || error("adapter Hamiltonian-response audit mismatch")
    abs(reference.rescaling_replay_error-response.rescaling_replay_error) <= 1e-12 || error("adapter rescaling audit mismatch")
    return response
end

function common_phase_leakage(response)
    leak(values) = begin
        pivot = findfirst(x -> abs(x)>1e-14, values); pivot === nothing && error("candidate phase pivot vanished")
        aligned = (conj(values[pivot])/abs(values[pivot])) .* values
        norm(imag.(aligned)) / max(norm(aligned), eps(Float64))
    end
    return max(leak(response.stress_amplitudes), leak(response.singlet_amplitudes))
end

function main(args=ARGS)
    cli = parse_cli(args)
    isfile(cli["--adapter"]) || error("adapter file missing")
    isfile(cli["--task-manifest"]) || error("task manifest missing")
    manifest = TOML.parsefile(cli["--task-manifest"])
    manifest["__manifest_sha256"] = sha256_file(cli["--task-manifest"])
    manifest["__manifest_path"] = abspath(cli["--task-manifest"])
    get(manifest, "protocol_id", "") == "dqcp-vst-blind-comparison/v1" || error("wrong task manifest protocol")
    abspath(cli["--output-root"]) == abspath(manifest["result_root"]) || error("final output root differs from task manifest")
    abspath(cli["--staging-root"]) != abspath(cli["--output-root"]) || error("scientific staging and final output roots must differ")
    ispath(cli["--output-root"]) && error("final create-only output already exists")
    include(abspath(cli["--adapter"]))
    isdefined(Main, :load_external_ope_adapter) || error("adapter must define load_external_ope_adapter(manifest)")
    adapter = Base.invokelatest(Main.load_external_ope_adapter, manifest)
    return Base.invokelatest() do
    all(key -> hasproperty(adapter, key), REQUIRED_ADAPTER_KEYS) || error("adapter returned incomplete cache bundle")
    require_cache_contract(adapter.contract)
    adapter.contract.nm == Int(manifest["nm"]) || error("N mismatch between task and cache contract")
    require_manifest_contract(manifest, adapter.contract, adapter.projection_contract_sha256)
    for key in ("kk_projection", "complex_coefficients", "state_norms", "state_cutoff", "component_permutations")
        required_bool(adapter.checks, key)
    end
    length(adapter.tensor_legs) >= 2 || error("two independent KK-projected T legs required")
    declared_leg_bindings=Set(zip(lowercase.(adapter.contract.cache_sha256),lowercase.(adapter.contract.basis_hashes)))
    all_legs=(adapter.vacuum,adapter.singlet,adapter.stress,adapter.vector,adapter.tensor_legs...)
    all(leg -> (lowercase(leg.cache_sha256),lowercase(leg.basis_hash)) in declared_leg_bindings, all_legs) ||
        error("projected external leg is not bound to a declared cache/basis pair")
    candidate_response = replay_candidate_response(adapter)
    isolated = isolate_primary_singlet(candidate_response)
    # Candidate actions are basis-dispatched.  The old API supplied two
    # closures for the singlet basis and accidentally reused them for T legs
    # whenever vector dimensions happened to match.
    all(candidate -> adapter.singlet_candidate_apply_for_leg(candidate, adapter.singlet) isa Function, 1:2) ||
        error("singlet candidate dispatch is incomplete")
    # Construct the isolated Hermitian probe here, from the same two candidate
    # actions used to form the stress/S response.  An adapter may not replace
    # this with a current-orthogonalized or fitted-generator surrogate.
    function isolated_apply_for(leg)
        applies = [adapter.singlet_candidate_apply_for_leg(candidate, leg) for candidate in 1:2]
        return function (state)
        images = [apply(state) for apply in applies]
        all(length(image) == length(images[1]) for image in images) || error("candidate endpoint mismatch")
        return isolated.coefficients[1] .* images[1] .+ isolated.coefficients[2] .* images[2]
        end
    end
    shared_vacuum = sum(isolated.coefficients[candidate] *
        adapter.singlet_candidate_vacuum_expectation_for_leg(candidate, adapter.vacuum)
        for candidate in 1:2)
    function centered_for(leg)
        apply = isolated_apply_for(leg)
        diagonal = contract_projected(apply, leg, leg)
        abs(imag(diagonal-shared_vacuum)) / max(abs(diagonal-shared_vacuum), eps(Float64)) <= 1e-8 ||
            error("centered diagonal has unresolved imaginary part")
        return real(diagonal-shared_vacuum)
    end
    sss = centered_for(adapter.singlet)
    stt = [centered_for(leg) for leg in adapter.tensor_legs]
    maximum(abs.(stt .- stt[1])) <= 1e-8 || error("STT component/isotropy gate failed")
    stt_permutations = require_stt_permutations(adapter.stt_permutation_values)
    require_forbidden_controls(adapter.forbidden_values)
    ttt_rows = NamedTuple[]
    for probe in adapter.tensor_probe_applies
        # adapter supplies (id, apply, bra_index, ket_index, z_t, trace_cg).
        amplitude = contract_projected(probe.apply, adapter.tensor_legs[probe.bra_index], adapter.tensor_legs[probe.ket_index])
        conventions = ttt_conventions(amplitude, probe.z_t, probe.trace_cg)
        push!(ttt_rows, (id=probe.id, trace=conventions.trace, isometric=conventions.isometric,
            trace_square=conventions.trace_square, isometric_square=conventions.isometric_square))
    end
    isempty(ttt_rows) && error("missing TTT component/permutation probes")
    max_trace_spread = maximum(row.trace for row in ttt_rows) - minimum(row.trace for row in ttt_rows)
    abs(max_trace_spread) <= 1e-8 || error("TTT component/permutation gate failed")
    abs(adapter.lambda_vvt) > 1e-14 || error("lambda_VVT normalizer vanished")
    finite_ope = csv_line(("protocol_id","nm","observable_id","value","ratio_to_lambda_VVT","convention","status")) *
        csv_line((adapter.contract.protocol_id, adapter.contract.nm, "lambda_VVT", @sprintf("%.17g",adapter.lambda_vvt), "1", "existing_projected_VVT", "PASS")) *
        csv_line((adapter.contract.protocol_id, adapter.contract.nm, "lambda_SSS", @sprintf("%.17g",sss), @sprintf("%.17g",sss/adapter.lambda_vvt), "unit_scalar", "PASS")) *
        csv_line((adapter.contract.protocol_id, adapter.contract.nm, "lambda_STT", @sprintf("%.17g",stt[1]), @sprintf("%.17g",stt[1]/adapter.lambda_vvt), "unit_delta_AB", "PASS")) *
        csv_line((adapter.contract.protocol_id, adapter.contract.nm, "lambda_TTT_trace", @sprintf("%.17g",ttt_rows[1].trace), @sprintf("%.17g",ttt_rows[1].trace/adapter.lambda_vvt), "trace_tensor", "PASS")) *
        csv_line((adapter.contract.protocol_id, adapter.contract.nm, "lambda_TTT_isometric", @sprintf("%.17g",ttt_rows[1].isometric), @sprintf("%.17g",ttt_rows[1].isometric/adapter.lambda_vvt), "isometric_CG", "PASS"))
    sss_candidate=Float64[]
    for candidate in 1:2
        diagonal=contract_projected(adapter.singlet_candidate_apply_for_leg(candidate,adapter.singlet),adapter.singlet,adapter.singlet)
        vacuum=adapter.singlet_candidate_vacuum_expectation_for_leg(candidate,adapter.vacuum)
        overlap=require_nearly_real(candidate_response.singlet_amplitudes[candidate],"candidate S overlap $candidate")
        abs(overlap)>1e-14 || error("candidate S overlap vanished")
        push!(sss_candidate,require_nearly_real(diagonal-vacuum,"candidate SSS $candidate")/overlap)
    end
    proxy_estimators = csv_line(("observable_id","estimator_id","value","status")) *
        csv_line(("lambda_STT","OS_diagonal_primary",sum(stt)/length(stt),"PRIMARY_PREBLIND")) *
        csv_line(("lambda_STT","OT_cross_permutation",sum(stt_permutations)/length(stt_permutations),"CONTINUUM_DIAGNOSTIC")) *
        csv_line(("lambda_SSS","density_squared_normalized",sss_candidate[1],"CONTINUUM_DIAGNOSTIC")) *
        csv_line(("lambda_SSS","symplectic_pair_squared_normalized",sss_candidate[2],"CONTINUUM_DIAGNOSTIC"))
    phase_leakage=common_phase_leakage(candidate_response)
    phase_leakage<=1e-8 || error("candidate common-phase leakage gate failed")
    isolation = csv_line(("candidate","stress_amp","singlet_amp","action_norm","beta","normalized_condition","stress_residual","Zs","vacuum_expectation","common_phase_leakage","hamiltonian_stress","rescaling_replay_error")) *
        join([csv_line((candidate_response.candidate_names[i], candidate_response.stress_amplitudes[i],
            candidate_response.singlet_amplitudes[i], candidate_response.action_norms[i], isolated.coefficients[i],
            isolated.normalized_condition, isolated.stress_residual, isolated.singlet_overlap,
            adapter.singlet_candidate_vacuum_expectation_for_leg(i, adapter.vacuum),
            phase_leakage,candidate_response.hamiltonian_stress_amplitude, candidate_response.rescaling_replay_error)) for i in 1:2])
    length(adapter.tensor_probe_applies)==2 || error("require exactly one GGG and one FGF TTT probe")
    Set(String(p.channel_id) for p in adapter.tensor_probe_applies)==Set(("TTT_GGG","TTT_FGF")) || error("TTT probe channel identity mismatch")
    tensor_components = csv_line(("channel_id","probe_id","operator_sha256","cg_convention","value","normalized_value","status")) *
        join([begin probe=adapter.tensor_probe_applies[i]; row=ttt_rows[i]
            occursin(r"^[0-9a-f]{64}$",String(probe.operator_sha256)) || error("TTT operator digest malformed")
            csv_line((probe.channel_id,probe.id,probe.operator_sha256,probe.cg_convention,@sprintf("%.17g",row.trace),@sprintf("%.17g",row.isometric),"PASS")) end for i in eachindex(ttt_rows)])
    tensor_by_id=Dict(leg.id=>leg for leg in adapter.tensor_legs)
    Set(keys(tensor_by_id))==Set(("T_G","T_F")) || error("tensor leg identity mismatch")
    named_legs=(("vacuum",adapter.vacuum),("S",adapter.singlet),("stress",adapter.stress),
        ("T_G",tensor_by_id["T_G"]),("T_F",tensor_by_id["T_F"]),("V",adapter.vector))
    state_ledger = csv_line(("role","state_id","source_cache_sha256","basis_hash","channel_id","mode_index","k2","energy_variance","coefficient_real","coefficient_imag")) *
        join([begin
            leg=pair[2]; length(leg.coefficients)==length(leg.raw_state_ids) || error("KK leg coefficient identity mismatch")
            mode=split(leg.sector_id,":"); length(mode)>=2 || error("KK leg channel/mode identity absent")
            csv_line((pair[1],leg.id,leg.cache_sha256,leg.basis_hash,join(mode[1:end-1],":"),mode[end],leg.k2,leg.energy_variance,
                join(real.(leg.coefficients),';'),join(imag.(leg.coefficients),';'))) end for pair in named_legs])
    cache_audit = csv_line(("cache_path","cache_sha256","basis_sha256","status")) *
        join([csv_line((adapter.contract.cache_paths[i], adapter.contract.cache_sha256[i], adapter.contract.basis_hashes[i], "PASS"))
              for i in eachindex(adapter.contract.cache_paths)])
    channel_checks=((channel_id="SSS",status=true),(channel_id="STT_G",status=true),(channel_id="STT_F",status=true),
        (channel_id="STT_permutation_G",status=true),(channel_id="STT_permutation_F",status=true),
        (channel_id="STT_cross_proxy",status="DEFERRED_CONTINUUM_GATE"),
        (channel_id="TTT_GGG",status=true),(channel_id="TTT_FGF",status=true))
    check_rows = csv_line(("channel_id","status")) *
        join([csv_line((row.channel_id,row.status === true ? "PASS" : String(row.status))) for row in channel_checks])
    forbidden_rows = csv_line(("channel_id","value","normalized_solver_residual","status")) *
        join([csv_line((row.id,real(row.value),row.normalized_solver_residual,"PASS")) for row in adapter.forbidden_values])
    # This is a scientific staging bundle, not the final shard.  The Slurm
    # wrapper must add /usr/bin/time and cgroup telemetry through the separate
    # finalizer before an independent validator may create SUCCESS.
    files = Dict("finite_n_ope.csv" => finite_ope, "singlet_isolation.csv" => isolation,
        "component_matrix_elements.csv" => tensor_components, "external_state_ledger.csv" => state_ledger,
        "cache_audit.csv" => cache_audit, "channel_checks.csv" => check_rows, "forbidden_controls.csv" => forbidden_rows,
        "finite_n_proxy_estimators.csv" => proxy_estimators,
        "SCIENTIFIC_READY" => "PASS\n", "worker_pid.txt" => "$(getpid())\n", "SHARD_READY" => "PASS\n")
    write_create_only(cli["--staging-root"], files; provenance=adapter.provenance_json)
    println("PASS external OPE scientific staging N=$(adapter.contract.nm); finalizer still required")
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
