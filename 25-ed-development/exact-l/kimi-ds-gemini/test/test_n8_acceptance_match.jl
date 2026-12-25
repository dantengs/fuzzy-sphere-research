using LinearAlgebra, Test

module N8Raw240MatcherRunner
include(joinpath(@__DIR__, "..", "experiments", "n8_legacy_regression.jl"))
end

module N8AtlasMatcherRunner
include(joinpath(@__DIR__, "..", "experiments", "n8_atlas_regression.jl"))
end

module N8Q11MatcherRunner
include(joinpath(@__DIR__, "..", "experiments", "n8_q11_global_regression.jl"))
end

const RAW = N8Raw240MatcherRunner
const ATLAS = N8AtlasMatcherRunner
const Q11 = N8Q11MatcherRunner

const RAW_TUPLE = (1, 1, 1, 1, 1)

struct N8AcceptanceIdentityIsometry <: AbstractMatrix{Float64}
    compact_dimension::Int
end
Base.size(U::N8AcceptanceIdentityIsometry) =
    (U.compact_dimension, U.compact_dimension)
Base.getindex(::N8AcceptanceIdentityIsometry, i::Int, j::Int) = Float64(i == j)

function raw240_fixture(old_head, new_head)
    old = RAW.LegacyN8State[]
    new = NamedTuple[]
    for index in 1:RAW.N8_LEGACY_TARGET_STATES
        if index <= length(old_head)
            ell, rep, c2, l2 = 0, "Rep0", 0, 0.0
            old_energy, new_energy = old_head[index], new_head[index]
        else
            ell = 20 + index
            rep = "Rep$(ell)"
            c2 = ell
            l2 = Float64(ell * (ell + 1))
            old_energy = Float64(10 + index)
            new_energy = old_energy
        end
        push!(old, RAW.LegacyN8State(RAW_TUPLE, index, ell, rep, c2, Float64(c2),
            l2, Float64(old_energy), 1))
        push!(new, (; physical_tuple=RAW_TUPLE, ell, so5_rep=rep, c2_label=c2,
            l2, energy=Float64(new_energy), zero_weight_multiplicity=1,
            h_residual=0.0, c2_residual=0.0))
    end
    old, new
end

function atlas_fixture(old_head, new_head)
    old = ATLAS.AtlasN8State[]
    new = ATLAS.ComputedAtlasN8State[]
    for index in 1:ATLAS.N8_ATLAS_STATES_PER_TUPLE
        if index <= length(old_head)
            ell, rep, c2, l2 = 0, "Rep0", 0, 0.0
            old_energy, new_energy = old_head[index], new_head[index]
        else
            ell = 20 + index
            rep = "Rep$(ell)"
            c2 = ell
            l2 = Float64(ell * (ell + 1))
            old_energy = Float64(10 + index)
            new_energy = old_energy
        end
        physical_key = "key$(index)"
        raw_key = "raw$(index)"
        push!(old, ATLAS.AtlasN8State(RAW_TUPLE, physical_key, index, raw_key,
            1, index, ell, rep, "+", 1, c2, Float64(c2), l2,
            Float64(old_energy), Float64(old_energy), 0.0, 0.0, 0.0))
        push!(new, ATLAS.ComputedAtlasN8State(RAW_TUPLE, ell, rep, "+", c2, l2,
            Float64(new_energy), 0.0, 0.0, 0.0, "passed", "passed"))
    end
    old, new
end

function q11_fixture(old_head, new_head; target=first(Q11.N8_Q11_SECTORS).target)
    spec = merge(first(Q11.N8_Q11_SECTORS), (target=target,))
    old = Q11.LegacyN8Q11State[]
    new = NamedTuple[]
    for index in 1:target
        if index <= length(old_head)
            ell, c2, l2 = 0, 0, 0.0
            old_energy, new_energy = old_head[index], new_head[index]
        else
            ell = 20 + index
            c2 = ell
            l2 = Float64(ell * (ell + 1))
            old_energy = Float64(10 + index)
            new_energy = old_energy
        end
        push!(old, Q11.LegacyN8Q11State(spec.name, spec.tag, index, ell,
            c2, Float64(c2), l2, Float64(old_energy), 0.0, 0.0, 0.0, 1.0))
        push!(new, (; ell, c2_label=c2, energy=Float64(new_energy), l2,
            h_residual=0.0, c2_residual=0.0,
            branch_id="fixture", local_index=index))
    end
    spec, old, new
end

function compare_raw(old, new)
    RAW.compare_legacy_tuple(old, new, RAW_TUPLE)
end

function compare_atlas(old, new)
    ATLAS.compare_atlas_tuple(old, new, RAW_TUPLE; window_evidence_ok=true)
end

function compare_q11(spec, old, new)
    Q11.q11_compare_global_sector(spec, old, new, true, 2, 1, false;
        reference_window_verified=true)
end

@testset "q11 reference boundary uses actual guards and full Gram" begin
    minimum_states = Q11.N8_Q11_MINIMUM_STATES_PER_SECTOR
    published = minimum_states + 2
    requested = 50
    basis_dimension = 128
    spec = (name="fixture", target=minimum_states, basis_dimension, Ry=1)
    tolerance = Q11.N8_PHYSICS_ACCEPTANCE.energy_cluster_tol
    energies = vcat(Float64.(1:(minimum_states-1)), Float64[Float64(minimum_states),
        Float64(minimum_states) + 0.75tolerance, Float64(minimum_states) + 1.5tolerance],
        Float64.((minimum_states+3):requested))
    main_vectors = Matrix{Float64}(I, basis_dimension, basis_dimension)[:, 1:published]
    rows = [(energy=energies[i], h_residual=0.0, l2_residual=0.0, c2_residual=0.0)
        for i in 1:published]
    guards = [(index=i, energy=energies[i], ell=0, l2=0.0, c2=0.0,
        h_residual=0.0, l2_residual=0.0, c2_residual=0.0, vector_norm=1.0,
        vector=Float64[j == i for j in 1:basis_dimension]) for i in published+1:requested]
    boundary_gap = energies[published+1] - energies[published]
    target_window = (
        minimum_states=minimum_states,
        published_states=published,
        solver_requested_states=requested,
        boundary_cluster_start=minimum_states,
        boundary_cluster_end=published,
        boundary_cluster_size=3,
        boundary_gap_after_published=boundary_gap,
        guards_after_boundary_cluster=requested-published,
        boundary_energy_cluster_tol=tolerance,
        boundary_verified=true,
    )
    prefix = "sector.fixture."
    fields = Dict("solver_requested_states"=>string(requested), "states"=>string(published),
        "published_states"=>string(published), "boundary_verified"=>"true",
        "guard_states"=>string(requested-published), "guard_state_count"=>string(requested-published),
        "guards_after_boundary_cluster"=>string(requested-published),
        "boundary_energy_cluster_tol"=>string(tolerance),
        "boundary_cluster_start"=>string(minimum_states),
        "boundary_cluster_end"=>string(published),
        "boundary_gap_after_published"=>string(boundary_gap), "boundary_cluster_size"=>"3",
        "post_full_gram_max_abs_deviation"=>"0.0", "post_max_h_residual"=>"0.0",
        "post_max_l2_residual"=>"0.0", "post_max_c2_residual"=>"0.0")
    manifest = Dict(prefix*k=>v for (k,v) in fields)
    payload_sector = (guard_states=guards, target_window)
    audit = Q11.q11_validate_reference_window(payload_sector, spec, rows, main_vectors, manifest)
    @test audit.verified && audit.boundary_size == 3 && audit.published == published
    @test_throws ErrorException Q11.q11_validate_reference_window((;), spec, rows, main_vectors, manifest)
    crossed = deepcopy(guards)
    crossed[1] = merge(crossed[1], (energy=energies[published],))
    @test_throws ErrorException Q11.q11_validate_reference_window(
        (guard_states=crossed, target_window), spec, rows, main_vectors, manifest)
    duplicate = deepcopy(guards)
    duplicate[1] = merge(duplicate[1], (vector=copy(main_vectors[:, 1]),))
    @test_throws ErrorException Q11.q11_validate_reference_window(
        (guard_states=duplicate, target_window), spec, rows, main_vectors, manifest)
    bad_record = copy(manifest)
    bad_record[prefix*"boundary_gap_after_published"] = "2.0"
    @test_throws ErrorException Q11.q11_validate_reference_window(
        payload_sector, spec, rows, main_vectors, bad_record)
    bad_residual = deepcopy(guards)
    bad_residual[1] = merge(bad_residual[1], (l2_residual=1e-3,))
    @test_throws ErrorException Q11.q11_validate_reference_window(
        (guard_states=bad_residual, target_window), spec, rows, main_vectors, manifest)
end

@testset "q11 v6 dynamic export provenance and request are cross-checked" begin
    exporter_path = joinpath(@__DIR__, "..", "experiments", "legacy_n8_q11_export.jl")
    refinement_path = "legacy_q11_joint_refinement.jl"
    refinement_file = joinpath(@__DIR__, "..", "experiments", refinement_path)
    exporter_sha = Q11.q11_sha256_file(exporter_path)
    refinement_sha = Q11.q11_sha256_file(refinement_file)
    refinement_version = Q11.LegacyQ11JointRefinement.REFINEMENT_VERSION
    request = (
        eig_tol=1e-9,
        ncv=0,
        num_th=2,
        minimum_states_per_sector=40,
        initial_solver_requested_states=48,
        maximum_solver_requested_states=160,
        minimum_guard_states=2,
        sector_count=8,
        total_state_count=322,
        solver_total_state_count=386,
    )
    postprocessing = (
        joint_refinement_version=refinement_version,
        joint_refinement_source_relative_path=refinement_path,
        joint_refinement_source_sha256=refinement_sha,
        exporter_source_sha256=exporter_sha,
    )
    payload = (
        schema_version=Q11.N8_Q11_EXPORT_SCHEMA_VERSION,
        model=(model_id=Q11.N8_Q11_EXPECTED_MODEL_ID, nm=8, nf=8, ne=8,
            u0=Q11.N8_LEGACY_U, v0=Q11.N8_LEGACY_THETA),
        request,
        provenance=(source_commit=Q11.N8_Q11_EXPECTED_SOURCE_COMMIT,
            source_sha256=Q11.N8_Q11_EXPECTED_SOURCE_SHA256),
        postprocessing,
        sectors=NamedTuple[],
    )
    manifest = Dict{String,String}(
        "exporter_source_sha256" => exporter_sha,
        "joint_refinement_source_relative_path" => refinement_path,
        "joint_refinement_source_sha256" => refinement_sha,
        "joint_refinement_version" => refinement_version,
        "eig_tol" => repr(request.eig_tol),
        "ncv_requested" => string(request.ncv),
        "num_th" => string(request.num_th),
        "minimum_states_per_sector" => string(request.minimum_states_per_sector),
        "initial_solver_requested_states" => string(request.initial_solver_requested_states),
        "maximum_solver_requested_states" => string(request.maximum_solver_requested_states),
        "minimum_guard_states" => string(request.minimum_guard_states),
        "sector_count" => string(request.sector_count),
        "total_state_count" => string(request.total_state_count),
        "solver_total_state_count" => string(request.solver_total_state_count),
    )
    for (index, spec) in enumerate(Q11.N8_Q11_SECTORS)
        published = index == 1 ? 42 : 40
        solver_requested = index == 1 ? 50 : 48
        prefix = "sector.$(spec.name)."
        manifest[prefix*"minimum_states"] = "40"
        manifest[prefix*"states"] = string(published)
        manifest[prefix*"published_states"] = string(published)
        manifest[prefix*"solver_requested_states"] = string(solver_requested)
        manifest[prefix*"guard_states"] = string(solver_requested-published)
        manifest[prefix*"guard_state_count"] = string(solver_requested-published)
    end

    verified = Q11.q11_validate_export_provenance(payload, manifest)
    @test verified.verified && verified.request_verified
    @test verified.exporter_source_sha256 == exporter_sha
    @test verified.joint_refinement_source_sha256 == refinement_sha
    @test verified.joint_refinement_version == refinement_version

    # Each serialized postprocessing field must agree with the manifest.
    bad_postprocessing = (
        merge(postprocessing, (exporter_source_sha256=repeat("0", 64),)),
        merge(postprocessing, (joint_refinement_source_relative_path="other.jl",)),
        merge(postprocessing, (joint_refinement_source_sha256=repeat("1", 64),)),
        merge(postprocessing, (joint_refinement_version="wrong-version",)),
    )
    for bad_post in bad_postprocessing
        bad_payload = merge(payload, (postprocessing=bad_post,))
        @test_throws ErrorException Q11.q11_validate_export_provenance(bad_payload, manifest)
    end

    # Every manifest provenance field is independently bound to the deployed files/version.
    for (key, bad_value) in (
        ("exporter_source_sha256", repeat("0", 64)),
        ("joint_refinement_source_relative_path", "other.jl"),
        ("joint_refinement_source_sha256", repeat("1", 64)),
        ("joint_refinement_version", "wrong-version"),
    )
        bad_manifest = copy(manifest)
        bad_manifest[key] = bad_value
        @test_throws ErrorException Q11.q11_validate_export_provenance(payload, bad_manifest)
    end

    # Each payload request value is checked against its corresponding manifest key(s).
    bad_requests = (
        merge(request, (eig_tol=2e-9,)),
        merge(request, (ncv=1,)),
        merge(request, (num_th=3,)),
        merge(request, (minimum_states_per_sector=39,)),
        merge(request, (initial_solver_requested_states=47,)),
        merge(request, (maximum_solver_requested_states=161,)),
        merge(request, (minimum_guard_states=3,)),
        merge(request, (sector_count=7,)),
        merge(request, (total_state_count=321,)),
        merge(request, (solver_total_state_count=385,)),
    )
    for bad_request in bad_requests
        bad_payload = merge(payload, (request=bad_request,))
        @test_throws ErrorException Q11.q11_validate_export_provenance(bad_payload, manifest)
    end

    # The manifest side of every request mapping is independently checked too.
    bad_request_manifest = (
        ("eig_tol", repr(2e-9)),
        ("ncv_requested", "1"),
        ("num_th", "3"),
        ("minimum_states_per_sector", "39"),
        ("initial_solver_requested_states", "47"),
        ("maximum_solver_requested_states", "161"),
        ("minimum_guard_states", "3"),
        ("sector_count", "7"),
        ("total_state_count", "321"),
        ("solver_total_state_count", "385"),
    )
    for (key, bad_value) in bad_request_manifest
        bad_manifest = copy(manifest)
        bad_manifest[key] = bad_value
        @test_throws ErrorException Q11.q11_validate_export_provenance(payload, bad_manifest)
    end
end

@testset "q11 complete degenerate cutoff requires reference evidence" begin
    spec, old, new = q11_fixture(zeros(40), zeros(40))
    @test !Q11.q11_compare_global_sector(spec, old, new, true, 2, 40, false).pass
    @test Q11.q11_compare_global_sector(spec, old, new, true, 2, 40, false;
        reference_window_verified=true).pass
    expanded_spec, expanded_old, expanded_new = q11_fixture(zeros(42), zeros(42); target=42)
    expanded = Q11.q11_compare_global_sector(expanded_spec, expanded_old, expanded_new,
        true, 2, 3, false; reference_window_verified=true)
    @test expanded.pass && expanded.matched_count == 42
    crossed = copy(new)
    push!(crossed, merge(last(new), (local_index=41,)))
    @test !Q11.q11_compare_global_sector(spec, old, crossed, true, 2, 41, false;
        reference_window_verified=true).pass
end

acceptance_point(values...) = (; signature=:same, energy=Float64(values[1]),
    l2=Float64(values[2]), c2=Float64(values[3]))

function match_acceptance_points(old, new)
    RAW.n8_maximum_bipartite_match([old], [new];
        old_signature=x -> x.signature, new_signature=x -> x.signature,
        old_energy=x -> x.energy, new_energy=x -> x.energy,
        old_l2=x -> x.l2, new_l2=x -> x.l2,
        old_c2=x -> x.c2, new_c2=x -> x.c2)
end

@testset "N=8 acceptance configuration and actual runner matchers" begin
    @test RAW.N8_PHYSICS_ACCEPTANCE.h_residual_tol == 2e-7
    @test RAW.N8_PHYSICS_ACCEPTANCE.l2_residual_tol == 5e-7
    @test RAW.N8_PHYSICS_ACCEPTANCE.c2_residual_tol == 5e-7
    @test RAW.N8_PHYSICS_ACCEPTANCE.gram_tol == 1e-8
    @test RAW.N8_PHYSICS_ACCEPTANCE.energy_match_tol == 1e-8
    @test RAW.N8_PHYSICS_ACCEPTANCE.l2_match_tol == 1e-8
    @test RAW.N8_PHYSICS_ACCEPTANCE.c2_match_tol == 1e-8
    @test RAW.N8_PHYSICS_ACCEPTANCE.casimir_label_tol == 1e-8
    @test RAW.N8_PHYSICS_ACCEPTANCE.energy_cluster_tol == 1e-8
    @test RAW.N8_PHYSICS_ACCEPTANCE.c2_residual_tol != RAW.N8_PHYSICS_ACCEPTANCE.c2_match_tol
    acceptance_record = RAW.n8_acceptance_record()
    @test acceptance_record["physics_acceptance_L2_action_status"] == "not_measured"
    @test acceptance_record["physics_acceptance_full_gate_status"] ==
        "blocked_missing_independent_L2_action_witness"

    # Historical nearest-neighbour counterexample: a legal bijection exists,
    # but greedy matching consumes the wrong first edge.
    old_raw, new_raw = raw240_fixture([0.0, 0.9e-8], [-0.8e-8, 0.1e-8])
    raw_match = compare_raw(old_raw, new_raw)
    @test raw_match.pass
    @test raw_match.row_match_count == RAW.N8_LEGACY_TARGET_STATES
    @test raw_match.candidate_edge_count >= 4

    old_atlas, new_atlas = atlas_fixture([0.0, 0.9e-8], [-0.8e-8, 0.1e-8])
    atlas_match = compare_atlas(old_atlas, new_atlas)
    @test atlas_match.pass
    @test atlas_match.row_match_count == ATLAS.N8_ATLAS_STATES_PER_TUPLE
    @test atlas_match.candidate_edge_count >= 4

    q11_spec, old_q11, new_q11 = q11_fixture([0.0, 0.9e-8], [-0.8e-8, 0.1e-8])
    q11_match = compare_q11(q11_spec, old_q11, new_q11)
    @test q11_match.pass
    @test q11_match.matched_count == q11_spec.target
    @test q11_match.candidate_edge_count >= 4

    # A 3-to-2 Hall-deficient neighborhood has no complete matching even
    # though every state has at least one eligible edge.
    deficient_old_head = [0.0, 0.0, 0.0, 0.1e-8]
    deficient_new_head = [0.1e-8, 0.2e-8, 1.1e-8, 1.1e-8]
    old_raw_bad, new_raw_bad = raw240_fixture(deficient_old_head, deficient_new_head)
    raw_bad = compare_raw(old_raw_bad, new_raw_bad)
    @test !raw_bad.pass
    @test !isempty(raw_bad.unmatched_legacy_indices)
    @test !isempty(raw_bad.failures)
    @test any(edge -> edge["candidate_status"] == "eligible", raw_bad.candidate_edges)
    @test any(edge -> edge["candidate_status"] == "rejected" &&
        occursin("energy_difference_exceeds_tolerance", edge["failure_reason"]), raw_bad.candidate_edges)
    @test any(row -> occursin("eligible_edges_but_no_complete_bijection", row["failure_reason"]),
        raw_bad.failures)

    old_atlas_bad, new_atlas_bad = atlas_fixture(deficient_old_head, deficient_new_head)
    atlas_bad = compare_atlas(old_atlas_bad, new_atlas_bad)
    @test !atlas_bad.pass
    @test !isempty(atlas_bad.unmatched_legacy_indices)
    @test !isempty(atlas_bad.failures)

    q11_spec_bad, old_q11_bad, new_q11_bad = q11_fixture(deficient_old_head, deficient_new_head)
    q11_bad = compare_q11(q11_spec_bad, old_q11_bad, new_q11_bad)
    @test !q11_bad.pass
    @test !isempty(q11_bad.unmatched_legacy_indices)
    @test !isempty(q11_bad.failures)

    # The pass/fail result is invariant to caller order for both pass and fail cases.
    @test compare_raw(reverse(old_raw), reverse(new_raw)).pass == raw_match.pass
    @test compare_atlas(reverse(old_atlas), reverse(new_atlas)).pass == atlas_match.pass
    @test compare_q11(q11_spec, reverse(old_q11), reverse(new_q11)).pass == q11_match.pass
    @test compare_raw(reverse(old_raw_bad), reverse(new_raw_bad)).pass == raw_bad.pass
    @test compare_atlas(reverse(old_atlas_bad), reverse(new_atlas_bad)).pass == atlas_bad.pass
    @test compare_q11(q11_spec_bad, reverse(old_q11_bad), reverse(new_q11_bad)).pass == q11_bad.pass

    # Every row-match coordinate has its own 1e-8 threshold, inclusive at the
    # boundary; the 5e-7 C2 action residual must not be reused for row matching.
    threshold = RAW.N8_PHYSICS_ACCEPTANCE.energy_match_tol
    at_limit = match_acceptance_points(acceptance_point(0, 0, 0),
        acceptance_point(threshold, threshold, threshold))
    @test at_limit.perfect_match
    @test !match_acceptance_points(acceptance_point(0, 0, 0),
        acceptance_point(threshold + 1e-12, 0, 0)).perfect_match
    @test !match_acceptance_points(acceptance_point(0, 0, 0),
        acceptance_point(0, threshold + 1e-12, 0)).perfect_match
    c2_over_match_only = match_acceptance_points(acceptance_point(0, 0, 0),
        acceptance_point(0, 0, 1e-7))
    @test !c2_over_match_only.perfect_match
    @test occursin("C2_difference_exceeds_tolerance", only(c2_over_match_only.candidate_edges)["failure_reason"])
    @test abs(1e-7) <= RAW.N8_PHYSICS_ACCEPTANCE.c2_residual_tol

    @test RAW.n8_casimir_label(RAW.N8_PHYSICS_ACCEPTANCE.casimir_label_tol) == 0
    @test_throws ArgumentError RAW.n8_casimir_label(
        RAW.N8_PHYSICS_ACCEPTANCE.casimir_label_tol + 1e-12)

    for nonfinite_value in (NaN, Inf)
        failed = match_acceptance_points(acceptance_point(0, 0, 0),
            acceptance_point(nonfinite_value, 0, 0))
        @test !failed.perfect_match
        @test any(edge -> occursin("nonfinite_comparison_value", edge["failure_reason"]),
            failed.candidate_edges)
    end
    failed_l2 = match_acceptance_points(acceptance_point(0, 0, 0),
        acceptance_point(0, Inf, 0))
    @test !failed_l2.perfect_match
    failed_c2 = match_acceptance_points(acceptance_point(0, 0, 0),
        acceptance_point(0, 0, NaN))
    @test !failed_c2.perfect_match
end

@testset "N=8 actual full-action verifier rejects threshold violations" begin
    isometry = N8AcceptanceIdentityIsometry(2)
    identity_h = Matrix{Float64}(I, 2, 2)
    sector = zeros(2)
    rep_map = Dict(0 => "singlet")

    # Preserve the action-verifier counterexample: C² = diag(0, 2), with a
    # normalized state tilted by 5e-7. Its full-action residual is about 1e-6,
    # so the real verifier must reject it at the configured 5e-7 threshold.
    theta = 5e-7
    c2_states = (E=[1.0], V=reshape([cos(theta), sin(theta)], 2, 1),
        C2=[0.0], residuals=[0.0])
    c2_check = RAW.action_verify_full(c2_states, sector, isometry, identity_h,
        ComplexF64[0 0; 0 2], 2, rep_map)
    @test c2_check.c2_full_action_residuals[1] >
        RAW.N8_PHYSICS_ACCEPTANCE.c2_residual_tol
    @test c2_check.numerical_status == "passed"
    @test c2_check.representation_status == "failed"

    # Preserve the 1.5e-8 Gram-defect input while keeping the individual norm
    # error below 1e-8. This isolates rejection by the Gram threshold itself.
    gram_states = (E=[1.0],
        V=reshape([sqrt(1 + 1.5e-8), 0.0], 2, 1), C2=[0.0], residuals=[0.0])
    gram_check = RAW.action_verify_full(gram_states, sector, isometry, identity_h,
        zeros(ComplexF64, 2, 2), 2, rep_map)
    @test gram_check.orthogonality_defect > RAW.N8_PHYSICS_ACCEPTANCE.gram_tol
    @test gram_check.numerical_status == "failed"
    @test gram_check.representation_status == "passed"
end
