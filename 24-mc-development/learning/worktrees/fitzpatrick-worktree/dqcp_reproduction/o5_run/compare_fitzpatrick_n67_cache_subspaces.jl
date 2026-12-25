#!/usr/bin/env julia

# Read-only, fail-closed reproducibility gate for the N=6,7 00m cold-cache
# calculations.  Degenerate eigenvectors have an arbitrary basis, so this
# tool compares labelled energy-cluster subspaces rather than vector columns.
# It deliberately never grants physical acceptance.

const ACTIVE_PROJECT_FILE = Base.active_project()
ACTIVE_PROJECT_FILE === nothing && error("an explicit snapshot --project is required")
const ACTIVE_PROJECT_DIR = dirname(ACTIVE_PROJECT_FILE)
const SUBSPACE_GENERATOR = abspath(strip(get(ENV, "FITZPATRICK_GENERATOR",
    joinpath(ACTIVE_PROJECT_DIR, "o5_run", "o5_fitzpatrick_generator.jl"))))
isfile(SUBSPACE_GENERATOR) || error("missing generator: $SUBSPACE_GENERATOR")
include(SUBSPACE_GENERATOR)

using LinearAlgebra
using SHA
using TOML

const SUBSPACE_SCHEMA = 1
const SUBSPACE_SECTOR = "00m"
const SUBSPACE_QN = (q1=0, q2=0, parity=0, ry=-1)
const DEFAULT_SUBSPACE_NSTATES = 96
const ALLOWED_SUBSPACE_NSTATES = (96, 112, 128)
const SUBSPACE_EIG_TOL = 1e-8
const ENERGY_CLUSTER_TOL = max(1e-11, min(1e-8, 0.1 * SUBSPACE_EIG_TOL))
const SPECTRUM_TOL = ENERGY_CLUSTER_TOL
const LABEL_TOL = 1e-7
const PRINCIPAL_SINE_TOL = 1e-6
const RESIDUAL_TOL = 1e-6

function usage()
    error("usage: compare_fitzpatrick_n67_cache_subspaces.jl REFERENCE_CACHE CANDIDATE_CACHE N OUTPUT.toml [REFERENCE_NSTATES [CANDIDATE_NSTATES [COMPARE_NSTATES]]]")
end

function parse_args(args)
    length(args) in (4, 5, 6, 7) || usage()
    reference, candidate = abspath(args[1]), abspath(args[2])
    nm = tryparse(Int, args[3])
    nm in (6, 7) || error("N must be 6 or 7")
    output = abspath(args[4])
    endswith(lowercase(output), ".toml") || error("OUTPUT must end in .toml")
    ispath(output) && error("refusing to replace existing output: $output")
    ispath(output * ".complete.sha256") &&
        error("refusing to replace existing completion marker: $(output).complete.sha256")
    reference_nstates = length(args) >= 5 ? tryparse(Int, args[5]) : DEFAULT_SUBSPACE_NSTATES
    candidate_nstates = length(args) >= 6 ? tryparse(Int, args[6]) : reference_nstates
    reference_nstates in ALLOWED_SUBSPACE_NSTATES ||
        error("REFERENCE_NSTATES must be one of $(join(ALLOWED_SUBSPACE_NSTATES, ", "))")
    candidate_nstates in ALLOWED_SUBSPACE_NSTATES ||
        error("CANDIDATE_NSTATES must be one of $(join(ALLOWED_SUBSPACE_NSTATES, ", "))")
    compare_nstates = length(args) == 7 ? tryparse(Int, args[7]) :
        min(reference_nstates, candidate_nstates)
    compare_nstates isa Int && 2 <= compare_nstates <=
        min(reference_nstates, candidate_nstates) ||
        error("COMPARE_NSTATES must be between 2 and the shorter loaded cache")
    return reference, candidate, nm, output, reference_nstates, candidate_nstates,
        compare_nstates
end

"""Construct exactly the workspace and cache identity used by the 00m shard."""
function sector_context(nm)
    FuzzifiED.NumThreads = 1  # comparison is read-only; avoid nested native workers
    workspace = build_workspace(nm; sector_mode=:highest,
        highest_weights=((SUBSPACE_QN.q1, SUBSPACE_QN.q2, SUBSPACE_QN.parity),),
        materialize_observables=false)
    sector = find_sector(workspace, SUBSPACE_QN.q1, SUBSPACE_QN.q2,
        SUBSPACE_QN.parity, SUBSPACE_QN.ry)
    point = (u1=DEFAULT_U1, h1=DEFAULT_H1)
    return workspace, sector, point
end

function checked_load(cache_root, workspace, sector, point, nstates)
    isdir(cache_root) || error("cache root is not a directory: $cache_root")
    opts = (nstates=nstates, eig_tol=SUBSPACE_EIG_TOL, ncv=0)
    path = fitz_eigencache_path(cache_root, workspace, sector, point; opts...)
    loaded = load_fitz_eigencache(path, workspace, sector, point; opts...)
    loaded === nothing && error("missing completed cache entry: $path")
    levels, diagnostics = loaded
    length(levels) == opts.nstates ||
        error("state-count mismatch in $cache_root: got $(length(levels)), expected $(opts.nstates)")
    hasproperty(diagnostics, :state_count) && diagnostics.state_count == opts.nstates ||
        error("cache diagnostics have wrong state_count in $cache_root")
    hasproperty(diagnostics, :basis_dimension) && diagnostics.basis_dimension == sector.basis.dim ||
        error("cache diagnostics have wrong basis_dimension in $cache_root")
    return levels, diagnostics, path
end

function check_declared_cluster_tolerance(diagnostics, name)
    if hasproperty(diagnostics, :energy_cluster_tolerance)
        declared = Float64(diagnostics.energy_cluster_tolerance)
        isfinite(declared) && declared == ENERGY_CLUSTER_TOL ||
            error("$name cache declares incompatible energy_cluster_tolerance=$declared")
        return "cache-diagnostics"
    end
    return "immutable-snapshot-repair-contract"
end

function sorted_levels(levels)
    order = sortperm(1:length(levels); alg=MergeSort,
        by=i -> (levels[i].energy, levels[i].ell, levels[i].l2, levels[i].c2))
    return levels[order]
end

"""Joint full-diameter energy partition matching the eigensolver repair rule.

Both caches participate in one partition, so independently rounded energies
cannot silently create different cluster boundaries.  Membership is compared
to the cluster minimum; adjacent small gaps never chain into a wider block.
"""
function joint_energy_clusters(reference, candidate)
    isempty(reference) && error("cannot cluster an empty eigensystem")
    tagged = [(energy=Float64(row.energy), origin=:reference, index=index)
        for (index, row) in enumerate(reference)]
    append!(tagged, [(energy=Float64(row.energy), origin=:candidate, index=index)
        for (index, row) in enumerate(candidate)])
    sort!(tagged; by=row -> (row.energy, row.origin, row.index), alg=MergeSort)
    all(row -> isfinite(row.energy), tagged) || error("nonfinite canonical energy")
    clusters = Vector{typeof(tagged)}()
    for row in tagged
        if isempty(clusters) || row.energy - first(last(clusters)).energy > ENERGY_CLUSTER_TOL
            push!(clusters, [row])
        else
            push!(last(clusters), row)
        end
    end
    return clusters
end

label_tuple(row) = (ell=Int(row.ell), l2=Float64(row.l2), c2=Float64(row.c2))

function residual_summary(levels, name)
    keys = (:h_residual, :l2_residual, :c2_residual)
    maxima = Dict{String,Float64}()
    for key in keys
        values = Float64[getproperty(row, key) for row in levels]
        all(value -> isfinite(value) && 0 <= value <= RESIDUAL_TOL, values) ||
            error("$name has invalid/excessive $(key)")
        maxima[string(key)] = maximum(values)
    end
    return maxima
end

"""Match only labels, never eigenvector columns.  This is deterministic and
fail-closed: each candidate label must be uniquely consumed by a reference
label of the same ell and sufficiently equal L2/C2."""
function match_labels(reference, candidate)
    length(reference) == length(candidate) || error("cluster dimensions differ")
    consumed = falses(length(candidate))
    max_l2, max_c2 = 0.0, 0.0
    pairs = Tuple{Int,Int}[]
    for (reference_index, row) in enumerate(reference)
        best, best_distance = 0, Inf
        for (index, other) in enumerate(candidate)
            (!consumed[index] && row.ell == other.ell) || continue
            dl2, dc2 = abs(row.l2 - other.l2), abs(row.c2 - other.c2)
            dl2 <= LABEL_TOL && dc2 <= LABEL_TOL || continue
            distance = max(dl2, dc2)
            if distance < best_distance
                best, best_distance = index, distance
            end
        end
        best != 0 || error("unmatched ell/L2/C2 label $(label_tuple(row))")
        consumed[best] = true
        push!(pairs, (reference_index, best))
        max_l2 = max(max_l2, abs(row.l2 - candidate[best].l2))
        max_c2 = max(max_c2, abs(row.c2 - candidate[best].c2))
    end
    all(consumed) || error("candidate has an unmatched ell/L2/C2 label")
    return max_l2, max_c2, pairs
end

function subspace_metrics(reference, candidate)
    length(reference) == length(candidate) || error("cluster dimensions differ")
    # QR makes the angle calculation robust to the cache's allowed 1e-6
    # orthogonality error.  The two matrices span the degenerate cluster;
    # vector order and rotations within that cluster are intentionally ignored.
    qr_ref = qr(hcat((row.state for row in reference)...)).Q[:, 1:length(reference)]
    qr_candidate = qr(hcat((row.state for row in candidate)...)).Q[:, 1:length(candidate)]
    singular = svdvals(adjoint(qr_ref) * qr_candidate)
    length(singular) == length(reference) || error("principal-angle rank mismatch")
    all(value -> isfinite(value) && value >= 0 && value <= 1 + 1e-10, singular) ||
        error("invalid principal-angle singular values: min=$(minimum(singular)) max=$(maximum(singular))")
    clipped = clamp.(singular, 0.0, 1.0)
    sine = sqrt(max(0.0, 1.0 - minimum(clipped)^2))
    projector_frobenius = sqrt(max(0.0, 2 * sum(1 .- clipped.^2)))
    joined = hcat(qr_ref, qr_candidate)
    joined_singular = svdvals(joined)
    rank_tolerance = PRINCIPAL_SINE_TOL * maximum(joined_singular)
    union_rank = count(value -> value > rank_tolerance, joined_singular)
    return (singular_values=singular, max_sin_principal_angle=sine,
        projector_operator_norm=sine, projector_frobenius_norm=projector_frobenius,
        union_rank=union_rank, union_rank_tolerance=rank_tolerance)
end

function boundary_gaps(levels, indices)
    first_index, last_index = minimum(indices), maximum(indices)
    return (
        left_exists=first_index != 1,
        left=first_index == 1 ? 0.0 : levels[first_index].energy - levels[first_index - 1].energy,
        right_exists=last_index != length(levels),
        right=last_index == length(levels) ? 0.0 : levels[last_index + 1].energy - levels[last_index].energy,
    )
end

function adjacent_gaps(levels)
    gaps = Float64[levels[index].energy - levels[index - 1].energy
        for index in 2:length(levels)]
    all(value -> isfinite(value) && value >= 0, gaps) ||
        error("nonfinite or negative adjacent energy gap")
    return gaps
end

function joint_label_blocks(reference, candidate, pairs)
    ordered = sort(pairs; by=pair -> begin
        row = reference[pair[1]]
        (Int(row.ell), Float64(row.l2), Float64(row.c2), pair[1], pair[2])
    end, alg=MergeSort)
    blocks = Vector{typeof(ordered)}()
    for pair in ordered
        row = reference[pair[1]]
        if isempty(blocks)
            push!(blocks, [pair])
            continue
        end
        first_row = reference[first(last(blocks))[1]]
        same = row.ell == first_row.ell &&
            abs(row.l2 - first_row.l2) <= LABEL_TOL &&
            abs(row.c2 - first_row.c2) <= LABEL_TOL
        same ? push!(last(blocks), pair) : push!(blocks, [pair])
    end
    return blocks
end

function canonicalize_h(levels, hmat)
    canonical = NamedTuple[]
    residuals, shifts = Float64[], Float64[]
    maxima = Dict{String,Any}("h_residual" => 0.0, "energy_shift" => 0.0)
    for row in levels
        state = Vector{eltype(row.state)}(row.state)
        hstate = GC.@preserve hmat state begin
            *(hmat, state; num_th=1)
        end
        rayleigh = dot(state, hstate) / dot(state, state)
        isfinite(rayleigh) && abs(imag(rayleigh)) <= 1e-10 * max(abs(rayleigh), 1.0) ||
            error("canonical Hamiltonian produced a nonreal/nonfinite Rayleigh quotient")
        energy = Float64(real(rayleigh))
        residual = norm(hstate - energy * state) /
            max(norm(hstate), abs(energy), 1.0)
        isfinite(residual) && residual <= RESIDUAL_TOL ||
            error("canonical Hamiltonian residual $residual exceeds $RESIDUAL_TOL")
        shift = abs(energy - Float64(row.energy))
        push!(residuals, residual)
        push!(shifts, shift)
        maxima["h_residual"] = max(maxima["h_residual"], residual)
        maxima["energy_shift"] = max(maxima["energy_shift"], shift)
        push!(canonical, merge(row, (cached_energy=Float64(row.energy),
            energy=energy, canonical_h_residual=residual)))
    end
    maxima["per_state_h_residual"] = residuals
    maxima["per_state_energy_shift"] = shifts
    return canonical, maxima
end


function canonicalize_l2(levels, l2mat)
    canonical = NamedTuple[]
    residuals, shifts = Float64[], Float64[]
    maxima = Dict{String,Any}("l2_residual" => 0.0, "l2_shift" => 0.0)
    for row in levels
        state = Vector{eltype(row.state)}(row.state)
        image = GC.@preserve l2mat state begin
            *(l2mat, state; num_th=1)
        end
        value = Float64(real(dot(state, image) / dot(state, state)))
        residual = norm(image - value * state)
        isfinite(value) && isfinite(residual) && residual <= RESIDUAL_TOL ||
            error("canonical L2 residual $residual exceeds $RESIDUAL_TOL")
        maxima["l2_residual"] = max(maxima["l2_residual"], residual)
        shift = abs(value - Float64(row.l2))
        push!(residuals, residual)
        push!(shifts, shift)
        maxima["l2_shift"] = max(maxima["l2_shift"], shift)
        push!(canonical, merge(row, (cached_l2=Float64(row.l2), l2=value,
            ell=spin_from_l2(value), canonical_l2_residual=residual)))
    end
    maxima["per_state_l2_residual"] = residuals
    maxima["per_state_l2_shift"] = shifts
    return canonical, maxima
end


function canonicalize_c2(levels, c2mat)
    canonical = NamedTuple[]
    residuals, shifts = Float64[], Float64[]
    maxima = Dict{String,Any}("c2_residual" => 0.0, "c2_shift" => 0.0)
    for row in levels
        state = Vector{eltype(row.state)}(row.state)
        image = GC.@preserve c2mat state begin
            *(c2mat, state; num_th=1)
        end
        value = Float64(real(dot(state, image) / dot(state, state)))
        residual = norm(image - value * state)
        isfinite(value) && isfinite(residual) && residual <= RESIDUAL_TOL ||
            error("canonical C2 residual $residual exceeds $RESIDUAL_TOL")
        maxima["c2_residual"] = max(maxima["c2_residual"], residual)
        shift = abs(value - Float64(row.c2))
        push!(residuals, residual)
        push!(shifts, shift)
        maxima["c2_shift"] = max(maxima["c2_shift"], shift)
        push!(canonical, merge(row, (cached_c2=Float64(row.c2), c2=value,
            canonical_c2_residual=residual)))
    end
    maxima["per_state_c2_residual"] = residuals
    maxima["per_state_c2_shift"] = shifts
    return canonical, maxima
end

function certified_prefix_limit(reference, candidate, minimum_nstates)
    maximum_limit = min(length(reference), length(candidate)) - 1
    minimum_nstates <= maximum_limit ||
        error("caches have no oversolve tail above the requested minimum prefix")
    for limit in minimum_nstates:maximum_limit
        reference_gap = reference[limit + 1].energy - reference[limit].energy
        candidate_gap = candidate[limit + 1].energy - candidate[limit].energy
        joint_gap = min(reference[limit + 1].energy,
                        candidate[limit + 1].energy) -
            max(reference[limit].energy, candidate[limit].energy)
        if isfinite(reference_gap) && isfinite(candidate_gap) && isfinite(joint_gap) &&
                reference_gap > ENERGY_CLUSTER_TOL &&
                candidate_gap > ENERGY_CLUSTER_TOL &&
                joint_gap > ENERGY_CLUSTER_TOL
            return limit, reference_gap, candidate_gap, joint_gap
        end
    end
    error("no common complete energy-cluster boundary exists at or above " *
          "$minimum_nstates within the loaded oversolve tails")
end

function compare(reference_levels, candidate_levels, minimum_compare_nstates)
    reference_full = sorted_levels(reference_levels)
    candidate_full = sorted_levels(candidate_levels)
    compare_nstates, reference_boundary_gap, candidate_boundary_gap,
        joint_boundary_gap = certified_prefix_limit(reference_full, candidate_full,
            minimum_compare_nstates)
    reference = reference_full[1:compare_nstates]
    candidate = candidate_full[1:compare_nstates]
    clusters = joint_energy_clusters(reference, candidate)
    reference_gaps, candidate_gaps = adjacent_gaps(reference), adjacent_gaps(candidate)
    union_energies = sort(vcat(Float64[row.energy for row in reference],
        Float64[row.energy for row in candidate]))
    union_gaps = Float64[union_energies[index] - union_energies[index - 1]
        for index in 2:length(union_energies)]
    reports = Vector{Dict{String,Any}}()
    failures = String[]
    excluded_tail = Dict{String,Any}[
        Dict(
            "origin" => "both-oversolve",
            "reason" => "boundary-certifying-tail",
            "reference_dimension" => length(reference_full) - compare_nstates,
            "candidate_dimension" => length(candidate_full) - compare_nstates,
            "reference_boundary_gap" => reference_boundary_gap,
            "candidate_boundary_gap" => candidate_boundary_gap,
        )
    ]
    tail_started = false
    max_spectrum, max_l2, max_c2, max_sine = 0.0, 0.0, 0.0, 0.0
    for (index, members) in enumerate(clusters)
        rindices = sort([row.index for row in members if row.origin == :reference])
        cindices = sort([row.index for row in members if row.origin == :candidate])
        if isempty(rindices) || isempty(cindices)
            tail_started = true
            origin = isempty(rindices) ? "candidate" : "reference"
            expected_origin = length(candidate) > length(reference) ? "candidate" : "reference"
            length(candidate) != length(reference) && origin == expected_origin ||
                error("joint cluster $index is one-sided before a valid oversolve tail")
            push!(excluded_tail, Dict(
                "joint_cluster_index" => index,
                "origin" => origin,
                "dimension" => length(members),
                "min_energy" => first(members).energy,
                "max_energy" => last(members).energy,
            ))
            continue
        end
        tail_started && error("shared energy cluster appears after a one-sided oversolve tail")
        reference_at_cutoff = last(rindices) == length(reference)
        candidate_at_cutoff = last(cindices) == length(candidate)
        if length(rindices) != length(cindices)
            valid_reference_cut = length(reference) < length(candidate) && reference_at_cutoff &&
                length(rindices) < length(cindices)
            valid_candidate_cut = length(candidate) < length(reference) && candidate_at_cutoff &&
                length(cindices) < length(rindices)
            valid_reference_cut || valid_candidate_cut ||
                error("joint cluster $index dimension mismatch away from the shorter-cache cutoff " *
                    "(reference=$(length(rindices)), candidate=$(length(cindices)))")
            tail_started = true
            push!(excluded_tail, Dict(
                "joint_cluster_index" => index,
                "origin" => valid_reference_cut ? "reference-cutoff" : "candidate-cutoff",
                "reason" => "cutoff-straddling-energy-cluster",
                "reference_dimension" => length(rindices),
                "candidate_dimension" => length(cindices),
                "min_energy" => first(members).energy,
                "max_energy" => last(members).energy,
            ))
            continue
        end
        rcluster, ccluster = reference[rindices], candidate[cindices]
        spectral = maximum(abs.(Float64[row.energy for row in rcluster] .-
            Float64[row.energy for row in ccluster]))
        spectral <= SPECTRUM_TOL || error("cluster $index spectral mismatch: $spectral")
        label_l2, label_c2, pairs = match_labels(rcluster, ccluster)
        label_reports = Dict{String,Any}[]
        sine = 0.0
        for (label_index, block) in enumerate(joint_label_blocks(rcluster, ccluster, pairs))
            rblock = rcluster[[pair[1] for pair in block]]
            cblock = ccluster[[pair[2] for pair in block]]
            metrics = subspace_metrics(rblock, cblock)
            sine = max(sine, metrics.max_sin_principal_angle)
            push!(label_reports, Dict(
                "index" => label_index, "dimension" => length(block),
                "reference_count" => length(rblock), "candidate_count" => length(cblock),
                "ell" => Int(first(rblock).ell),
                "reference_l2_interval" => Float64[minimum(row.l2 for row in rblock),
                    maximum(row.l2 for row in rblock)],
                "reference_c2_interval" => Float64[minimum(row.c2 for row in rblock),
                    maximum(row.c2 for row in rblock)],
                "candidate_l2_interval" => Float64[minimum(row.l2 for row in cblock),
                    maximum(row.l2 for row in cblock)],
                "candidate_c2_interval" => Float64[minimum(row.c2 for row in cblock),
                    maximum(row.c2 for row in cblock)],
                "principal_singular_values" => Float64.(metrics.singular_values),
                "max_sin_principal_angle" => metrics.max_sin_principal_angle,
                "projector_operator_norm" => metrics.projector_operator_norm,
                "projector_frobenius_norm" => metrics.projector_frobenius_norm,
                "union_rank" => metrics.union_rank,
                "union_rank_tolerance" => metrics.union_rank_tolerance,
            ))
            if metrics.max_sin_principal_angle > PRINCIPAL_SINE_TOL ||
                    metrics.union_rank != length(block)
                push!(failures, "cluster $index label block $label_index principal-angle sine " *
                    "$(metrics.max_sin_principal_angle), union rank $(metrics.union_rank), " *
                    "expected rank $(length(block))")
            end
        end
        max_spectrum, max_l2, max_c2, max_sine = max(max_spectrum, spectral),
            max(max_l2, label_l2), max(max_c2, label_c2), max(max_sine, sine)
        rgaps, cgaps = boundary_gaps(reference, rindices), boundary_gaps(candidate, cindices)
        cluster_report = Dict{String,Any}(
            "index" => index,
            "dimension" => length(rindices),
            "union_min_energy" => first(members).energy,
            "union_max_energy" => last(members).energy,
            "union_energy_diameter" => last(members).energy - first(members).energy,
            "union_member_count" => length(members),
            "reference_first" => first(rindices), "reference_last" => last(rindices),
            "candidate_first" => first(cindices), "candidate_last" => last(cindices),
            "reference_energy_interval" => [first(rcluster).energy, last(rcluster).energy],
            "candidate_energy_interval" => [first(ccluster).energy, last(ccluster).energy],
            "reference_left_gap_exists" => rgaps.left_exists,
            "reference_left_gap" => rgaps.left,
            "reference_right_gap_exists" => rgaps.right_exists,
            "reference_right_gap" => rgaps.right,
            "candidate_left_gap_exists" => cgaps.left_exists,
            "candidate_left_gap" => cgaps.left,
            "candidate_right_gap_exists" => cgaps.right_exists,
            "candidate_right_gap" => cgaps.right,
            "max_spectrum_difference" => spectral,
            "max_label_l2_difference" => label_l2,
            "max_label_c2_difference" => label_c2,
            "max_sin_principal_angle" => sine,
            "label_blocks" => label_reports,
        )
        push!(reports, cluster_report)
    end
    isempty(reports) && error("no complete common energy cluster is available for comparison")
    accepted_complete_state_count = sum(report["dimension"] for report in reports)
    accepted_complete_state_count == compare_nstates ||
        error("comparison accepted $accepted_complete_state_count states, expected $compare_nstates")
    return Dict(
        "cluster_count" => length(reports), "clusters" => reports,
        "max_spectrum_difference" => max_spectrum,
        "max_label_l2_difference" => max_l2,
        "max_label_c2_difference" => max_c2,
        "max_sin_principal_angle" => max_sine,
        "reference_adjacent_energy_gaps" => reference_gaps,
        "candidate_adjacent_energy_gaps" => candidate_gaps,
        "union_adjacent_energy_gaps" => union_gaps,
        "reference_state_count" => length(reference),
        "candidate_state_count" => length(candidate),
        "comparison_state_limit_requested" => minimum_compare_nstates,
        "comparison_state_limit" => compare_nstates,
        "comparison_state_limit_extension" => compare_nstates - minimum_compare_nstates,
        "accepted_complete_state_count" => accepted_complete_state_count,
        "prefix_completeness_proven" => true,
        "reference_prefix_boundary_gap" => reference_boundary_gap,
        "candidate_prefix_boundary_gap" => candidate_boundary_gap,
        "joint_prefix_boundary_gap" => joint_boundary_gap,
        "excluded_oversolve_tail" => excluded_tail,
        "cutoff_rule" => "first-common-complete-boundary-at-or-above-request-with-oversolve",
        "subspace_passed" => isempty(failures),
        "subspace_failures" => failures,
    )
end

function publish_toml(path, report)
    directory = dirname(path)
    isdir(directory) || mkpath(directory)
    temporary, io = mktemp(directory; cleanup=false)
    try
        TOML.print(io, report; sorted=true)
        println(io)
        close(io)
        Base.Filesystem.hardlink(temporary, path)
        marker_temporary, marker_io = mktemp(directory; cleanup=false)
        try
            digest = open(data -> bytes2hex(sha256(data)), path, "r")
            println(marker_io, digest)
            close(marker_io)
            Base.Filesystem.hardlink(marker_temporary, path * ".complete.sha256")
        finally
            isopen(marker_io) && close(marker_io)
            isfile(marker_temporary) && rm(marker_temporary)
        end
    finally
        isopen(io) && close(io)
        isfile(temporary) && rm(temporary)
    end
end

function main(args=ARGS)
    reference_root, candidate_root, nm, output, reference_nstates, candidate_nstates,
        compare_nstates = parse_args(args)
    report = Dict{String,Any}(
        "schema" => SUBSPACE_SCHEMA,
        "kind" => "o5-fitzpatrick-n67-cold-cache-subspace-comparison",
        "physical_accepted" => false,
        "nm" => nm, "sector" => SUBSPACE_SECTOR,
        "reference_cache" => reference_root, "candidate_cache" => candidate_root,
        "reference_state_count_expected" => reference_nstates,
        "candidate_state_count_expected" => candidate_nstates,
        "comparison_state_limit_requested" => compare_nstates,
        "energy_cluster_tolerance" => ENERGY_CLUSTER_TOL,
        "energy_cluster_tolerance_source" => "immutable-snapshot-repair-contract",
        "energy_cluster_rule" => "joint-full-diameter-from-cluster-minimum",
        "spectrum_tolerance" => SPECTRUM_TOL,
        "label_tolerance" => LABEL_TOL,
        "principal_sine_tolerance" => PRINCIPAL_SINE_TOL,
        "residual_tolerance" => RESIDUAL_TOL,
        "canonical_num_th" => 1,
        "passed" => false,
    )
    try
        workspace, sector, point = sector_context(nm)
        reference, reference_diag, reference_path = checked_load(reference_root,
            workspace, sector, point, reference_nstates)
        candidate, candidate_diag, candidate_path = checked_load(candidate_root,
            workspace, sector, point, candidate_nstates)
        report["reference_entry"] = reference_path
        report["candidate_entry"] = candidate_path
        report["basis_dimension"] = Int(sector.basis.dim)
        report["reference_stored_residual_maxima"] = residual_summary(reference, "reference")
        report["candidate_stored_residual_maxima"] = residual_summary(candidate, "candidate")
        report["reference_diagnostics"] = Dict(string(k) => v for (k, v) in pairs(reference_diag)
            if v isa Union{Bool,Integer,AbstractFloat,AbstractString})
        report["candidate_diagnostics"] = Dict(string(k) => v for (k, v) in pairs(candidate_diag)
            if v isa Union{Bool,Integer,AbstractFloat,AbstractString})
        report["reference_energy_cluster_tolerance_source"] =
            check_declared_cluster_tolerance(reference_diag, "reference")
        report["candidate_energy_cluster_tolerance_source"] =
            check_declared_cluster_tolerance(candidate_diag, "candidate")
        h_terms = SimplifyTerms(workspace.density_terms - DEFAULT_U1 * workspace.gradient_terms +
            DEFAULT_H1 * workspace.field_terms)
        hmat = OpMat(Operator(sector.basis, h_terms); num_th=1, disp_std=false)
        reference, reference_canonical_h = canonicalize_h(reference, hmat)
        candidate, candidate_canonical_h = canonicalize_h(candidate, hmat)
        hmat = nothing
        GC.gc()
        l2mat = OpMat(Operator(sector.basis, workspace.l2_terms); num_th=1, disp_std=false)
        reference, reference_canonical_l2 = canonicalize_l2(reference, l2mat)
        candidate, candidate_canonical_l2 = canonicalize_l2(candidate, l2mat)
        l2mat = nothing
        GC.gc()
        c2mat = OpMat(Operator(sector.basis, workspace.c2_terms); num_th=1, disp_std=false)
        reference, reference_canonical_c2 = canonicalize_c2(reference, c2mat)
        candidate, candidate_canonical_c2 = canonicalize_c2(candidate, c2mat)
        c2mat = nothing
        GC.gc()
        report["reference_canonical_h"] = reference_canonical_h
        report["candidate_canonical_h"] = candidate_canonical_h
        report["reference_canonical_l2"] = reference_canonical_l2
        report["candidate_canonical_l2"] = candidate_canonical_l2
        report["reference_canonical_c2"] = reference_canonical_c2
        report["candidate_canonical_c2"] = candidate_canonical_c2
        # The requested count is a minimum.  If it cuts a degenerate
        # multiplet, use the oversolve tail to select the first common complete
        # cluster boundary above it; never loosen the cluster tolerance.
        merge!(report, compare(reference, candidate, compare_nstates))
        report["reference_loaded_state_count"] = length(reference)
        report["candidate_loaded_state_count"] = length(candidate)
        report["passed"] = report["subspace_passed"]
        report["passed"] || (report["error"] = join(report["subspace_failures"], "; "))
    catch err
        report["error"] = sprint(showerror, err, catch_backtrace())
    end
    publish_toml(output, report)
    report["passed"] || error("subspace comparison failed; see $output")
    println("subspace comparison passed: $output")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
