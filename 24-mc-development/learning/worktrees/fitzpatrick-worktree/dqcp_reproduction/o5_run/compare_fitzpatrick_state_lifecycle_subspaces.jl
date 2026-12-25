#!/usr/bin/env julia

# Read-only, fail-closed full-point lifecycle comparator.  A cache may choose
# arbitrary columns inside a degenerate eigenspace, so this intentionally
# compares labelled subspaces (never individual eigenvector columns).

const ACTIVE_PROJECT_FILE = Base.active_project()
ACTIVE_PROJECT_FILE === nothing && error("an explicit snapshot --project is required")
const ACTIVE_PROJECT_DIR = dirname(ACTIVE_PROJECT_FILE)
const REFERENCE_GENERATOR = abspath(strip(get(ENV, "FITZPATRICK_REFERENCE_GENERATOR",
    joinpath(ACTIVE_PROJECT_DIR, "o5_run", "o5_fitzpatrick_generator.jl"))))
const CANDIDATE_GENERATOR = abspath(strip(get(ENV, "FITZPATRICK_CANDIDATE_GENERATOR",
    joinpath(ACTIVE_PROJECT_DIR, "o5_run", "o5_fitzpatrick_generator.jl"))))
isfile(REFERENCE_GENERATOR) || error("missing reference generator: $REFERENCE_GENERATOR")
isfile(CANDIDATE_GENERATOR) || error("missing candidate generator: $CANDIDATE_GENERATOR")

# Cache provenance includes the generator and hot-start sources.  Load each
# cache through the source tree that produced it instead of weakening that
# identity check merely to make a cross-version comparison possible.
module ReferenceRuntime
include(Main.REFERENCE_GENERATOR)
end

module CandidateRuntime
include(Main.CANDIDATE_GENERATOR)
end

using LinearAlgebra
using SHA
using TOML

const LIFECYCLE_SCHEMA = 1
const LIFECYCLE_EIG_TOL = 1e-8
const ENERGY_CLUSTER_TOL = max(1e-11, min(1e-8, 0.1 * LIFECYCLE_EIG_TOL))
const SPECTRUM_TOL = ENERGY_CLUSTER_TOL
const LABEL_TOL = 1e-7
const PRINCIPAL_SINE_TOL = 1e-6
const RESIDUAL_TOL = 1e-5
const GRAM_DEFECT_TOL = 1e-6
const LIFECYCLE_POINT = (u1=0.197, h1=-0.0985)

# (q1, q2, parity, ry, exact requested state count).  Do not silently accept
# a nearby lifecycle count: the cache identity contains the requested count.
const SECTOR_SPECS = Dict(
    "00p" => (q1=0, q2=0, parity=0, ry=1, count=24),
    "00m" => (q1=0, q2=0, parity=0, ry=-1, count=64),
    "10p" => (q1=1, q2=0, parity=1, ry=1, count=24),
    "10m" => (q1=1, q2=0, parity=1, ry=-1, count=48),
    "20p" => (q1=2, q2=0, parity=0, ry=1, count=24),
    "20m" => (q1=2, q2=0, parity=0, ry=-1, count=48),
    "11m" => (q1=1, q2=1, parity=0, ry=-1, count=24),
)

function usage()
    error("usage: compare_fitzpatrick_state_lifecycle_subspaces.jl REFERENCE_CACHE CANDIDATE_CACHE N SECTOR_TAG STATE_COUNT OUTPUT.toml")
end

function parse_args(args)
    length(args) == 6 || usage()
    reference, candidate = abspath(args[1]), abspath(args[2])
    nm = tryparse(Int, args[3])
    nm in (6, 7) || error("N must be 6 or 7")
    sector_tag = args[4]
    haskey(SECTOR_SPECS, sector_tag) || error("unsupported sector tag: $sector_tag")
    count = tryparse(Int, args[5])
    count == SECTOR_SPECS[sector_tag].count ||
        error("STATE_COUNT must equal $(SECTOR_SPECS[sector_tag].count) for $sector_tag")
    output = abspath(args[6])
    endswith(lowercase(output), ".toml") || error("OUTPUT must end in .toml")
    ispath(output) && error("refusing to replace existing output: $output")
    ispath(output * ".complete.sha256") &&
        error("refusing to replace existing completion marker: $(output).complete.sha256")
    return reference, candidate, nm, sector_tag, count, output
end

function sector_context(runtime, nm, spec)
    runtime.FuzzifiED.NumThreads = 1
    workspace = runtime.build_workspace(nm; sector_mode=:highest,
        highest_weights=((spec.q1, spec.q2, spec.parity),),
        materialize_observables=false)
    sector = runtime.find_sector(workspace, spec.q1, spec.q2, spec.parity, spec.ry)
    return workspace, sector, LIFECYCLE_POINT
end

function checked_load(runtime, cache_root, workspace, sector, point, count)
    isdir(cache_root) || error("cache root is not a directory: $cache_root")
    opts = (nstates=count, eig_tol=LIFECYCLE_EIG_TOL, ncv=0)
    path = runtime.fitz_eigencache_path(cache_root, workspace, sector, point; opts...)
    loaded = runtime.load_fitz_eigencache(path, workspace, sector, point; opts...)
    loaded === nothing && error("missing completed exact cache entry: $path")
    levels, diagnostics = loaded
    length(levels) == count || error("state-count mismatch in $cache_root")
    hasproperty(diagnostics, :state_count) && diagnostics.state_count == count ||
        error("cache diagnostics have wrong state_count in $cache_root")
    hasproperty(diagnostics, :basis_dimension) && diagnostics.basis_dimension == sector.basis.dim ||
        error("cache diagnostics have wrong basis_dimension in $cache_root")
    return levels, diagnostics, path
end

function sorted_levels(levels)
    order = sortperm(1:length(levels); alg=MergeSort,
        by=i -> (levels[i].energy, levels[i].ell, levels[i].l2, levels[i].c2))
    return levels[order]
end

function residual_summary(levels, name)
    maxima = Dict{String,Float64}()
    for key in (:h_residual, :l2_residual, :c2_residual)
        values = Float64[getproperty(row, key) for row in levels]
        all(value -> isfinite(value) && 0 <= value <= RESIDUAL_TOL, values) ||
            error("$name has invalid/excessive $key")
        maxima[string(key)] = maximum(values)
    end
    return maxima
end

"""Map candidate coordinates into the reference basis gauge.

The cache basis identity is deliberately invariant under basis-group
permutations and one common phase per group.  Raw coordinate vectors from two
independent workspace builds therefore cannot be compared before applying that
permutation and phase convention.
"""
function basis_coordinate_alignment(reference_basis, candidate_basis)
    function canonical_groups(basis)
        result = Dict{Int64,Tuple{Int,ComplexF64}}()
        for group in 1:Int(basis.dim)
            representative = 0
            representative_conf = typemax(Int64)
            for member in 1:Int(basis.grsz[group])
                id = Int(basis.grel[member, group])
                conf = Int64(basis.cfs.conf[id])
                if conf < representative_conf
                    representative = id
                    representative_conf = conf
                end
            end
            representative > 0 || error("empty basis group $group")
            haskey(result, representative_conf) &&
                error("duplicate canonical configuration $representative_conf")
            result[representative_conf] =
                (group, ComplexF64(basis.cffac[representative]))
        end
        return result
    end

    reference = canonical_groups(reference_basis)
    candidate = canonical_groups(candidate_basis)
    Set(keys(reference)) == Set(keys(candidate)) ||
        error("reference and candidate canonical basis groups differ")
    dim = length(reference)
    candidate_index = Vector{Int}(undef, dim)
    factor = Vector{ComplexF64}(undef, dim)
    for (configuration, (reference_group, reference_coefficient)) in reference
        candidate_group, candidate_coefficient = candidate[configuration]
        candidate_index[reference_group] = candidate_group
        factor[reference_group] = candidate_coefficient / reference_coefficient
    end
    sort(candidate_index) == collect(1:dim) || error("basis alignment is not a permutation")
    phase_norm_defect = maximum(abs.(abs.(factor) .- 1))
    phase_norm_defect <= 2e-12 || error("basis alignment contains a non-unit phase")
    return (
        candidate_index_for_reference=candidate_index,
        factor=factor,
        moved_coordinate_count=count(index -> candidate_index[index] != index, 1:dim),
        max_phase_norm_defect=phase_norm_defect,
    )
end

function align_candidate_levels(levels, alignment)
    return [merge(row, (state=alignment.factor .* ComplexF64.(
        row.state[alignment.candidate_index_for_reference]),)) for row in levels]
end

"""A joint partition whose diameter is measured from each cluster minimum."""
function joint_energy_clusters(reference, candidate)
    tagged = [(energy=Float64(row.energy), origin=:reference, index=index)
        for (index, row) in enumerate(reference)]
    append!(tagged, [(energy=Float64(row.energy), origin=:candidate, index=index)
        for (index, row) in enumerate(candidate)])
    all(row -> isfinite(row.energy), tagged) || error("nonfinite canonical energy")
    sort!(tagged; by=row -> (row.energy, row.origin, row.index), alg=MergeSort)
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

function match_labels(reference, candidate)
    length(reference) == length(candidate) || error("cluster dimensions differ")
    consumed, pairs = falses(length(candidate)), Tuple{Int,Int}[]
    max_l2, max_c2 = 0.0, 0.0
    for (ri, row) in enumerate(reference)
        best, distance = 0, Inf
        for (ci, other) in enumerate(candidate)
            (!consumed[ci] && row.ell == other.ell) || continue
            dl2, dc2 = abs(row.l2 - other.l2), abs(row.c2 - other.c2)
            dl2 <= LABEL_TOL && dc2 <= LABEL_TOL || continue
            if max(dl2, dc2) < distance
                best, distance = ci, max(dl2, dc2)
            end
        end
        best != 0 || error("unmatched ell/L2/C2 label $(label_tuple(row))")
        consumed[best] = true; push!(pairs, (ri, best))
        max_l2 = max(max_l2, abs(row.l2 - candidate[best].l2))
        max_c2 = max(max_c2, abs(row.c2 - candidate[best].c2))
    end
    all(consumed) || error("candidate has an unmatched ell/L2/C2 label")
    return max_l2, max_c2, pairs
end

function gram_metrics(levels)
    vectors = hcat((Vector{eltype(row.state)}(row.state) for row in levels)...)
    defect = adjoint(vectors) * vectors - I
    operator, frobenius = opnorm(defect), norm(defect)
    all(isfinite, defect) || error("nonfinite Gram defect")
    return (operator_norm=operator, frobenius_norm=frobenius, dimension=length(levels))
end

function subspace_metrics(reference, candidate)
    qref = qr(hcat((Vector{eltype(row.state)}(row.state) for row in reference)...)).Q[:, 1:length(reference)]
    qcand = qr(hcat((Vector{eltype(row.state)}(row.state) for row in candidate)...)).Q[:, 1:length(candidate)]
    singular = svdvals(adjoint(qref) * qcand)
    all(value -> isfinite(value) && 0 <= value <= 1 + 1e-10, singular) ||
        error("invalid principal-angle singular values")
    clipped = clamp.(singular, 0.0, 1.0)
    sine = sqrt(max(0.0, 1.0 - minimum(clipped)^2))
    joined_singular = svdvals(hcat(qref, qcand))
    rank_tolerance = PRINCIPAL_SINE_TOL * maximum(joined_singular)
    return (singular_values=singular, max_sin_principal_angle=sine,
        projector_operator_norm=sine,
        projector_frobenius_norm=sqrt(max(0.0, 2 * sum(1 .- clipped.^2))),
        union_rank=count(value -> value > rank_tolerance, joined_singular),
        union_rank_tolerance=rank_tolerance)
end

function label_blocks(reference, pairs)
    ordered = sort(pairs; alg=MergeSort, by=pair -> begin
        row = reference[pair[1]]; (Int(row.ell), Float64(row.l2), Float64(row.c2), pair[1])
    end)
    blocks = Vector{typeof(ordered)}()
    for pair in ordered
        row = reference[pair[1]]
        if isempty(blocks)
            push!(blocks, [pair]); continue
        end
        first_row = reference[first(last(blocks))[1]]
        same = row.ell == first_row.ell && abs(row.l2 - first_row.l2) <= LABEL_TOL &&
            abs(row.c2 - first_row.c2) <= LABEL_TOL
        same ? push!(last(blocks), pair) : push!(blocks, [pair])
    end
    return blocks
end

function compare(reference_levels, candidate_levels)
    reference, candidate = sorted_levels(reference_levels), sorted_levels(candidate_levels)
    length(reference) == length(candidate) || error("exact-requested caches have unequal state counts")
    reports, failures = Dict{String,Any}[], String[]
    reference_global, candidate_global = gram_metrics(reference), gram_metrics(candidate)
    for (origin, metrics) in (("reference", reference_global), ("candidate", candidate_global))
        metrics.operator_norm <= GRAM_DEFECT_TOL ||
            push!(failures, "$origin global Gram defect $(metrics.operator_norm) exceeds $GRAM_DEFECT_TOL")
    end
    max_spectrum = max_l2 = max_c2 = max_sine = max_gram = 0.0
    for (index, members) in enumerate(joint_energy_clusters(reference, candidate))
        rindices = sort([row.index for row in members if row.origin == :reference])
        cindices = sort([row.index for row in members if row.origin == :candidate])
        isempty(rindices) && error("joint energy cluster $index is candidate-only")
        isempty(cindices) && error("joint energy cluster $index is reference-only")
        length(rindices) == length(cindices) || error("joint energy cluster $index dimensions differ")
        rcluster, ccluster = reference[rindices], candidate[cindices]
        spectral = maximum(abs.(Float64[row.energy for row in rcluster] .-
            Float64[row.energy for row in ccluster]))
        spectral <= SPECTRUM_TOL || error("cluster $index spectral mismatch: $spectral")
        label_l2, label_c2, pairs = match_labels(rcluster, ccluster)
        block_reports, cluster_sine = Dict{String,Any}[], 0.0
        for (block_index, block) in enumerate(label_blocks(rcluster, pairs))
            rblock = rcluster[[pair[1] for pair in block]]
            cblock = ccluster[[pair[2] for pair in block]]
            metrics, rgram, cgram = subspace_metrics(rblock, cblock), gram_metrics(rblock), gram_metrics(cblock)
            cluster_sine = max(cluster_sine, metrics.max_sin_principal_angle)
            max_gram = max(max_gram, rgram.operator_norm, cgram.operator_norm)
            if metrics.max_sin_principal_angle > PRINCIPAL_SINE_TOL || metrics.union_rank != length(block)
                push!(failures, "cluster $index label block $block_index has principal-angle/rank mismatch")
            end
            rgram.operator_norm <= GRAM_DEFECT_TOL || push!(failures, "reference cluster $index block $block_index Gram defect exceeds tolerance")
            cgram.operator_norm <= GRAM_DEFECT_TOL || push!(failures, "candidate cluster $index block $block_index Gram defect exceeds tolerance")
            push!(block_reports, Dict(
                "index" => block_index, "dimension" => length(block), "ell" => Int(first(rblock).ell),
                "reference_l2_interval" => [minimum(row.l2 for row in rblock), maximum(row.l2 for row in rblock)],
                "candidate_l2_interval" => [minimum(row.l2 for row in cblock), maximum(row.l2 for row in cblock)],
                "reference_c2_interval" => [minimum(row.c2 for row in rblock), maximum(row.c2 for row in rblock)],
                "candidate_c2_interval" => [minimum(row.c2 for row in cblock), maximum(row.c2 for row in cblock)],
                "principal_singular_values" => Float64.(metrics.singular_values),
                "max_sin_principal_angle" => metrics.max_sin_principal_angle,
                "projector_operator_norm" => metrics.projector_operator_norm,
                "projector_frobenius_norm" => metrics.projector_frobenius_norm,
                "union_rank" => metrics.union_rank, "union_rank_tolerance" => metrics.union_rank_tolerance,
                "reference_gram_defect_operator_norm" => rgram.operator_norm,
                "reference_gram_defect_frobenius_norm" => rgram.frobenius_norm,
                "candidate_gram_defect_operator_norm" => cgram.operator_norm,
                "candidate_gram_defect_frobenius_norm" => cgram.frobenius_norm,
            ))
        end
        max_spectrum = max(max_spectrum, spectral); max_l2 = max(max_l2, label_l2)
        max_c2 = max(max_c2, label_c2); max_sine = max(max_sine, cluster_sine)
        push!(reports, Dict(
            "index" => index, "dimension" => length(rindices),
            "union_min_energy" => first(members).energy, "union_max_energy" => last(members).energy,
            "union_energy_diameter" => last(members).energy - first(members).energy,
            "reference_first" => first(rindices), "reference_last" => last(rindices),
            "candidate_first" => first(cindices), "candidate_last" => last(cindices),
            "max_spectrum_difference" => spectral, "max_label_l2_difference" => label_l2,
            "max_label_c2_difference" => label_c2, "max_sin_principal_angle" => cluster_sine,
            "label_blocks" => block_reports,
        ))
    end
    isempty(reports) && error("no energy clusters available for comparison")
    accepted = sum(report["dimension"] for report in reports)
    accepted == length(reference) || error("not every stored state was compared")
    return Dict(
        "cluster_count" => length(reports), "clusters" => reports,
        "reference_loaded_state_count" => length(reference), "candidate_loaded_state_count" => length(candidate),
        "all_stored_states_compared" => true, "accepted_complete_state_count" => accepted,
        "max_spectrum_difference" => max_spectrum, "max_label_l2_difference" => max_l2,
        "max_label_c2_difference" => max_c2, "max_sin_principal_angle" => max_sine,
        "reference_global_gram_defect_operator_norm" => reference_global.operator_norm,
        "reference_global_gram_defect_frobenius_norm" => reference_global.frobenius_norm,
        "candidate_global_gram_defect_operator_norm" => candidate_global.operator_norm,
        "candidate_global_gram_defect_frobenius_norm" => candidate_global.frobenius_norm,
        "max_block_gram_defect_operator_norm" => max_gram,
        "subspace_passed" => isempty(failures), "subspace_failures" => failures,
    )
end

function publish_toml(path, report)
    directory = dirname(path); isdir(directory) || mkpath(directory)
    temporary, io = mktemp(directory; cleanup=false)
    try
        TOML.print(io, report; sorted=true); println(io); close(io)
        Base.Filesystem.hardlink(temporary, path)
        marker_temporary, marker_io = mktemp(directory; cleanup=false)
        try
            println(marker_io, open(data -> bytes2hex(sha256(data)), path, "r")); close(marker_io)
            Base.Filesystem.hardlink(marker_temporary, path * ".complete.sha256")
        finally
            isopen(marker_io) && close(marker_io); isfile(marker_temporary) && rm(marker_temporary)
        end
    finally
        isopen(io) && close(io); isfile(temporary) && rm(temporary)
    end
end

function main(args=ARGS)
    reference_root, candidate_root, nm, sector_tag, count, output = parse_args(args)
    spec = SECTOR_SPECS[sector_tag]
    report = Dict{String,Any}(
        "schema" => LIFECYCLE_SCHEMA, "kind" => "o5-fitzpatrick-state-lifecycle-subspace-comparison",
        "source_comparator" => abspath(@__FILE__),
        "source_reference_generator" => REFERENCE_GENERATOR,
        "source_candidate_generator" => CANDIDATE_GENERATOR,
        "reference_cache" => reference_root, "candidate_cache" => candidate_root,
        "nm" => nm, "sector" => sector_tag, "state_count_expected" => count,
        "point_u1" => LIFECYCLE_POINT.u1, "point_h1" => LIFECYCLE_POINT.h1,
        "eig_tol" => LIFECYCLE_EIG_TOL, "ncv" => 0,
        "label_source" => "source-validated eigencache labels",
        "energy_cluster_tolerance" => ENERGY_CLUSTER_TOL,
        "energy_cluster_rule" => "joint-full-diameter-from-cluster-minimum",
        "spectrum_tolerance" => SPECTRUM_TOL, "label_tolerance" => LABEL_TOL,
        "principal_sine_tolerance" => PRINCIPAL_SINE_TOL, "residual_tolerance" => RESIDUAL_TOL,
        "gram_defect_tolerance" => GRAM_DEFECT_TOL,
        "cutoff_boundary_proven" => false,
        "cutoff_boundary_reason" => "exact-requested-cache-has-no-oversolve-tail",
        "physical_accepted" => false,
        "physical_accepted_reason" => "implementation/subspace-equivalence-only",
        "passed" => false,
    )
    try
        workspace, sector, point = sector_context(ReferenceRuntime, nm, spec)
        candidate_workspace, candidate_sector, candidate_point = sector_context(CandidateRuntime, nm, spec)
        reference_basis = ReferenceRuntime._fitz_ec_basis(sector.basis)
        candidate_basis = CandidateRuntime._fitz_ec_basis(candidate_sector.basis)
        reference_basis.structure_sha256 == candidate_basis.structure_sha256 ||
            error("reference and candidate basis-coordinate identities differ")
        alignment = basis_coordinate_alignment(sector.basis, candidate_sector.basis)
        reference, reference_diag, reference_path = checked_load(
            ReferenceRuntime, reference_root, workspace, sector, point, count)
        candidate, candidate_diag, candidate_path = checked_load(
            CandidateRuntime, candidate_root, candidate_workspace, candidate_sector,
            candidate_point, count)
        candidate = align_candidate_levels(candidate, alignment)
        candidate_workspace = nothing
        candidate_sector = nothing
        GC.gc()
        report["reference_entry"] = reference_path; report["candidate_entry"] = candidate_path
        report["basis_dimension"] = Int(sector.basis.dim)
        report["basis_moved_coordinate_count"] = alignment.moved_coordinate_count
        report["basis_max_phase_norm_defect"] = alignment.max_phase_norm_defect
        report["reference_stored_residual_maxima"] = residual_summary(reference, "reference")
        report["candidate_stored_residual_maxima"] = residual_summary(candidate, "candidate")
        report["reference_diagnostics"] = Dict(string(k) => v for (k, v) in pairs(reference_diag) if v isa Union{Bool,Integer,AbstractFloat,AbstractString})
        report["candidate_diagnostics"] = Dict(string(k) => v for (k, v) in pairs(candidate_diag) if v isa Union{Bool,Integer,AbstractFloat,AbstractString})
        merge!(report, compare(reference, candidate))
        report["passed"] = report["subspace_passed"]
        report["passed"] || (report["error"] = join(report["subspace_failures"], "; "))
    catch err
        report["error"] = sprint(showerror, err, catch_backtrace())
    end
    publish_toml(output, report)
    report["passed"] || error("state lifecycle subspace comparison failed; see $output")
    println("state lifecycle subspace comparison passed: $output")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
