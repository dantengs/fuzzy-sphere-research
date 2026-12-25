# Exact-L memory preflight.  This model is deliberately shape based: it uses
# the same finite channel/layout/group shapes as the builder, then bounds every
# matrix and workspace which can coexist over the context/solve/verify lifetime.

const _EXACT_L_UNMODELLED = (
    "the estimator could not complete its finite shape enumeration",
)

_exact_l_add(a, b) = Base.Checked.checked_add(Int128(a), Int128(b))
_exact_l_mul(a, b) = Base.Checked.checked_mul(Int128(a), Int128(b))
_exact_l_floats(elements) = _exact_l_mul(elements, sizeof(Float64))

function _exact_l_as_int(bytes::Integer, label::AbstractString)
    0 <= bytes <= typemax(Int) || throw(ArgumentError(
        "$label exceeds this process's addressable byte count"))
    Int(bytes)
end

function _exact_l_transition_table_bytes(tower, channels, pandya_count::Int)
    inputs = Dict{Any,Any}()
    for channel in channels, state in (cluster13(channel), cluster24(channel))
        inputs[cluster_key(state)] = state
    end
    elements = Ref(Int128(0))
    matrices = Ref(Int128(0))
    function count_matrix(rows::Integer, columns::Integer)
        rows >= 0 && columns >= 0 || throw(ArgumentError("negative transition matrix shape"))
        elements[] = _exact_l_add(elements[], _exact_l_mul(rows, columns))
        matrices[] = _exact_l_add(matrices[], 1)
        nothing
    end
    for input in values(inputs)
        ma = multiplets(tower, input.na)
        mb = multiplets(tower, input.nb)
        input_dim = input.ma * input.mb
        for (Ja, ma_out) in ma, (Jb, mb_out) in mb
            triangle(Ja, Jb, input.Jc) || continue
            count_matrix(ma_out * mb_out, input_dim)
        end
        for _ in 1:pandya_count
            for (Ja, ma_out) in ma, _ in abs(Ja - input.Jb):2:Ja + input.Jb
                count_matrix(ma_out * input.mb, input_dim)
            end
            for (Jb, mb_out) in mb, _ in abs(input.Ja - Jb):2:input.Ja + Jb
                count_matrix(input.ma * mb_out, input_dim)
            end
        end
        if input.na < tower.N && input.nb < tower.N
            ma_out = multiplets(tower, input.na + 1)
            mb_out = multiplets(tower, input.nb + 1)
            for (Ja, a) in ma_out, (Jb, b) in mb_out, _ in abs(Ja - Jb):2:Ja + Jb
                count_matrix(a * b, input_dim)
            end
        end
        if input.na > 0 && input.nb > 0
            ma_out = multiplets(tower, input.na - 1)
            mb_out = multiplets(tower, input.nb - 1)
            for (Ja, a) in ma_out, (Jb, b) in mb_out, _ in abs(Ja - Jb):2:Ja + Jb
                count_matrix(a * b, input_dim)
            end
        end
    end
    payload = _exact_l_floats(elements[])
    overhead = _exact_l_mul(matrices[], 256) # table entries, keys, and matrix headers
    _exact_l_as_int(_exact_l_add(payload, overhead), "transition-table estimate")
end

function _exact_l_canonical_block_bytes(layouts, groups, pandya_count::Int)
    entries = Int128(0)
    layout_values = collect(Base.values(layouts))
    for output in layout_values, input in layout_values
        ona, onb = output.key[1], output.key[2]
        ina, inb = input.key[1], input.key[2]
        multiplicity = if ona == ina && onb == inb
            1 + 2 * pandya_count
        elseif ona == ina + 1 && onb == inb + 1
            1
        elseif ona == ina - 1 && onb == inb - 1
            1
        else
            0
        end
        multiplicity == 0 && continue
        entries = _exact_l_add(entries,
            _exact_l_mul(_exact_l_mul(output.dim, input.dim), multiplicity))
    end
    payload = _exact_l_floats(entries)
    identity_dims = Set{Int}()
    for group in groups
        push!(identity_dims, group.dim13)
        push!(identity_dims, group.dim24)
    end
    identity_elements = Int128(0)
    for dim in identity_dims
        identity_elements = _exact_l_add(identity_elements, _exact_l_mul(dim, dim))
    end
    payload = _exact_l_add(payload, _exact_l_floats(identity_elements))
    group_count = Int128(length(groups))
    lambda_count = Int128(pandya_count)
    candidate_specs = _exact_l_mul(group_count,
        _exact_l_add(4, _exact_l_mul(group_count,
            _exact_l_add(1, _exact_l_mul(4, lambda_count)))))
    payload = _exact_l_add(payload, _exact_l_mul(candidate_specs, 128))
    _exact_l_as_int(payload, "canonical-block estimate")
end

function _exact_l_shape_metadata_bytes(channels, layouts, groups)
    total = _exact_l_add(Base.summarysize(channels), Base.summarysize(layouts))
    total = _exact_l_add(total, Base.summarysize(groups))
    total = _exact_l_add(total, 1024 + _exact_l_mul(length(channels), 192) +
        _exact_l_mul(length(groups), 512) + _exact_l_mul(length(layouts), 256))
    _exact_l_as_int(total, "sector metadata estimate")
end

function _exact_l_cluster_universe(tower, mult_by_n)
    clusters = ClusterState[]
    by_occupation = Dict{Tuple{Int,Int},Vector{ClusterState}}()
    by_pair_scalar_key = Dict{NTuple{3,Int},Vector{ClusterState}}()
    for na in 0:tower.N, nb in 0:tower.N
        for (Ja, ma) in mult_by_n[na + 1], (Jb, mb) in mult_by_n[nb + 1],
            Jc in abs(Ja - Jb):2:Ja + Jb
            state = ClusterState(na, nb, Ja, Jb, Jc, ma, mb)
            push!(clusters, state)
            push!(get!(by_occupation, (na, nb), ClusterState[]), state)
            push!(get!(by_pair_scalar_key, (na, nb, Jc), ClusterState[]), state)
        end
    end
    clusters, by_occupation, by_pair_scalar_key
end

function _exact_l_tower_cache_bytes(tower, mult_by_n, threads::Int)
    N = tower.N
    clusters, by_occupation, by_pair_scalar_key = _exact_l_cluster_universe(tower, mult_by_n)
    max_cluster_dim = maximum((c.ma * c.mb for c in clusters); init=0)

    # blocks_cache stores every Fock mask once.  The vector/dictionary allowance
    # covers all possible M buckets, including empty or singleton buckets.
    block_entries = Int128(0)
    block_vectors = Int128(0)
    max_block_dim = 0
    max_multiplicity = 0
    for n in 0:N
        block_entries = _exact_l_add(block_entries, binomial(N, n))
        block_vectors = _exact_l_add(block_vectors, n * max(1, N - 1) + 1)
        for (J, multiplicity) in mult_by_n[n + 1]
            max_multiplicity = max(max_multiplicity, multiplicity)
            max_block_dim = max(max_block_dim, blockdim(tower, n, J))
        end
    end
    blocks_bytes = _exact_l_add(_exact_l_mul(block_entries, sizeof(Int)),
        _exact_l_add(_exact_l_mul(block_vectors, 128), _exact_l_mul(N + 1, 128)))

    # Highest-weight and leaf-state cache matrices, by their exact tower shapes.
    hw_elements = Int128(0)
    state_elements = Int128(0)
    state_keys = Int128(0)
    for n in 0:N, (J, multiplicity) in mult_by_n[n + 1]
        hw_elements = _exact_l_add(hw_elements,
            _exact_l_mul(blockdim(tower, n, J), multiplicity))
        for M in -J:2:J
            state_elements = _exact_l_add(state_elements,
                _exact_l_mul(blockdim(tower, n, M), multiplicity))
            state_keys = _exact_l_add(state_keys, 1)
        end
    end
    hw_bytes = _exact_l_add(_exact_l_floats(hw_elements), _exact_l_mul((N + 1) * (N + 1), 128))
    state_bytes = _exact_l_add(_exact_l_floats(state_elements), _exact_l_mul(state_keys, 128))

    # All key/shape combinations are counted, not only the ones selected by one
    # ell. pair_scalar_cache is tower owned; pair-create matrices use global
    # shards and are also bounded over the full finite cluster universe.
    pair_scalar_elements = Int128(0)
    pair_scalar_keys = Int128(0)
    for states in values(by_pair_scalar_key)
        pair_scalar_keys = _exact_l_add(pair_scalar_keys, _exact_l_mul(length(states), length(states)))
        for output in states, input in states
            pair_scalar_elements = _exact_l_add(pair_scalar_elements,
                _exact_l_mul(output.ma * output.mb, input.ma * input.mb))
        end
    end
    pair_create_elements = Int128(0)
    pair_create_keys = Int128(0)
    max_pair_create_elements = Int128(0)
    K = 2 * (N - 1)
    for output in clusters
        output.na > 0 && output.nb > 0 || continue
        for input in get(by_occupation, (output.na - 1, output.nb - 1), ClusterState[])
            triangle(input.Jc, K, output.Jc) || continue
            elements = _exact_l_mul(output.ma * output.mb, input.ma * input.mb)
            pair_create_elements = _exact_l_add(pair_create_elements, elements)
            pair_create_keys = _exact_l_add(pair_create_keys, 1)
            max_pair_create_elements = max(max_pair_create_elements, elements)
        end
    end
    pair_scalar_bytes = _exact_l_add(_exact_l_floats(pair_scalar_elements),
        _exact_l_mul(pair_scalar_keys, 256))
    pair_create_bytes = _exact_l_add(_exact_l_floats(pair_create_elements),
        _exact_l_mul(pair_create_keys, 256))

    # rme_t/rme_c cache entries are bounded by all possible angular labels.
    rme_t_elements = Int128(0)
    rme_t_keys = Int128(0)
    for n in 0:N, _ in 0:N-1,
        (_, mo) in mult_by_n[n + 1], (_, mi) in mult_by_n[n + 1]
        rme_t_elements = _exact_l_add(rme_t_elements, _exact_l_mul(mo, mi))
        rme_t_keys = _exact_l_add(rme_t_keys, 1)
    end
    rme_c_elements = Int128(0)
    rme_c_keys = Int128(0)
    for n in 0:N-1, (_, mo) in mult_by_n[n + 2], (_, mi) in mult_by_n[n + 1]
        rme_c_elements = _exact_l_add(rme_c_elements, _exact_l_mul(mo, mi))
        rme_c_keys = _exact_l_add(rme_c_keys, 1)
    end
    rme_bytes = _exact_l_add(_exact_l_floats(_exact_l_add(rme_t_elements, rme_c_elements)),
        _exact_l_mul(_exact_l_add(rme_t_keys, rme_c_keys), 160))

    # Concurrent cache misses may duplicate temporary SVD/block or pair-create
    # work before a shard publishes its result. Bound one largest miss per Julia
    # worker in addition to the retained finite caches above.
    max_block_dim = max(max_block_dim, maximum((binomial(N, n) for n in 0:N); init=0))
    max_pair_create_elements = max(max_pair_create_elements,
        _exact_l_mul(max_cluster_dim, max_cluster_dim))
    per_worker_elements = _exact_l_add(_exact_l_mul(4,
        _exact_l_mul(max_block_dim, max_block_dim)), max_pair_create_elements)
    cache_work_bytes = _exact_l_floats(_exact_l_mul(max(1, threads), per_worker_elements))

    total = blocks_bytes
    for component in (hw_bytes, state_bytes, pair_scalar_bytes, pair_create_bytes,
                      rme_bytes, cache_work_bytes)
        total = _exact_l_add(total, component)
    end
    (; total_bytes=_exact_l_as_int(total, "tower/cache estimate"),
       components=("tower_blocks_cache" => _exact_l_as_int(blocks_bytes, "blocks cache"),
                   "tower_highest_weight_cache" => _exact_l_as_int(hw_bytes, "highest-weight cache"),
                   "tower_leaf_state_cache" => _exact_l_as_int(state_bytes, "leaf-state cache"),
                   "tower_pair_scalar_cache" => _exact_l_as_int(pair_scalar_bytes, "pair-scalar cache"),
                   "global_pair_create_cache" => _exact_l_as_int(pair_create_bytes, "pair-create cache"),
                   "tower_rme_caches" => _exact_l_as_int(rme_bytes, "RME caches"),
                   "tower_concurrent_cache_work" => _exact_l_as_int(cache_work_bytes, "cache workspace")))
end

function _exact_l_pandya_work_bytes(N::Int, threads::Int)
    n4 = Int128(N)^4
    elements = _exact_l_add(_exact_l_mul(n4, N + 2),
        _exact_l_mul(2 * max(1, threads), Int128(N)^2))
    _exact_l_as_int(_exact_l_floats(elements), "Pandya workspace estimate")
end

# Incremental execution storage only. Contraction.left/right reference the
# sector's canonical matrices; retained_sector accounts for that payload once.
# Reverse transposes, mutable buffers and contraction metadata remain per action.
function _exact_l_hamiltonian_action_bytes(groups, dimension::Int, pandya_count::Int)
    scratch_elements = Int128(0)
    transpose_elements = Int128(0)
    contractions = Int128(0)
    transfer = (1, 1, -1, -1)
    for output in groups, input in groups
        out_occ = output.key[1:4]
        in_occ = input.key[1:4]
        if out_occ == in_occ
            count = 4 * pandya_count
            scratch_elements = _exact_l_add(scratch_elements,
                _exact_l_mul(count, _exact_l_mul(output.dim24, input.dim13)))
            contractions = _exact_l_add(contractions, count)
            if output.key == input.key
                scratch_elements = _exact_l_add(scratch_elements,
                    _exact_l_mul(2, _exact_l_mul(output.dim24, input.dim13)))
                contractions = _exact_l_add(contractions, 2)
            end
        end
        if all(out_occ[j] == in_occ[j] + transfer[j] for j in 1:4)
            scratch_elements = _exact_l_add(scratch_elements,
                _exact_l_add(_exact_l_mul(output.dim24, input.dim13),
                             _exact_l_mul(input.dim24, output.dim13)))
            transpose_elements = _exact_l_add(transpose_elements,
                _exact_l_add(_exact_l_mul(output.dim24, input.dim24),
                             _exact_l_mul(output.dim13, input.dim13)))
            contractions = _exact_l_add(contractions, 2)
        end
    end
    action_elements = _exact_l_add(_exact_l_mul(2, dimension), scratch_elements)
    bytes = _exact_l_add(_exact_l_floats(action_elements), _exact_l_floats(transpose_elements))
    bytes = _exact_l_add(bytes, _exact_l_mul(contractions, 256))
    _exact_l_as_int(bytes, "Hamiltonian action/workspace estimate")
end

function _exact_l_casimir_shape(source_channels, source_groups, tower, two_L::Int,
        q1::Int, q2::Int)
    charges = SO5_CHARGES
    shifts = unique([(charges[f][1] - charges[g][1], charges[f][2] - charges[g][2])
                     for f in 1:4 for g in 1:4])
    positions = (1, 3, 2, 4) # flavour order in the coupled (1,3,2,4) tree
    source_dim = sum(channel_size, source_channels; init=0)
    companion_count = 0
    plan_term_count = Int128(0)
    metadata_bytes = Int128(0)
    factor_bytes = Int128(0)
    arena_elements = Int128(0)
    sum_workspace_elements = Int128(0)
    max_target_dim = source_dim
    components = Pair{String,Int}[]
    for dq in shifts
        entries = [(f, g) for f in 1:4 for g in 1:4
                   if (charges[f][1] - charges[g][1], charges[f][2] - charges[g][2]) == dq]
        isempty(entries) && continue
        # For one charge shift the Casimir Gram rank cannot exceed the number
        # of supported flavour-matrix entries or the ten SO(5) generators.
        rank_bound = min(10, length(entries))
        target_channels, target_dim = four_channels(tower, two_L, q1 + dq[1], q2 + dq[2])
        target_dim > 0 && rank_bound > 0 || continue
        target_layouts = build_cluster_layouts(target_channels)
        target_groups, _ = build_coupled_groups(target_channels, target_layouts)
        companion_count += 1
        max_target_dim = max(max_target_dim, target_dim)
        md = _exact_l_shape_metadata_bytes(target_channels, target_layouts, target_groups)
        metadata_bytes = _exact_l_add(metadata_bytes, md)
        # Lightweight sector/lazy-table/lookup wrappers and owner tuples.
        metadata_bytes = _exact_l_add(metadata_bytes,
            1024 + _exact_l_mul(length(target_groups), 192) +
            _exact_l_mul(length(target_channels), 96))
        target_by_occupation = Dict{NTuple{4,Int},Vector{CoupledGroup}}()
        for group in target_groups
            push!(get!(target_by_occupation, group.key[1:4], CoupledGroup[]), group)
        end
        per_support_factor_elements = Int128(0)
        per_support_scratch_elements = Int128(0)
        per_support_contractions = Int128(0)
        for (f, g) in entries, input in source_groups
            occupation = input.key[1:4]
            expected = ntuple(i -> occupation[i] + (i == positions[f]) - (i == positions[g]), 4)
            for output in get(target_by_occupation, expected, CoupledGroup[])
                per_support_factor_elements = _exact_l_add(per_support_factor_elements,
                    _exact_l_add(_exact_l_mul(output.dim24, input.dim24),
                                 _exact_l_mul(output.dim13, input.dim13)))
                per_support_scratch_elements = _exact_l_add(per_support_scratch_elements,
                    _exact_l_mul(output.dim24, input.dim13))
                per_support_contractions = _exact_l_add(per_support_contractions, 1)
            end
        end
        direction_and_rank = 2 * rank_bound # source->target and target->source plans
        factor_bytes = _exact_l_add(factor_bytes,
            _exact_l_mul(direction_and_rank, _exact_l_floats(per_support_factor_elements)))
        factor_bytes = _exact_l_add(factor_bytes,
            _exact_l_mul(direction_and_rank, _exact_l_mul(per_support_contractions, 160)))
        plan_terms_here = _exact_l_mul(direction_and_rank, length(entries))
        plan_term_count = _exact_l_add(plan_term_count, plan_terms_here)
        arena_elements = _exact_l_add(arena_elements,
            _exact_l_mul(direction_and_rank,
                _exact_l_add(per_support_scratch_elements,
                    _exact_l_mul(length(entries),
                        _exact_l_add(source_dim, target_dim)))))
        # Every ObservableSum has its own bx/by workspace. Each rank creates
        # one forward and one reverse sum, regardless of entry support.
        sum_workspace_elements = _exact_l_add(sum_workspace_elements,
            _exact_l_mul(direction_and_rank, _exact_l_add(source_dim, target_dim)))
    end
    casimir_vector_bytes = _exact_l_mul(2 * sizeof(ComplexF64), max_target_dim + source_dim)
    isometry_action_vector_bytes = _exact_l_mul(4 * sizeof(ComplexF64), source_dim)
    arena_bytes = _exact_l_add(_exact_l_floats(arena_elements),
        _exact_l_add(_exact_l_floats(sum_workspace_elements),
            _exact_l_add(casimir_vector_bytes, isometry_action_vector_bytes)))
    (; companion_count, plan_term_count,
       metadata_bytes=_exact_l_as_int(metadata_bytes, "Casimir companion metadata"),
       factor_bytes=_exact_l_as_int(factor_bytes, "Casimir density factors"),
       workspace_bytes=_exact_l_as_int(arena_bytes, "Casimir action workspace"),
       plan_arena_bytes=_exact_l_as_int(_exact_l_floats(arena_elements), "Casimir plan arenas"),
       sum_workspace_bytes=_exact_l_as_int(_exact_l_floats(sum_workspace_elements), "Casimir sum workspaces"),
       max_target_dim)
end

function _exact_l_isometry_shape(channels, dimension::Int, threads::Int)
    # The four selected involutions generate at most 16 channels per orbit.
    sizes = sort(channel_size.(channels); rev=true)
    orbit_square_sums = Int128[]
    for first_index in 1:16:length(sizes)
        last_index = min(length(sizes), first_index + 15)
        extent = sum(@view sizes[first_index:last_index])
        push!(orbit_square_sums, _exact_l_mul(extent, extent))
    end
    retained_q_elements = sum(orbit_square_sums; init=Int128(0))
    worker_count = min(max(1, threads), length(orbit_square_sums))
    concurrent_orbit_work = sum(sort(orbit_square_sums; rev=true)[1:worker_count]; init=Int128(0))
    isometry_bytes = _exact_l_add(_exact_l_floats(retained_q_elements),
        _exact_l_add(_exact_l_mul(length(channels), 16), _exact_l_mul(length(orbit_square_sums), 512)))
    orbit_work_bytes = _exact_l_floats(_exact_l_mul(10, concurrent_orbit_work))
    max_multprod = maximum((c.m1 * c.m3 * c.m2 * c.m4 for c in channels); init=0)
    generator_elements = _exact_l_mul(4 * length(channels), _exact_l_mul(max_multprod, max_multprod))
    generator_bytes = _exact_l_add(_exact_l_floats(generator_elements),
        _exact_l_mul(4 * length(channels), 128))
    compact_action_vectors = _exact_l_floats(_exact_l_mul(9, dimension)) # 3 CompactActions × (input, output, orbit buffers)
    (; retained_bytes=_exact_l_as_int(isometry_bytes, "orbit isometry estimate"),
       construction_bytes=_exact_l_as_int(_exact_l_add(orbit_work_bytes, generator_bytes), "isometry construction estimate"),
       compact_action_vector_bytes=_exact_l_as_int(compact_action_vectors, "compact action vectors"),
       compact_dimension_upper=dimension)
end

function _exact_l_incomplete(N, two_L, q1, q2, max_states, threads, reason)
    components = Pair{String,Int}["unmodelled_exact_l_arrays_guard_only" => 0]
    (; N, two_L, q1, q2, max_states, threads, complete=false,
       dimension=nothing, casimir_companion_count=nothing,
       casimir_plan_term_count=nothing, peak_phase=:unmodelled,
       peak_bytes=0, phase_components=(), components,
       missing_components=_EXACT_L_UNMODELLED, reason=String(reason), tower=nothing)
end

"""
    exact_l_context_memory_model(N, two_L, q1, q2; max_states=160, threads=Threads.nthreads())

Return a finite shape upper bound for one exact-L context, compact solve, and
full-action verification. `components` describes the single peak phase used by
`admit_slurm_memory`; `phase_components` retains the builder/context/solver/
verification breakdown for the admission record. The returned `tower` is the
same tower used in the shape pass so its bounded caches are reused by build_sector.
"""
function exact_l_context_memory_model(N::Integer, two_L::Integer,
        q1::Integer, q2::Integer; max_states::Integer=160,
        threads::Integer=Threads.nthreads())
    2 <= N <= 15 || throw(ArgumentError("N must be in 2:15 for Int Fock bits"))
    two_L >= 0 && iseven(two_L) || throw(ArgumentError(
        "half-filled four-flavour sectors require nonnegative integer L (even two_L)"))
    max_states > 0 || throw(ArgumentError("max_states must be positive"))
    threads > 0 || throw(ArgumentError("threads must be positive"))
    all(value -> typemin(Int) <= value <= typemax(Int),
        (N, two_L, q1, q2, max_states, threads)) || throw(ArgumentError(
        "exact-L memory model arguments must fit Int"))
    n, l2, charge1, charge2, states, workers = Int(N), Int(two_L), Int(q1), Int(q2), Int(max_states), Int(threads)

    try
        tower = Tower(n)
        mult_by_n = [multiplets(tower, count) for count in 0:n]
        channels, dimension = four_channels(tower, l2, charge1, charge2)
        if dimension == 0
            return (; N=n, two_L=l2, q1=charge1, q2=charge2, max_states=states,
                threads=workers, complete=true, dimension=0,
                compact_dimension_upper=0, empty=true,
                casimir_companion_count=0, casimir_plan_term_count=0,
                solve_workspace_components=(solver_workspace=0,
                    state_labelling_workspace=0, shared_high_water=0),
                verification_components=(state_matrices=0, action_vectors=0,
                    reduction_workspace=0),
                peak_phase=:empty, peak_bytes=0, phase_components=(builder=0,
                    context=0, isometry=0, solver=0, verification=0),
                components=Pair{String,Int}["empty_exact_l_sector" => 0],
                missing_components=(), reason="empty exact-L sector; no large allocation required",
                tower)
        end
        layouts = build_cluster_layouts(channels)
        groups, _ = build_coupled_groups(channels, layouts)
        metadata_bytes = _exact_l_shape_metadata_bytes(channels, layouts, groups)
        pandya_count = n # there are at most N even-rank Pandya channels
        transition_bytes = _exact_l_transition_table_bytes(tower, channels, pandya_count)
        canonical_bytes = _exact_l_canonical_block_bytes(layouts, groups, pandya_count)
        pandya_work_bytes = _exact_l_pandya_work_bytes(n, workers)
        tower_cache = _exact_l_tower_cache_bytes(tower, mult_by_n, workers)
        action_bytes = _exact_l_hamiltonian_action_bytes(groups, dimension, pandya_count)
        casimir = _exact_l_casimir_shape(channels, groups, tower, l2, charge1, charge2)
        isometry = _exact_l_isometry_shape(channels, dimension, workers)

        retained_sector = _exact_l_add(tower_cache.total_bytes,
            _exact_l_add(metadata_bytes, canonical_bytes))
        context_peak = _exact_l_add(retained_sector,
            _exact_l_add(action_bytes,
                _exact_l_add(casimir.metadata_bytes, casimir.factor_bytes)))
        build_transient = max(Int128(pandya_work_bytes),
            _exact_l_add(transition_bytes, canonical_bytes))
        build_peak = _exact_l_add(tower_cache.total_bytes,
            _exact_l_add(metadata_bytes, build_transient))

        maxspace = max(128, 8 * states + 32)
        capacity = min(dimension, maxspace)
        solver_elements = _exact_l_add(
            _exact_l_mul(16, _exact_l_mul(dimension, capacity)),
            _exact_l_mul(64, _exact_l_mul(capacity, capacity)))
        solver_bytes = _exact_l_floats(solver_elements)
        # `labelled` temporarily keeps the cached raw V, its copy, H/C2 action
        # matrices, per-cluster B/HB/CB copies, and rotated block results. Bound
        # those O(Dk) arrays as 15 Float64 planes; eight complex Gram/eigensolve
        # planes plus linear workspace cover its O(k^2) reduction temporaries.
        labelling_states = min(states, isometry.compact_dimension_upper, dimension)
        labelling_state_bytes = _exact_l_floats(_exact_l_mul(15,
            _exact_l_mul(isometry.compact_dimension_upper, labelling_states)))
        labelling_reduction_bytes = _exact_l_add(
            _exact_l_mul(8, _exact_l_mul(_exact_l_mul(labelling_states,
                labelling_states), sizeof(ComplexF64))),
            _exact_l_mul(labelling_states, 4096))
        labelling_workspace_bytes = _exact_l_add(labelling_state_bytes,
            labelling_reduction_bytes)
        solve_workspace_bytes = max(Int128(solver_bytes), labelling_workspace_bytes)
        solve_workspace_components = (
            solver_workspace=_exact_l_as_int(solver_bytes, "solver workspace"),
            state_labelling_workspace=_exact_l_as_int(labelling_workspace_bytes,
                "state labelling workspace"),
            shared_high_water=_exact_l_as_int(solve_workspace_bytes,
                "solver or state labelling workspace"))
        # Verification walks one state column at a time. SpectrumCache retains
        # the raw compact Ritz matrix while labelled states retain their copy;
        # both coexist with the lifted real state matrix. Also count one real H
        # output and complex C2 input/output vectors: 5 Float64 values per row.
        # Four small Gram-matrix equivalents conservatively cover reduction
        # temporaries; scalar residual loops avoid a full-size residual copy.
        verification_states = min(states, isometry.compact_dimension_upper, dimension)
        verification_state_matrices = _exact_l_floats(_exact_l_mul(
            verification_states, _exact_l_add(_exact_l_mul(2,
                isometry.compact_dimension_upper), dimension)))
        verification_action_vectors = _exact_l_floats(_exact_l_mul(5, dimension))
        verification_reduction_workspace = _exact_l_add(
            _exact_l_mul(4, _exact_l_floats(_exact_l_mul(verification_states,
                verification_states))), _exact_l_mul(verification_states, 4096))
        verification_components = (
            state_matrices=_exact_l_as_int(verification_state_matrices,
                "verification state matrices"),
            action_vectors=_exact_l_as_int(verification_action_vectors,
                "verification action vectors"),
            reduction_workspace=_exact_l_as_int(verification_reduction_workspace,
                "verification reductions"))
        verification_bytes = _exact_l_add(verification_state_matrices,
            _exact_l_add(verification_action_vectors, verification_reduction_workspace))
        solver_record_bytes = _exact_l_mul(states, 2048)
        family_action_bytes = _exact_l_mul(4, _exact_l_add(action_bytes,
            isometry.compact_action_vector_bytes))
        isometry_phase = _exact_l_add(context_peak,
            _exact_l_add(isometry.retained_bytes, isometry.construction_bytes))
        solve_peak = _exact_l_add(context_peak,
            _exact_l_add(family_action_bytes,
                _exact_l_add(isometry.retained_bytes,
                    _exact_l_add(casimir.workspace_bytes,
                        _exact_l_add(solve_workspace_bytes, solver_record_bytes)))))
        verify_peak = _exact_l_add(context_peak,
            _exact_l_add(_exact_l_mul(2, _exact_l_add(action_bytes,
                isometry.compact_action_vector_bytes)),
                _exact_l_add(isometry.retained_bytes,
                    _exact_l_add(_exact_l_mul(2, casimir.workspace_bytes),
                        _exact_l_add(verification_bytes, solver_record_bytes)))))

        phases = (builder=_exact_l_as_int(build_peak, "builder peak"),
                  context=_exact_l_as_int(context_peak, "context peak"),
                  isometry=_exact_l_as_int(isometry_phase, "isometry peak"),
                  solver=_exact_l_as_int(solve_peak, "solver peak"),
                  verification=_exact_l_as_int(verify_peak, "verification peak"))
        phase_pairs = [:builder => phases.builder, :context => phases.context,
                       :isometry => phases.isometry, :solver => phases.solver,
                       :verification => phases.verification]
        peak_phase = first(last(sort(phase_pairs; by=last)))
        peak_bytes = maximum(Base.values(phases))

        # Give admit_slurm_memory an additive breakdown of the selected peak;
        # other phases remain separately visible in phase_components.
        selected_components = Pair{String,Int}[]
        if peak_phase == :builder
            append!(selected_components, tower_cache.components)
            push!(selected_components, "builder_sector_metadata" => metadata_bytes)
            if pandya_work_bytes >= transition_bytes + canonical_bytes
                push!(selected_components, "builder_pandya_working_arrays" => pandya_work_bytes)
            else
                push!(selected_components, "builder_transition_tables" => transition_bytes)
                push!(selected_components, "builder_canonical_blocks_and_owner_matrices" => canonical_bytes)
            end
        elseif peak_phase == :context
            append!(selected_components, tower_cache.components)
            push!(selected_components, "retained_sector_metadata" => metadata_bytes)
            push!(selected_components, "retained_hamiltonian_blocks_and_tasks" => canonical_bytes)
            push!(selected_components, "full_hamiltonian_action" => action_bytes)
            push!(selected_components, "casimir_companion_metadata" => casimir.metadata_bytes)
            push!(selected_components, "casimir_persistent_density_factors" => casimir.factor_bytes)
        elseif peak_phase == :isometry
            append!(selected_components, tower_cache.components)
            push!(selected_components, "sector_context" => _exact_l_as_int(_exact_l_add(metadata_bytes,
                canonical_bytes), "sector context"))
            push!(selected_components, "full_hamiltonian_action" => action_bytes)
            push!(selected_components, "casimir_metadata_and_factors" =>
                _exact_l_as_int(_exact_l_add(casimir.metadata_bytes, casimir.factor_bytes), "Casimir context"))
            push!(selected_components, "orbit_isometry_retained" => isometry.retained_bytes)
            push!(selected_components, "orbit_isometry_construction_workspace" => isometry.construction_bytes)
        elseif peak_phase == :solver
            append!(selected_components, tower_cache.components)
            push!(selected_components, "sector_context" => _exact_l_as_int(_exact_l_add(metadata_bytes,
                canonical_bytes), "sector context"))
            push!(selected_components, "full_hamiltonian_action" => action_bytes)
            push!(selected_components, "casimir_metadata_and_factors" =>
                _exact_l_as_int(_exact_l_add(casimir.metadata_bytes, casimir.factor_bytes), "Casimir context"))
            push!(selected_components, "four_compact_family_solver_actions" =>
                _exact_l_as_int(family_action_bytes, "compact action family"))
            push!(selected_components, "orbit_isometry_retained" => isometry.retained_bytes)
            push!(selected_components, "casimir_plan_and_workspace_arenas" => casimir.workspace_bytes)
            push!(selected_components, "solver_or_state_labelling_workspace_high_water" =>
                solve_workspace_components.shared_high_water)
            push!(selected_components, "solver_state_and_record_payload" =>
                _exact_l_as_int(solver_record_bytes, "solver state payload"))
        else
            append!(selected_components, tower_cache.components)
            push!(selected_components, "sector_context" => _exact_l_as_int(_exact_l_add(metadata_bytes,
                canonical_bytes), "sector context"))
            push!(selected_components, "full_hamiltonian_action" => action_bytes)
            push!(selected_components, "casimir_metadata_and_factors" =>
                _exact_l_as_int(_exact_l_add(casimir.metadata_bytes, casimir.factor_bytes), "Casimir context"))
            push!(selected_components, "two_compact_family_actions" =>
                _exact_l_as_int(_exact_l_mul(2, _exact_l_add(action_bytes,
                    isometry.compact_action_vector_bytes)), "compact family actions"))
            push!(selected_components, "orbit_isometry_retained" => isometry.retained_bytes)
            push!(selected_components, "two_casimir_plan_and_workspace_arenas" =>
                _exact_l_as_int(_exact_l_mul(2, casimir.workspace_bytes), "Casimir verification workspaces"))
            push!(selected_components, "compact_and_lifted_verification_state_matrices" =>
                verification_components.state_matrices)
            push!(selected_components, "reusable_full_H_and_complex_C2_action_vectors" =>
                verification_components.action_vectors)
            push!(selected_components, "verification_gram_and_reduction_workspace" =>
                verification_components.reduction_workspace)
            push!(selected_components, "solver_state_and_record_payload" =>
                _exact_l_as_int(solver_record_bytes, "solver state payload"))
        end
        sum(last, selected_components; init=0) == peak_bytes || throw(ArgumentError(
            "selected exact-L peak components do not sum to the phase high-water"))
        (; N=n, two_L=l2, q1=charge1, q2=charge2, max_states=states,
           threads=workers, complete=true, dimension,
           compact_dimension_upper=isometry.compact_dimension_upper,
           casimir_companion_count=casimir.companion_count,
           casimir_plan_term_count=casimir.plan_term_count, peak_phase, peak_bytes,
           phase_components=phases, solve_workspace_components,
           verification_components,
           components=selected_components,
           missing_components=(), reason="finite exact-L lifetime shape bound completed",
           tower)
    catch err
        _exact_l_incomplete(n, l2, charge1, charge2, states, workers,
            "exact-L shape bound could not be completed: $(sprint(showerror, err))")
    end
end
