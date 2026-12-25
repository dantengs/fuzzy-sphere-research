#!/usr/bin/env julia

# Run one charge block (the two Ry sectors sequentially) while sharing its
# expensive Confs object.  It writes the exact same atomic sector/point parts
# as o5_sector_task.jl, so o5_merge_sectors.jl can merge either execution mode.

include(joinpath(@__DIR__, "o5_sector_task.jl"))

function parse_block_cli(args)
    translated = String[]
    block_index = 0
    for arg in args
        if startswith(arg, "--block-index=")
            block_index = parse(Int, split(arg, '='; limit=2)[2])
        else
            push!(translated, arg)
        end
    end
    # Reuse all common validation.  A placeholder sector index is replaced for
    # each sector in the selected block when paths are generated.
    push!(translated, "--sector-index=0")
    common = parse_sector_cli(translated)
    return merge(common, (block_index=block_index,))
end

function print_block_manifest(workspace)
    println("block_index\tq1\tq2\tparity\tsector_indices\try_values")
    global_sector_index = 0
    for (block_index, block) in enumerate(workspace.sector_blocks)
        indices = Int[]
        ry_values = Int[]
        for sector in block.sectors
            global_sector_index += 1
            push!(indices, global_sector_index)
            push!(ry_values, sector.ry)
        end
        println(join((
            block_index, block.q1, block.q2, block.parity,
            join(indices, ':'), join(ry_values, ':'),
        ), '\t'))
    end
end

function threaded_basis(workspace, cfs, sector, num_th)
    if workspace.sector_mode == :highest
        return Basis(cfs, [sector.ry], [workspace.qnf[1]];
                     num_th=num_th, disp_std=false)
    end
    return Basis(
        cfs, [sector.ry, sector.z1, sector.z2, sector.x], workspace.qnf;
        num_th=num_th, disp_std=false,
    )
end

function run_block(opt)
    FuzzifiED.NumThreads = opt.num_th
    LinearAlgebra.BLAS.set_num_threads(1)
    workspace = build_workspace(
        opt.nm;
        sector_mode=opt.sector_mode,
        materialize_sectors=false,
        num_th=opt.num_th,
    )
    if opt.list
        print_block_manifest(workspace)
        return nothing
    end
    1 <= opt.block_index <= length(workspace.sector_blocks) ||
        error("--block-index must be in 1:$(length(workspace.sector_blocks)) for $(opt.sector_mode)")

    all_entries = flattened_sectors(workspace)
    signature = worker_run_signature(workspace, opt)
    block_entries = [
        merge(entry, (sector_index=sector_index,))
        for (sector_index, entry) in enumerate(all_entries)
        if entry.block_index == opt.block_index
    ]
    points = [(u1=u1, h1=h1) for u1 in opt.u_values for h1 in opt.h_values]
    pending = Dict{Int,Vector{Int}}()
    for entry in block_entries
        sector_opt = merge(opt, (sector_index=entry.sector_index,))
        pending[entry.sector_index] = [
            point_index for point_index in eachindex(points)
            if opt.force || !checkpoint_complete(
                sector_opt, point_index, points[point_index], entry, signature
            )
        ]
    end
    if all(isempty, values(pending))
        @printf("block %d: all sector/point checkpoints already complete; nothing to do\n",
            opt.block_index)
        return nothing
    end

    block = workspace.sector_blocks[opt.block_index]
    block_started = time()
    cfs = Confs(
        workspace.no,
        [workspace.ne, 0, block.q1, block.q2, block.parity],
        workspace.qnd;
        num_th=opt.num_th,
        disp_std=false,
    )
    @printf("N_orb=%d block [%d/%d] q=(%d,%d) parity=%d configurations=%d construct=%.2fs\n",
        opt.nm, opt.block_index, length(workspace.sector_blocks),
        block.q1, block.q2, block.parity, cfs.ncf, time() - block_started)

    for entry in block_entries
        sector_index, sector = entry.sector_index, entry.sector
        pending_points = pending[sector_index]
        if isempty(pending_points)
            @printf("  sector %d ry=%+d: fully restored, construction skipped\n",
                sector_index, sector.ry)
            continue
        end
        sector_opt = merge(opt, (sector_index=sector_index,))
        sector_started = time()
        basis = threaded_basis(workspace, cfs, sector, opt.num_th)
        dim = basis.dim
        @printf("  sector %d ry=%+d basis dimension=%d pending=%d/%d\n",
            sector_index, sector.ry, dim, length(pending_points), length(points))

        current_seed = dim > 0 ?
            initial_worker_seed(sector_opt, workspace, basis, sector) : nothing

        for point_index in pending_points
            point = points[point_index]
            point_started = time()
            solver_seed = current_seed === nothing ? nothing : copy(current_seed)
            if solver_seed !== nothing && min(opt.nstates, dim - 2) > 1
                prepare_solver_seed!(
                    solver_seed, workspace, sector, point, opt.seed_noise
                )
            end
            result = if dim > 0
                solve_sector_point_low_memory(
                    workspace, basis, sector, point;
                    nstates=opt.nstates,
                    eig_tol=opt.eig_tol,
                    ncv=opt.ncv,
                    num_th=opt.num_th,
                    initvec=solver_seed,
                )
            else
                (rows=NamedTuple[], ground_state=nothing)
            end
            raw = result.rows
            current_seed = result.ground_state
            if opt.save_ground && current_seed !== nothing
                write_canonical_ground_seed(
                    worker_seed_path(sector_opt, workspace, sector),
                    workspace, sector, point, basis, current_seed,
                )
            end
            csv_path = point_csv_path(sector_opt, point_index)
            done_path = point_done_path(sector_opt, point_index)
            write_sector_part(csv_path, raw, sector_opt, point_index, point)
            write_done_marker(
                done_path, csv_path, sector_opt, point_index, point, entry, raw,
                signature,
            )
            @printf("    point [%d/%d] U1=%.6f h1=%.6f states=%d %.2fs checkpoint=%s\n",
                point_index, length(points), point.u1, point.h1,
                length(raw), time() - point_started, csv_path)
            GC.gc(false)
        end
        @printf("  sector %d released after %.2fs\n",
            sector_index, time() - sector_started)
        GC.gc(false)
    end
    @printf("block %d released after %.2fs\n", opt.block_index, time() - block_started)
    return nothing
end

function block_main(args=ARGS)
    opt = parse_block_cli(args)
    run_block(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && block_main()
