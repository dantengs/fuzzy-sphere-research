# Arena buffers for the exact-L assembly hot path (O5 root-layer memory work).
#
# One ColumnArena per worker, owned by the Orbit and reused across column
# blocks and across operator assemblies. Workers own disjoint arenas and
# disjoint column blocks, so the hot path needs no locks. The kernel appends
# canonical CSC content (ascending rows per column, duplicates summed,
# |v|>1e-13 kept) directly, replacing the previous triplet-vector +
# per-block sparse()+droptol! pipeline while preserving its output.

mutable struct ColumnArena
    rows::Vector{Int}          # canonical rowval content (column-major append)
    vals::Vector{ComplexF64}   # canonical nzval content
    filled::Int                # valid entries in rows/vals
    crows::Vector{Int}         # per-column scratch rows (concatenated ascending runs)
    cvals::Vector{ComplexF64}  # per-column scratch values
    runstart::Vector{Int}      # scratch run boundaries (one run per contributing channel)
    runend::Vector{Int}
    heads::Vector{Int}         # k-way merge cursors
end

ColumnArena() = ColumnArena(Int[], ComplexF64[], 0, Int[], ComplexF64[], Int[], Int[], Int[])

# Amortized O(1) slot reservation: after warmup the arena keeps steady-state
# capacity and the hot loop performs no GC allocation at all.
@inline function _arena_grow!(buf::Vector, base::Int)
    resize!(buf, max(2 * length(buf), base))
    return buf
end

# Per-worker arena pool hanging off the Orbit (one ExactLContext <=> one
# Orbit). Grown serially before any worker starts; afterwards each worker
# only touches its own entry. Not safe for concurrent assemblies sharing one
# Orbit, which the ExactLContext caches already rule out.
function worker_arenas!(orb, workers::Int)
    pool = orb.arenas
    while length(pool) < workers
        push!(pool, ColumnArena())
    end
    return pool
end

# Materialize SparseMatrixCSC from arena content covering global columns
# firstcol:firstcol+n-1, stored contiguously from arena position astart.
function _arena_to_csc(arena::ColumnArena, colcounts, m, n, firstcol, astart)
    colptr = Vector{Int}(undef, n + 1)
    colptr[1] = 1
    @inbounds for i in 1:n
        colptr[i+1] = colptr[i] + colcounts[firstcol+i-1]
    end
    total = colptr[n+1] - 1
    rowval = Vector{Int}(undef, total)
    nzval = Vector{ComplexF64}(undef, total)
    copyto!(rowval, 1, arena.rows, astart, total)
    copyto!(nzval, 1, arena.vals, astart, total)
    SparseMatrixCSC(m, n, colptr, rowval, nzval)
end
