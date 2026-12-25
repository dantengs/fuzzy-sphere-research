# General-N spectrum runner (Tcc_v0.0.1).
#   * one segment-operator library per run: H, C2 and all (sA,sB) pairs share operators;
#   * diagonal blocks (s,s,L) can be solved per segment-exchange parity in half-length space;
#   * every block result is an atomic, checksummed checkpoint; a restart skips finished blocks.
# Physics (H, C2, phase convention, basis) is the frozen Zhou v0.0.5 definition.

function _atomic_save(path, payload)
    ispath(path) && error("refusing to overwrite $path")
    mkpath(dirname(path)); tmp = mktempdir(dirname(path); prefix=".pending-")
    try
        f = joinpath(tmp, "payload.jls"); open(io -> serialize(io, payload), f, "w")
        write(joinpath(tmp, "sha256.txt"), open(io -> bytes2hex(sha256(io)), f) * "\n")
        mv(tmp, path)
    finally
        ispath(tmp) && rm(tmp; recursive=true, force=true)
    end
    path
end

function _checked_load(path)
    f = joinpath(path, "payload.jls")
    strip(read(joinpath(path, "sha256.txt"), String)) == open(io -> bytes2hex(sha256(io)), f) ||
        error("checksum mismatch $path")
    open(deserialize, f)
end

"""Order pairs so that every segment space is released right after its last use."""
function pair_schedule(blocks)
    pairs = unique([(b[1], b[2]) for b in blocks])
    sort!(pairs)
    lastuse = Dict{Int,Int}()
    for (k, (a, b)) in enumerate(pairs); lastuse[a] = k; lastuse[b] = k; end
    pairs, lastuse
end

"""Column chunk so that three D x chunk Float64 work arrays stay within `bytes`."""
post_chunk(D::Int, m::Int, bytes::Integer) = clamp(Int(fld(bytes, 24 * max(D, 1))), 1, max(m, 1))

"""C2 labels and H/C2 residual norms for the columns of `V` (energies `E`) using the block action."""
function block_postprocess(H, C, V::Matrix{Float64}, E::Vector{Float64}; workers::Int=Threads.nthreads(), chunk::Int=size(V, 2))
    m = size(V, 2); D = size(V, 1)
    c2 = zeros(m); rc = zeros(m); rh = zeros(m)
    pH = matvec_plan(H; workers=workers); pC = matvec_plan(C; workers=workers)
    HY = zeros(D, min(chunk, m)); CY = zeros(D, min(chunk, m))
    for c0 in 1:chunk:m
        cols = c0:min(c0 + chunk - 1, m); w = length(cols)
        X = V[:, cols]
        hy = w == size(HY, 2) ? HY : zeros(D, w); cy = w == size(CY, 2) ? CY : zeros(D, w)
        tcc_mul_block!(hy, H, X, pH; workers); tcc_mul_block!(cy, C, X, pC; workers)
        Threads.@threads for k in 1:w
            j = cols[k]; x = view(X, :, k); h = view(hy, :, k); c = view(cy, :, k)
            c2[j] = dot(x, c)
            s1 = 0.0; s2 = 0.0
            @inbounds @simd for i in 1:D
                s1 += (c[i] - c2[j] * x[i])^2; s2 += (h[i] - E[j] * x[i])^2
            end
            rc[j] = sqrt(s1); rh[j] = sqrt(s2)
        end
    end
    c2, rc, rh
end

"""Write checkpoints in a background task (at most one in flight); `async=false` writes inline."""
function save_async!(slot::Ref{Union{Task,Nothing}}, jobs; async::Bool=true)
    slot[] === nothing || wait(slot[])     # rethrows a failed earlier write
    slot[] = nothing
    run() = foreach(((p, x),) -> _atomic_save(p, x), jobs)
    async ? (slot[] = Threads.@spawn run()) : run()
    nothing
end

"""States per exchange parity for a diagonal block: (k_plus, k_minus)."""
function sector_want(parity::AbstractString, k::Int)
    parity == "both" && return (k, k)
    parity == "plus" && return (k, 0)
    parity == "minus" && return (0, k)
    error("parity must be both | plus | minus, got $parity")
end

# Same Krylov dimension rule as FuzzifiED.GetEigensystem (ncv = min(max(2k, k+10), 100)).
krylovdim(k) = min(max(2k, k + 10), 100)

"""Lowest `k` states of a Hermitian action `f` on vectors of length `n` (ordinary Lanczos)."""
function lowest(f, n::Int, k::Int, seed::Int; tol=1e-10, maxiter=500)
    k = min(k, n)
    if n <= 400   # small: exact dense diagonalisation from columns of f
        M = zeros(n, n); e = zeros(n)
        for j in 1:n; fill!(e, 0); e[j] = 1; M[:, j] = f(e); end
        E, V = eigen(Symmetric((M + M') / 2))
        return E[1:k], [V[:, j] for j in 1:k], (converged=k, numops=n, dense=true)
    end
    alg = KrylovKit.Lanczos(krylovdim=min(n, krylovdim(k)), tol=tol, maxiter=maxiter, verbosity=0)
    E, V, info = KrylovKit.eigsolve(f, normalize(randn(MersenneTwister(seed), n)), k, :SR, alg)
    # KrylovKit may return more than k converged pairs; keep exactly the lowest k (deterministic row count).
    o = sortperm(E)[1:min(k, length(E))]
    Float64.(E[o]), [Vector{Float64}(V[i]) for i in o], (converged=info.converged, numops=info.numops, dense=false)
end

"""
    run_spectrum(cfg)

cfg keys: N, g, blocks (vector of (sA,sB,L)), nev, out, segment_checkpoint ("" = build),
exchange (Bool), tol, threads policy (native, tile, workers, action, build_blas, solver_blas),
post_bytes (work-array budget of the batched residual pass), async_io (background checkpoint writes),
parity (both | plus | minus), parity_nev (key => [k_plus, k_minus]), block_nev (key => k).
"""
function run_spectrum(cfg)
    N = cfg["N"]; g = cfg["g"]; out = cfg["out"]; nev = cfg["nev"]; tol = get(cfg, "tol", 1e-10)
    blocks = [Tuple(b) for b in cfg["blocks"]]
    useX = get(cfg, "exchange", true)
    native = get(cfg, "native", 8); action = get(cfg, "action", 64)
    mkpath(out); st = Stage(joinpath(out, "stages.tsv"))
    FuzzifiED.NumThreads = native; BLAS.set_num_threads(get(cfg, "build_blas", 16))
    seg = get(cfg, "segment_checkpoint", "")
    spaces, basis_sha = if isempty(seg)
        own = joinpath(out, "segment_spaces.ckpt")
        # vectors are tied to this exact basis (segment-state gauge is not reproducible between
        # builds), so eig.ckpt records the SHA of the saved basis, not a placeholder.
        isdir(own) || stage!(st, "segment_build") do
            _atomic_save(own, (meta=(N=N, tcc=string(TCC_VERSION)), spaces=build_segment_spaces(N)))
        end
        (_checked_load(own).spaces, strip(read(joinpath(own, "sha256.txt"), String)))
    else
        s = stage!(st, "segment_load") do; load_segment_spaces(seg); end
        (s.spaces, s.sha)
    end
    tpl = stage!(st, "terms") do; hamiltonian_template(N); end
    lib = SegLibrary(builder=Symbol(get(cfg, "builder", "tiled")), tile_width=get(cfg, "tile", 64),
                     workers=get(cfg, "workers", Threads.nthreads()), opmat_threads=native)
    pairs, lastuse = pair_schedule(blocks)
    rows = NamedTuple[]; io_task = Ref{Union{Task,Nothing}}(nothing)
    for (k, (a, b)) in enumerate(pairs)
        mine = [blk for blk in blocks if blk[1] == a && blk[2] == b]
        todo = [blk for blk in mine if !isdir(joinpath(out, "blocks", "s$(a)_s$(b)_L$(blk[3])", "result.ckpt"))]
        if !isempty(todo)
            ss = [spaces[a+1], spaces[b+1]]
            sH, fH = stage!(st, "seg_H_$a$b") do; segops_shared!(lib, ss, tpl.template); end
            sC, fC = stage!(st, "seg_C2_$a$b") do; segops_shared!(lib, ss, tpl.c2); end
            for (_, _, L) in todo
                key = "s$(a)_s$(b)_L$(L)"; dir = joinpath(out, "blocks", key)
                # eig.ckpt without result.ckpt = interrupted before the block completed: redo it
                isdir(joinpath(dir, "eig.ckpt")) && rm(joinpath(dir, "eig.ckpt"); recursive=true)
                cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
                if D == 0
                    _atomic_save(joinpath(dir, "result.ckpt"), (key=key, dim=0, rows=NamedTuple[])); continue
                end
                H = stage!(st, "asm_H_$key"; detail="D=$D") do
                    absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=action), tpl, g), fH); end
                C = stage!(st, "asm_C2_$key"; detail="D=$D") do
                    absorb!(BuildCompOperator(cp, tpl.c2, sC; num_th=action), fC); end
                # v0.1.1: BLAS stays multi-threaded during Lanczos (re-orthogonalisation, Ritz updates).
                # CompOperator/Tcc actions force BLAS=1 internally and restore it afterwards.
                BLAS.set_num_threads(get(cfg, "solver_blas", 16))
                # v0.1.4: production parity selection.  "parity" = both | plus | minus (diagonal
                # blocks); "parity_nev"[key] = [k_plus, k_minus] and "block_nev"[key] = k override nev.
                kblk = get(get(cfg, "block_nev", Dict()), key, nev)
                sectors = if useX && a == b
                    pk = get(get(cfg, "parity_nev", Dict()), key, nothing)
                    want = pk === nothing ? sector_want(get(cfg, "parity", "both"), kblk) : (pk[1], pk[2])
                    perm, sgn = exchange_map(cp)
                    [(sg, ExchangeSector(perm, sgn, sg), k) for (sg, k) in ((1, want[1]), (-1, want[2])) if k > 0]
                else
                    [(0, nothing, kblk)]
                end
                Es = Float64[]; sigs = Int[]; convs = Int[]; ndims = Int[]; vecs = Vector{Float64}[]
                for (sig, x, kk) in sectors
                    n = x === nothing ? D : length(x); n == 0 && continue
                    f = x === nothing ? (v -> *(H, v; num_th=action)) : reduced_action(H, x; num_th=action)
                    E, V, info = stage!(st, "eig_$(key)_x$sig"; detail="n=$n k=$(min(kk,n))") do
                        lowest(f, n, kk, 1000a + 100b + 10L + (sig + 1); tol)
                    end
                    for (i, v) in enumerate(V)
                        push!(vecs, x === nothing ? v : sector_expand!(zeros(D), x, v))
                        push!(Es, E[i]); push!(sigs, sig); push!(convs, info.converged); push!(ndims, n)
                    end
                    V = nothing
                end
                o = sortperm(Es); Es = Es[o]; sigs = sigs[o]; convs = convs[o]; ndims = ndims[o]
                Vm = reduce(hcat, vecs[o]); vecs = nothing
                # v0.1.2: H/C2 residuals and C2 labels with the block (multi-vector) action: the
                # operator data are streamed once per column chunk instead of twice per state.
                c2s, rcs, rhs = stage!(st, "post_$key"; detail="m=$(length(Es))") do
                    block_postprocess(H, C, Vm, Es; workers=action,
                                      chunk=post_chunk(D, length(Es), get(cfg, "post_bytes", 2^31)))
                end
                blockrows = [(energy=Es[i], L=L, sa=a, sb=b, x=sigs[i], c2=c2s[i], rc=rcs[i], rh=rhs[i],
                              norm=norm(view(Vm, :, i)), converged=convs[i], sector_dim=ndims[i]) for i in eachindex(Es)]
                # v0.1.2: checkpoints are written by a background task while the next block is
                # assembled/solved (at most one write in flight; result.ckpt last = block complete).
                save_async!(io_task, [(joinpath(dir, "eig.ckpt"), (key=key, N=N, g=g, dim=D, energy=Es, parity=sigs,
                                                                     vectors=Vm, basis_sha=basis_sha)),
                                      (joinpath(dir, "result.ckpt"), (key=key, dim=D, rows=blockrows))];
                            async=get(cfg, "async_io", true))
                append!(rows, blockrows)
                H = nothing; C = nothing; Vm = nothing; GC.gc(false)
                BLAS.set_num_threads(get(cfg, "build_blas", 16))
            end
        else
            for blk in mine
                append!(rows, _checked_load(joinpath(out, "blocks", "s$(a)_s$(b)_L$(blk[3])", "result.ckpt")).rows)
            end
        end
        for s in (a, b); lastuse[s] == k && release!(lib, spaces[s+1]); end
        GC.gc(true)
    end
    io_task[] === nothing || wait(io_task[])
    sort!(rows; by=r -> r.energy)
    open(joinpath(out, "spectrum.tsv"), "w") do io
        println(io, "energy\tL\tsA\tsB\tX\tC2\tC2_res\tH_res\tconverged\tsector_dim")
        for r in rows
            println(io, join((r.energy, r.L, r.sa, r.sb, r.x, r.c2, r.rc, r.rh, r.converged, r.sector_dim), "\t"))
        end
    end
    (rows=rows, version=string(TCC_VERSION), library=(builds=lib.builds, hits=lib.hits, seconds=lib.build_seconds))
end
