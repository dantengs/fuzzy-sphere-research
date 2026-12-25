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
exchange (Bool), tol, threads policy (native, tile, workers, action, build_blas).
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
    rows = NamedTuple[]
    for (k, (a, b)) in enumerate(pairs)
        mine = [blk for blk in blocks if blk[1] == a && blk[2] == b]
        todo = [blk for blk in mine if !isdir(joinpath(out, "blocks", "s$(a)_s$(b)_L$(blk[3])", "result.ckpt"))]
        if !isempty(todo)
            ss = [spaces[a+1], spaces[b+1]]
            sH = stage!(st, "seg_H_$a$b") do; segops!(lib, ss, tpl.template); end
            sC = stage!(st, "seg_C2_$a$b") do; segops!(lib, ss, tpl.c2); end
            for (_, _, L) in todo
                key = "s$(a)_s$(b)_L$(L)"; dir = joinpath(out, "blocks", key)
                cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
                if D == 0
                    _atomic_save(joinpath(dir, "result.ckpt"), (key=key, dim=0, rows=NamedTuple[])); continue
                end
                H = stage!(st, "asm_H_$key"; detail="D=$D") do
                    set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=action), tpl, g); end
                C = stage!(st, "asm_C2_$key"; detail="D=$D") do
                    BuildCompOperator(cp, tpl.c2, sC; num_th=action); end
                # v0.1.1: BLAS stays multi-threaded during Lanczos (re-orthogonalisation, Ritz updates).
                # CompOperator/Tcc actions force BLAS=1 internally and restore it afterwards.
                BLAS.set_num_threads(get(cfg, "solver_blas", 16))
                sectors = if useX && a == b
                    perm, sgn = exchange_map(cp)
                    [(1, ExchangeSector(perm, sgn, 1)), (-1, ExchangeSector(perm, sgn, -1))]
                else
                    [(0, nothing)]
                end
                blockrows = NamedTuple[]; vecs = Vector{Float64}[]
                for (sig, x) in sectors
                    n = x === nothing ? D : length(x); n == 0 && continue
                    f = x === nothing ? (v -> *(H, v; num_th=action)) : reduced_action(H, x; num_th=action)
                    E, V, info = stage!(st, "eig_$(key)_x$sig"; detail="n=$n k=$(min(nev,n))") do
                        lowest(f, n, nev, 1000a + 100b + 10L + (sig + 1); tol)
                    end
                    for (i, v) in enumerate(V)
                        w = x === nothing ? v : sector_expand!(zeros(D), x, v)
                        hw = *(H, w; num_th=action); cw = *(C, w; num_th=action); c2 = dot(w, cw)
                        push!(blockrows, (energy=E[i], L=L, sa=a, sb=b, x=sig, c2=c2,
                                          rc=norm(cw - c2 * w), rh=norm(hw - E[i] * w), norm=norm(w),
                                          converged=info.converged, sector_dim=n))
                        push!(vecs, w)
                    end
                end
                o = sortperm([r.energy for r in blockrows])
                blockrows = blockrows[o]; vecs = vecs[o]
                Vm = reduce(hcat, vecs)
                _atomic_save(joinpath(dir, "eig.ckpt"), (key=key, N=N, g=g, dim=D, energy=[r.energy for r in blockrows],
                                                          parity=[r.x for r in blockrows], vectors=Vm, basis_sha=basis_sha))
                _atomic_save(joinpath(dir, "result.ckpt"), (key=key, dim=D, rows=blockrows))
                append!(rows, blockrows)
                H = nothing; C = nothing; GC.gc(false)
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
    sort!(rows; by=r -> r.energy)
    open(joinpath(out, "spectrum.tsv"), "w") do io
        println(io, "energy\tL\tsA\tsB\tX\tC2\tC2_res\tH_res\tconverged\tsector_dim")
        for r in rows
            println(io, join((r.energy, r.L, r.sa, r.sb, r.x, r.c2, r.rc, r.rh, r.converged, r.sector_dim), "\t"))
        end
    end
    (rows=rows, version=string(TCC_VERSION), library=(builds=lib.builds, hits=lib.hits, seconds=lib.build_seconds))
end
