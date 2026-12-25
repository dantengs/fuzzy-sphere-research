# B16: a genuinely batched multi-vector action (vectors interleaved, b x D layout) versus the
# single-vector FuzzifiED action and the existing per-column tcc_mul_block!.
#   julia --threads=T b16_blockkernel.jl N segment_checkpoint g "a,b,L;a,b,L" out.tsv
# Layout: Xt[c, i] = X[i, c].  For a channel block of shape n2 x n1 the b vectors form one
# (b*n2) x n1 matrix, so  W = X * A1[J,:]^T  becomes one GEMM of b times the height, and
# Y += A2 * W becomes w GEMMs of shape (b x n2) * (n2 x m2).
include(get(ENV, "TCC_SRC", joinpath(@__DIR__, "..", "src", "Tcc.jl")))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Printf, Statistics
FuzzifiED.SilentStd = true

function mul_interleaved!(Yt::Matrix{T}, cpop, Xt::Matrix{T}, plan; workers::Int=Threads.nthreads()) where T
    fsp = cpop.cpspf; dsp = cpop.cpspd; b = size(Xt, 1)
    fill!(Yt, zero(T)); tasks = plan.tasks; isempty(tasks) && return Yt
    nb = BLAS.get_num_threads(); BLAS.set_num_threads(1); nextt = Threads.Atomic{Int}(0)
    try
        @sync for _ in 1:min(workers, length(tasks))
            Threads.@spawn begin
                scr = Vector{T}(undef, b * plan.maxscr)
                while true
                    it = Threads.atomic_add!(nextt, 1) + 1
                    it > length(tasks) && break
                    t = tasks[it]; isec = t.isec; ich = t.ich
                    il1 = fsp.sgsp[1].l_lookup[fsp.idsec[1, isec]][fsp.chs[isec][ich][1, 1]]
                    il2 = fsp.sgsp[2].l_lookup[fsp.idsec[2, isec]][fsp.chs[isec][ich][1, 2]]
                    m2 = Tcc._dims_part(fsp, isec, ich, 2); off = fsp.ptr_st[isec][ich] - 1
                    J = t.j0:t.j1; w = length(J)
                    for k in plan.incoming_ptr[isec]:plan.incoming_ptr[isec+1]-1
                        jsec, d, e = cpop.wklist[plan.incoming_wk[k]]
                        coeff = cpop.coeff[d]; id1 = cpop.idel[d][1, e]; id2 = cpop.idel[d][2, e]; m9 = cpop.mat9j[d][e]
                        for jch in eachindex(dsp.chs[jsec])
                            f = m9[ich, jch]; abs(f) < sqrt(eps(Float64)) && continue
                            jl1 = dsp.sgsp[1].l_lookup[dsp.idsec[1, jsec]][dsp.chs[jsec][jch][1, 1]]
                            jl2 = dsp.sgsp[2].l_lookup[dsp.idsec[2, jsec]][dsp.chs[jsec][jch][1, 2]]
                            A1 = cpop.sgop[1, d].elmat[id1][il1, jl1]; A2 = cpop.sgop[2, d].elmat[id2][il2, jl2]
                            n1 = size(A1, 2); n2 = size(A2, 2)
                            jr = dsp.ptr_st[jsec][jch] : dsp.ptr_st[jsec][jch+1] - 1
                            XX = reshape(view(Xt, :, jr), b * n2, n1)
                            WW = reshape(view(scr, 1:b*n2*w), b * n2, w)
                            mul!(WW, XX, transpose(view(A1, J, :)))
                            cf = T(coeff * f)
                            for (jj, j) in enumerate(J)
                                c0 = off + (j - 1) * m2
                                mul!(reshape(view(Yt, :, c0+1:c0+m2), b, m2), reshape(view(WW, :, jj), b, n2), transpose(A2), cf, one(T))
                            end
                        end
                    end
                end
            end
        end
    finally
        BLAS.set_num_threads(nb)
    end
    Yt
end

# v2: per destination task, the nonzero (A1[J,:], A2, coefficient, source range) contributions are
# collected once, so the action loop does only GEMMs (no channel scans, no coefficient tests).
struct Contrib
    A1J::Matrix{Float64}
    A2::Matrix{Float64}
    cf::Float64
    jr::UnitRange{Int}
    n1::Int
    n2::Int
end
function contrib_lists(cpop, plan)
    fsp = cpop.cpspf; dsp = cpop.cpspd
    lists = Vector{Vector{Contrib}}(undef, length(plan.tasks)); meta = Vector{NTuple{3,Int}}(undef, length(plan.tasks))
    Threads.@threads for it in eachindex(plan.tasks)
        t = plan.tasks[it]; isec = t.isec; ich = t.ich
        il1 = fsp.sgsp[1].l_lookup[fsp.idsec[1, isec]][fsp.chs[isec][ich][1, 1]]
        il2 = fsp.sgsp[2].l_lookup[fsp.idsec[2, isec]][fsp.chs[isec][ich][1, 2]]
        m2 = Tcc._dims_part(fsp, isec, ich, 2); off = fsp.ptr_st[isec][ich] - 1
        J = t.j0:t.j1; L = Contrib[]
        for k in plan.incoming_ptr[isec]:plan.incoming_ptr[isec+1]-1
            jsec, d, e = cpop.wklist[plan.incoming_wk[k]]
            coeff = cpop.coeff[d]; id1 = cpop.idel[d][1, e]; id2 = cpop.idel[d][2, e]; m9 = cpop.mat9j[d][e]
            for jch in eachindex(dsp.chs[jsec])
                f = m9[ich, jch]; abs(f) < sqrt(eps(Float64)) && continue
                jl1 = dsp.sgsp[1].l_lookup[dsp.idsec[1, jsec]][dsp.chs[jsec][jch][1, 1]]
                jl2 = dsp.sgsp[2].l_lookup[dsp.idsec[2, jsec]][dsp.chs[jsec][jch][1, 2]]
                A1 = cpop.sgop[1, d].elmat[id1][il1, jl1]; A2 = cpop.sgop[2, d].elmat[id2][il2, jl2]
                jr = dsp.ptr_st[jsec][jch] : dsp.ptr_st[jsec][jch+1] - 1
                push!(L, Contrib(Matrix(A1[J, :]), Matrix(A2), coeff * f, jr, size(A1, 2), size(A2, 2)))
            end
        end
        lists[it] = L; meta[it] = (off, m2, t.j0)
    end
    lists, meta
end
function mul_lists!(Yt::Matrix{Float64}, lists, meta, plan; workers::Int=Threads.nthreads())
    b = size(Yt, 1); fill!(Yt, 0.0)
    nb = BLAS.get_num_threads(); BLAS.set_num_threads(1); nextt = Threads.Atomic{Int}(0)
    try
        @sync for _ in 1:min(workers, length(lists))
            Threads.@spawn begin
                scr = Vector{Float64}(undef, b * plan.maxscr)
                while true
                    it = Threads.atomic_add!(nextt, 1) + 1
                    it > length(lists) && break
                    off, m2, j0 = meta[it]
                    for c in lists[it]
                        w = size(c.A1J, 1)
                        XX = reshape(view(XT[], :, c.jr), b * c.n2, c.n1)
                        WW = reshape(view(scr, 1:b*c.n2*w), b * c.n2, w)
                        mul!(WW, XX, transpose(c.A1J))
                        for jj in 1:w
                            c0 = off + (j0 + jj - 2) * m2
                            mul!(reshape(view(Yt, :, c0+1:c0+m2), b, m2), reshape(view(WW, :, jj), b, c.n2), transpose(c.A2), c.cf, 1.0)
                        end
                    end
                end
            end
        end
    finally
        BLAS.set_num_threads(nb)
    end
    Yt
end
const XT = Ref{Matrix{Float64}}(zeros(0, 0))

N = parse(Int, ARGS[1]); seg = ARGS[2]; g = parse(Float64, ARGS[3])
blocks = [Tuple(parse.(Int, split(x, ","))) for x in split(ARGS[4], ";")]; outf = ARGS[5]
T = Threads.nthreads(); FuzzifiED.NumThreads = 8
io = open(outf, "a")
rec(fields...) = (l = join(string.(fields), "\t"); println(io, l); flush(io); println("B16\t", l); flush(stdout))
sp = load_segment_spaces(seg).spaces; tpl = hamiltonian_template(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=T, opmat_threads=8)
for (a, b, L) in blocks
    ss = [sp[a+1], sp[b+1]]; BLAS.set_num_threads(16)
    sH, fH = segops_shared!(lib, ss, tpl.template); cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
    H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=T), tpl, g), fH)
    key = "s$(a)_s$(b)_L$L"; BLAS.set_num_threads(1)
    x = randn(MersenneTwister(1), D); y1 = *(H, x; num_th=T)
    t1 = median([@elapsed(*(H, x; num_th=T)) for _ in 1:5])
    rec("single", key, "D", D, "s_per_vec", t1)
    pl1 = matvec_plan(H; workers=T, granularity=4)
    tl0 = time(); lists, meta = contrib_lists(H, pl1); tl = time() - tl0
    rec("lists", key, "build_s", tl, "contribs", sum(length, lists), "tasks", length(lists))
    for bsz in (1, 2, 4, 8, 16, 32, 64)
        X = randn(MersenneTwister(3), D, bsz); X[:, 1] = x
        XT[] = Matrix(transpose(X)); Yt = zeros(bsz, D)
        mul_lists!(Yt, lists, meta, pl1; workers=T); err = norm(Yt[1, :] - y1) / norm(y1)
        tb = median([@elapsed(mul_lists!(Yt, lists, meta, pl1; workers=T)) for _ in 1:3])
        rec("lists_kernel", key, "b", bsz, "s_per_vec", tb / bsz, "speedup_vs_single", t1 / (tb / bsz), "relerr", err)
    end
    lists = nothing; GC.gc()
    for gran in (4,)
        pl = matvec_plan(H; workers=T, granularity=gran)
        for bsz in (1, 32)
            X = randn(MersenneTwister(3), D, bsz); X[:, 1] = x
            Xt = Matrix(transpose(X)); Yt = zeros(bsz, D)
            mul_interleaved!(Yt, H, Xt, pl; workers=T)
            err = norm(Yt[1, :] - y1) / norm(y1)
            tb = median([@elapsed(mul_interleaved!(Yt, H, Xt, pl; workers=T)) for _ in 1:3])
            ttr = @elapsed (Matrix(transpose(X)); Matrix(transpose(Yt)))
            rec("interleaved", key, "granularity", gran, "b", bsz, "s_per_vec", tb / bsz, "speedup_vs_single", t1 / (tb / bsz),
                "transpose_s_per_vec", ttr / bsz, "relerr", err, "tasks", length(pl.tasks))
        end
    end
    H = nothing; GC.gc()
end
rec("done"); close(io)
