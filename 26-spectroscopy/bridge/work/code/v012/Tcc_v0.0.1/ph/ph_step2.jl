# Tcc_ph step 2: build only ne <= N, generate ne > N by particle-hole, compare with the
# directly built segment spaces elementwise (gauge-invariant projectors) and through the
# full 18-block spectrum, C2 labels and KK / Gamma^2 edges.
# usage: julia --threads=T ph_step2.jl N out
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
include(joinpath(@__DIR__, "ph_basis.jl"))
using .Tcc, .SegPH, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, SparseArrays, Serialization, Printf
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); out = ARGS[2]; mkpath(out)
FuzzifiED.NumThreads = min(8, Threads.nthreads())
setup = Tcc.segment_setup(N)
fails = String[]; check(ok, msg) = (ok || push!(fails, msg); println(ok ? "ok   " : "FAIL ", msg))

t_full = @elapsed orig = build_segment_spaces(N)
t_half = @elapsed half = SegPH.ph_build_half(N, setup)
t_exp = @elapsed ph = SegPH.ph_expand(half, setup)
b_full = Base.summarysize(orig); b_half = Base.summarysize(half.spaces)
@printf("build full %.2f s | half %.2f s + expand %.2f s | stored bytes full %d half %d (%.1f%%)\n",
        t_full, t_half, t_exp, b_full, b_half, 100b_half / b_full)

# 1. structure and projectors per (space, sector, l)
wp = 0.0; w1 = 0.0; same = true
for (a, b) in zip(orig, ph)
    global same &= a.sec == b.sec && a.l_rng == b.l_rng && a.ptr_st == b.ptr_st
    for i in axes(a.sec, 2)
        same &= a.bs[i].cfs.conf == b.bs[i].cfs.conf
        for il in eachindex(a.l_rng[i])
            r = (a.ptr_st[i][il]:a.ptr_st[i][il+1]-1) .- (a.ptr_st[i][1] - 1)
            isempty(r) && continue
            A = a.sts[i][:, r]; B = b.sts[i][:, r]
            global wp = max(wp, opnorm(A * A' - B * B'))
            if isassigned(a.sts1, i)
                A1 = a.sts1[i][:, r]; B1 = b.sts1[i][:, r]
                global w1 = max(w1, opnorm(A1 * A1' - B1 * B1'))
            end
        end
    end
end
check(same, "sector list, l ranges, pointers and configurations identical")
check(wp < 1e-10, @sprintf("multiplet projectors (sts) PH vs direct: %.2e", wp))
check(w1 < 1e-9, @sprintf("multiplet projectors (sts1 = L+ sts) PH vs direct: %.2e", w1))

# 2. full spectrum, C2 labels with either basis
save(dir, sp) = (isdir(dir) || Tcc._atomic_save(dir, (meta=(N=N, ph=dir), spaces=sp)); dir)
blocks = [[a, b, L] for a in 0:2 for b in a:2 for L in 0:2]
res = Dict{String,Any}()
for (nm, sp) in (("direct", orig), ("ph", ph))
    d = joinpath(out, "spec_$nm"); rm(d; recursive=true, force=true)
    res[nm] = run_spectrum(Dict{String,Any}("N"=>N, "g"=>0.95, "nev"=>12, "out"=>d, "blocks"=>blocks, "exchange"=>true,
        "segment_checkpoint"=>save(joinpath(out, "seg_$nm"), sp), "native"=>FuzzifiED.NumThreads,
        "action"=>Threads.nthreads(), "tile"=>16, "tol"=>1e-11)).rows
end
key(x) = (x.sa, x.sb, x.L, x.x)
de = 0.0; dc = 0.0
for k in unique(key.(res["direct"]))
    A = sort([x for x in res["direct"] if key(x) == k]; by=x -> x.energy)
    B = sort([x for x in res["ph"] if key(x) == k]; by=x -> x.energy)
    m = min(length(A), length(B))
    global de = max(de, maximum(abs(A[i].energy - B[i].energy) for i in 1:m; init=0.0))
    global dc = max(dc, maximum(abs(A[i].c2 - B[i].c2) for i in 1:m; init=0.0))
end
check(de < 1e-10, @sprintf("spectrum (18 blocks, both exchange parities) PH vs direct: %.2e", de))
check(dc < 1e-8, @sprintf("C2 labels PH vs direct: %.2e", dc))

# 3. KK / Gamma^2 edges on (0,0): gauge-invariant |<T|O|S>| and image Gram
function edges(nm, sp)
    ss = [sp[1], sp[1]]; cps = Dict(L => BuildCompSpace(ss, [2N, 0, 0], 2L) for L in 0:2)
    V(L) = open(deserialize, joinpath(out, "spec_$nm", "blocks", "s0_s0_L$L", "eig.ckpt", "payload.jls")).vectors
    lib = SegLibrary(builder=:tiled, tile_width=16, workers=Threads.nthreads(), opmat_threads=FuzzifiED.NumThreads)
    kk = kk_terms(N)
    Dict(e => edge_arrays(lib, ss, cps[li], cps[lf], t, 2r, V(li), V(lf); workers=Threads.nthreads())
         for (e, t, r, li, lf) in (("kk_12", kk, 1, 1, 2), ("kk_22", kk, 1, 2, 2), ("g2_02", gamma2_terms(N, 2), 2, 0, 2)))
end
E1 = edges("direct", orig); E2 = edges("ph", ph)
we = 0.0
for k in keys(E1)
    A = E1[k]; B = E2[k]
    for (x, y) in zip(A.overlaps, B.overlaps)
        r = 1:min(size(x, 1), size(y, 1)); c = 1:min(size(x, 2), size(y, 2))
        global we = max(we, maximum(abs.(abs.(x[r, c]) - abs.(y[r, c]))))
    end
    n = min(size(A.image_gram, 3), size(B.image_gram, 3))
    global we = max(we, maximum(abs.(abs.(A.image_gram[:, :, 1:n]) - abs.(B.image_gram[:, :, 1:n]))))
end
check(we < 1e-9, @sprintf("KK/Gamma2 edges PH vs direct (|M|, Gram): %.2e", we))
println(isempty(fails) ? "PH_STEP2_PASS N=$N" : "PH_STEP2_FAIL N=$N: $(join(fails, "; "))")
