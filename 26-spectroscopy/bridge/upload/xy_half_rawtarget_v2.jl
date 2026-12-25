# Stage B supplement (2026-10-22): half-sector OPE edges onto the FULL raw window (all saved raw eigenstates of
# L = 0..4), for the same production scalar sources as the original Stage B edges.
#   julia xy_half_rawtarget.jl RUN_TOML STAGEB_DIR OPE3_DIR OUT_DIR [half|11] [--self-test]
# Read-only inputs: STAGEB_DIR (windows/, kk/L0.ckpt, segment.ckpt, edges/, input_binding.toml), RUN, OPE3_DIR.
# Writes only below OUT_DIR: edges/<sector>_<ins>_L<l>.ckpt (Tcc._ope3_edge, reused on restart only if the full identity
# matches), export/ (float64 bins + rawtarget_meta.json for the blind pipeline), rawtarget_manifest.toml.
# No eigen-solve.  Frozen Tcc v0.2.7 source is used unchanged.
# v2 (2026-10-23): ENV XY_RAWTARGET_LMAX (default 4) limits the ranks, for Stage B outputs whose KK projections and
# original edges stop below L4 (N11 continuation: KK L<=3).  Everything else identical to v1 (sha e425fea1).
# Gates: (1) original edge shape; (2) projecting the new raw-target
# matrix onto the original production target modes reproduces the original edges (rel <= 1e-10) and the image Gram
# (rel <= 1e-10); (3) captured norm on the raw window never exceeds the full image norm.
using LinearAlgebra, Printf
if "--self-test" in ARGS
    V = Matrix(qr(randn(7, 4)).Q)[:, 1:4]; Q = Matrix(qr(randn(4, 2)).Q)[:, 1:2]; O = randn(7, 7); x = randn(7)
    Mraw = V' * (O * x); Mproj = (V * Q)' * (O * x)
    @assert norm(Q' * Mraw - Mproj) < 1e-12
    println("RAWTARGET_SELFTEST_PASS"); exit(0)
end
const TCC_SOURCE = get(ENV, "TCC_SOURCE_FILE", "/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
include(TCC_SOURCE)
using .Tcc, TOML, SHA
string(Tcc.TCC_VERSION) == "0.2.7" || error("requires frozen Tcc v0.2.7")
args = filter(a -> !startswith(a, "--"), ARGS)
length(args) >= 4 || error("usage: RUN_TOML STAGEB_DIR OPE3_DIR OUT_DIR [half|11]")
c = Tcc.pipeline_config(TOML.parsefile(args[1])); c["g"] = Tcc.resolved_g(c)
N = Int(c["N"]); g = Float64(c["g"])
stage = realpath(args[2]); o3dir = realpath(args[3]); out = abspath(args[4]); sector = length(args) >= 5 ? args[5] : "half"
sector in ("half", "11") || error("sector must be half or 11")
(startswith(out, stage) || startswith(stage, out)) && error("output must be separate from the Stage B directory")
mkpath(joinpath(out, "edges")); mkpath(joinpath(out, "export", "bin"))
act = Threads.nthreads(); image_bytes = parse(Float64, get(ENV, "XY_IMAGE_BYTES", "4e9"))
SCRIPT_SHA = Tcc.file_digest(@__FILE__); TREE_SHA = Tcc.tree_digest(dirname(TCC_SOURCE))
binding = TOML.parsefile(joinpath(stage, "input_binding.toml"))
Int(binding["N"]) == N && binding["sector"] == sector && abs(Float64(binding["g"]) - g) < 1e-14 ||
    error("Stage B binding is for another N/sector/g")
fit = Tcc._checked_load(joinpath(binding["source_run"], "kk", "calibration.ckpt"))
Delta(E) = fit.alpha * (E - fit.E0)
windowpath(L) = joinpath(stage, "windows", "L$L.ckpt"); projectionpath(L) = joinpath(stage, "kk", "L$L.ckpt")
segpath = joinpath(stage, "segment.ckpt"); seg = Tcc._checked_load(segpath).space; bsha = String(Tcc._ckpt_sha(segpath))
ss = [seg, seg]; qn = sector == "half" ? [2N, 0, 2] : [2N, 0, 0]
cs = Dict(L => Tcc.BuildCompSpace(ss, qn, 2L) for L in 0:parse(Int, get(ENV, "XY_RAWTARGET_LMAX", "4")))
lib = SegLibrary(builder=:tiled, tile_width=get(c, "tile", 64), workers=get(c, "workers", act), opmat_threads=get(c, "native", 8))
cache = joinpath(out, "operator_terms")

function window(L)
    w = Tcc._checked_load(windowpath(L)); sha = String(Tcc._ckpt_sha(windowpath(L)))
    w.g == g && w.basis_sha == bsha || error("window L$L identity mismatch (g/basis)")
    size(w.vectors, 1) == cs[L].dim || error("window L$L dimension mismatch")
    norm(w.vectors' * w.vectors - I) <= 1e-8 || error("window L$L not orthonormal")
    w, sha
end
"""Production projected modes (identical construction to xy_half_extend.jl `projected`)."""
function projected(w, wsha, L, dmax)
    p = Tcc._checked_load(projectionpath(L))
    p.source_sha == wsha || error("projection/window SHA mismatch L$L")
    modes = [m for m in p.modes if Delta(m.energy) <= dmax]
    Q = isempty(modes) ? zeros(length(w.energy), 0) : hcat([m.coeff for m in modes]...)
    V = w.vectors * Q
    norm(V' * V - I) <= 1e-6 || error("projected vectors not orthonormal")
    (V=V, Q=Q, sha=bytes2hex(SHA.sha256(join(Tcc.column_shas(V), "|"))), modes=modes)
end
function tensor_parts(N, l)    # verbatim from xy_half_extend.jl (sha 53d551e2)
    n = Tcc.GetDensityObs(N, 2, Matrix{Float64}(I, 2, 2); norm_r2=1.0)
    pair = Tcc.StoreComps(Tcc.GetPairingObs(N, 2, [0.0 1; 0 0]; norm_r2=1.0, mom_incr=false))
    d = Tcc.StoreComps(Tcc.SphereObs(pair.s2, pair.l2m, (l2, m2) -> (-1)^(m2 ÷ 2) * pair.get_comp(l2, -m2)))
    nn = Tcc.FuzzifiED.SO3lver.AngModes(Tcc.StoreComps(n * n)); one = Tcc.FuzzifiED.SO3lver.AngModes(Tcc.StoreComps(n)); q = [0, 0, 0]
    aa = Tcc.SingleSegCouple(2, 1, nn, 2l, q); bb = Tcc.SingleSegCouple(2, 2, nn, 2l, q)
    ab = Tcc.ContactCouple([n, n], zeros(Int, 3, 2), 2l) / sqrt(4pi)
    na = Tcc.SingleSegCouple(2, 1, one, 2l, q); nb = Tcc.SingleSegCouple(2, 2, one, 2l, q)
    pp = (Tcc.ContactCouple([d', d], [2 -2; 0 0; 0 0], 2l) + Tcc.ContactCouple([d, d'], [-2 2; 0 0; 0 0], 2l)) / sqrt(4pi)
    pref = 4 / (sqrt(20) * N^2)
    [pref * (aa + bb - ab - N / (4pi) * (na + nb)), pref * (-2pp)]
end
js(x::AbstractString) = "\"" * replace(x, "\\" => "\\\\", "\"" => "\\\"") * "\""
js(x::Bool) = x ? "true" : "false"
js(x::Integer) = string(x)
js(x::AbstractFloat) = isfinite(x) ? repr(Float64(x)) : "null"
js(x::AbstractVector) = "[" * join(js.(x), ",") * "]"
js(x::AbstractDict) = "{" * join([js(string(k)) * ":" * js(v) for (k, v) in x], ",") * "}"
js(x::NamedTuple) = js(Dict(string(k) => v for (k, v) in pairs(x)))
js(x::Symbol) = js(string(x))

w0, w0sha = window(0); src = projected(w0, w0sha, 0, 5.0); isempty(src.modes) && error("no scalar sources")
# deterministic source identity (checkpoint SHAs + labels); the bitwise V*Q column SHA is recorded only
src_ident = (window_sha=w0sha, projection_sha=String(Tcc._ckpt_sha(projectionpath(0))), labels=Tuple(m.label for m in src.modes))
src = (V=src.V, sha=src.sha, modes=src.modes); w0 = nothing; GC.gc()
println("RAWTARGET_START N=$N sector=$sector g=$g sources=$(length(src.modes)) source_sha=$(src.sha) threads=$act"); flush(stdout)
meta_edges = Any[]; gates = Dict{String,Any}(); worst_proj = 0.0; worst_gram = 0.0
const LMAX = parse(Int, get(ENV, "XY_RAWTARGET_LMAX", "4")); 0 <= LMAX <= 4 || error("LMAX must be 0..4")
for l in 0:LMAX
    w, wsha = window(l); tgt = projected(w, wsha, l, 6.6)
    Tw = (V=w.vectors, sha=wsha)
    for ins in ("gamma2", "tensorG", "singlet")
        name = "$(sector)_$(ins)_L$(l)"
        old = Tcc._checked_load(joinpath(stage, "edges", name * ".ckpt"))
        # Bitwise column SHAs of V*Q can differ between runs (threaded BLAS); identity of sources and targets is
        # therefore certified numerically by gate 2 (projected overlaps and source image Gram), the SHAs are recorded.
        src_bitwise = old.identity.source_sha == src.sha; tgt_bitwise = old.identity.target_sha == tgt.sha
        size(old.overlaps[1]) == (size(tgt.Q, 2), length(src.modes)) || error("$name: original edge shape differs")
        terms = ins == "tensorG" ? Tcc.with_obs_r2(() -> tensor_parts(N, l), 1.0) : ope3_terms(N, Symbol(ins), l; cache)
        ident = (tag="stageB_rawtarget", version="rawtarget-v1", N=N, g=g, sector=sector, insertion=ins, rank=l,
                 source=src_ident, target_window_sha=wsha, target_count=size(w.vectors, 2), segment_sha=bsha,
                 terms_def=(ins == "tensorG" ? "xy_half_rawtarget.tensor_parts" : "Tcc.ope3_terms") * "|$(ins)|r$(l)|N$(N)",
                 script_sha=SCRIPT_SHA, tcc_tree_sha=TREE_SHA)   # terms fixed by definition + code SHAs (string(terms) is not deterministic)
        e = Tcc._ope3_edge(out, name, lib, ss, cs[0], cs[l], terms, 2l, src, collect(eachindex(src.modes)), Tw, ident;
                           workers=act, image_bytes=image_bytes)
        # gate 2: projection onto the original production targets reproduces the original edge
        dp = maximum(norm(tgt.Q' * e.overlaps[p] - old.overlaps[p]) / max(norm(old.overlaps[p]), 1e-300) for p in eachindex(e.overlaps))
        dg = norm(e.image_gram - old.image_gram) / max(norm(old.image_gram), 1e-300)
        (dp <= 1e-10 && dg <= 1e-10) || error("$name: regression vs original Stage B edge failed (proj $dp, gram $dg)")
        # gate 3: captured norm on the raw window <= full image norm (per part)
        for p in eachindex(e.overlaps), s in axes(e.overlaps[p], 2)
            sum(abs2, view(e.overlaps[p], :, s)) <= e.image_gram[p, p, s] * (1 + 1e-10) + 1e-14 || error("$name: captured > image norm")
        end
        global worst_proj = max(worst_proj, dp); global worst_gram = max(worst_gram, dg)
        # export (same layout as export_stageB: parts concatenated, each nt x ns column-major float64 LE)
        bin = joinpath("bin", "rawtarget_$(name).f64"); path = joinpath(out, "export", bin)
        open(path * ".partial", "w") do io
            for M in e.overlaps; write(io, htol.(vec(Matrix{Float64}(M)))); end
        end
        mv(path * ".partial", path; force=true)
        push!(meta_edges, Dict("name" => name, "insertion" => ins, "rank" => l, "nt" => size(w.vectors, 2), "ns" => length(src.modes),
            "parts" => length(e.overlaps), "bin" => bin, "bin_sha256" => bytes2hex(open(SHA.sha256, path)),
            "target_window_sha" => wsha, "target_E" => collect(Float64, w.energy), "target_C2" => collect(Float64, w.c2),
            "source_sha" => src.sha, "source_labels" => [m.label for m in src.modes],
            "regression_projection_rel" => dp, "regression_gram_rel" => dg, "identity_script_sha" => SCRIPT_SHA,
            "source_sha_bitwise_equal_original" => src_bitwise, "target_sha_bitwise_equal_original" => tgt_bitwise))
        println("RAWTARGET_EDGE N=$N $name nt=$(size(w.vectors, 2)) ns=$(length(src.modes)) proj_rel=$(dp) gram_rel=$(dg) src_sha_eq=$(src_bitwise) tgt_sha_eq=$(tgt_bitwise)"); flush(stdout)
    end
    w = nothing; Tw = nothing; tgt = nothing; GC.gc()
end
meta = Dict("exporter" => "xy_half_rawtarget.jl rawtarget-v1", "N" => N, "sector" => sector, "g" => g, "segment_sha" => bsha,
            "script_sha" => SCRIPT_SHA, "tcc_tree_sha" => TREE_SHA, "stageB_dir" => stage, "edges" => meta_edges)
open(io -> write(io, js(meta)), joinpath(out, "export", "rawtarget_meta.json"), "w")
open(io -> TOML.print(io, Dict("status" => "done", "N" => N, "sector" => sector, "g" => g, "edges" => length(meta_edges),
    "worst_projection_regression_rel" => worst_proj, "worst_gram_regression_rel" => worst_gram, "script_sha" => SCRIPT_SHA,
    "tcc_tree_sha" => TREE_SHA, "stageB_dir" => stage)), joinpath(out, "rawtarget_manifest.toml"), "w")
println("RAWTARGET_DONE N=$N edges=$(length(meta_edges)) worst_proj=$(worst_proj) worst_gram=$(worst_gram)")
