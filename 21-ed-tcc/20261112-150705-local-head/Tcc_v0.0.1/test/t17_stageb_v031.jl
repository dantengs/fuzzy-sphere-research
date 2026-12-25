# v0.3.1: the merged lean Stage B options (stageB-v2.1 partial checkpoints, v2.2 extra-state certificate,
# prelim81 partial top window) against v0.3.0.
#   A legacy   extra_states=0, complement_tol=1e-10, final_polish_trigger=0 reproduces v0.3.0: raw spectrum
#              identical, the other exports within max(10 x the v0.3.0-vs-v0.3.0 spread, 1e-11)
#   B default  extra_states=4, complement_tol=1e-6, final_polish_trigger=1e-9: same rows and labels; |numbers|
#              equal to v0.3.0 within 1e-7 (relative to max(1,|x|)); certificates "extra_states"
#   C restart  step=windows with stop_after_k=1 stops at the first partial window; the rerun resumes from it
#              and the export equals B (same criterion as A)
#   D prelim   the windows of B below the top L plus a partial top window (stopped at k=1) give a preliminary
#              export: phi-J control and the gamma2 rank-1 phi->J element equal B to 1e-10, status preliminary
# usage: julia --project=<env> --threads=T t17_stageb_v031.jl N out OLD_TREE
#   OLD_TREE: a v0.3.0 Tcc_v0.0.1 tree (git archive Tcc_v0.3.0 / e684a88)
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, TOML
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); root = abspath(ARGS[2]); old = abspath(ARGS[3])
g = 0.95; mkpath(root); LMAX = 2
ok = true
check(c, msg) = (println(c ? "PASS " : "FAIL ", msg); flush(stdout); global ok &= c)
th = Dict("native" => min(4, Threads.nthreads()), "tile" => 16)
run_dir = joinpath(root, "run_N$N"); o3 = joinpath(root, "ope3_N$N")
conf = Dict("run" => Dict("N" => N, "g" => g, "out" => run_dir),
            "spectrum" => Dict{String,Any}("nev" => 8, "exchange" => true, "tol" => 1e-11),
            "threads" => th, "targets" => Dict("initial_nev" => 12, "max_nev" => 120),
            "kk" => Dict("cache" => joinpath(root, "kk_cache")), "ope" => Dict("half" => false))
run_toml = joinpath(root, "run_N$N.toml"); open(io -> TOML.print(io, conf), run_toml, "w")
run_pipeline(conf)
if !isfile(joinpath(o3, "ope3.toml"))
    c = Tcc.pipeline_config(conf); c["g"] = Tcc.resolved_g(c); sp, sha = Tcc.ope3_spaces(c)
    Tcc.run_ope3(c, sp, sha, o3; opts=Dict{String,Any}("half_lmax" => 3))
end

"""Stage B through <tree>/bench/stageb_run.jl in a fresh process; returns (exit code, log)."""
function stageb(tree, out, kv...)
    scr = joinpath(tree, "bench", "stageb_run.jl"); logf = out * ".log.$(round(Int, time() * 1000))"
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) --threads=$(Threads.nthreads()) $scr $run_toml $out $o3 half lmax=$LMAX $(collect(kv))`
    p = open(io -> run(pipeline(ignorestatus(cmd); stdout=io, stderr=io)), logf, "w")
    s = read(logf, String); println("---- $(basename(tree)) $(basename(out)) $(join(kv, ' ')) exit=$(p.exitcode)"); print(last(s, 1200)); flush(stdout)
    p.exitcode, s
end
cells(l) = [strip(x, '"') for x in split(l, ',')]
"""Largest |abs(u)-abs(v)|/max(1,|u|) over numeric non-SHA cells; text cells must match (else Inf)."""
function maxdiff(a, b)
    A = readlines(a); B = readlines(b); length(A) == length(B) || return Inf
    h = cells(A[1]); keep = [i for i in eachindex(h) if !endswith(h[i], "_sha")]; d = 0.0
    for (x, y) in zip(A, B)
        p = cells(x); q = cells(y); length(p) == length(q) || return Inf
        for i in keep
            u = tryparse(Float64, p[i]); v = tryparse(Float64, q[i])
            if u === nothing || v === nothing
                p[i] == q[i] || return Inf
            else
                d = max(d, abs(abs(u) - abs(v)) / max(1, abs(u)))
            end
        end
    end
    d
end
const CSVS = ["xy_blocks_raw.csv", "projected_catalog.csv", "kk_coverage.csv", "raw_spectrum_Lle$(LMAX + 1).csv"]
diffs(a, b) = Dict(f => maxdiff(joinpath(a, f), joinpath(b, f)) for f in CSVS)

ref = joinpath(root, "sb_v030"); rm(ref; recursive=true, force=true)
c0, _ = stageb(old, ref); check(c0 == 0, "v0.3.0 Stage B finishes")
# the threaded H.v and edge kernels sum in a run-dependent order: v0.3.0 twice gives the noise floor
ref2 = joinpath(root, "sb_v030_2"); rm(ref2; recursive=true, force=true)
c0b, _ = stageb(old, ref2); noise = diffs(ref, ref2); println("v0.3.0 vs v0.3.0 (noise): ", noise)
check(c0b == 0, "v0.3.0 Stage B finishes a second time")
tolr(f) = max(10 * noise[f], 1e-11)
"""raw spectra identical (same windows), every other file within the noise floor."""
same_as(d) = d[CSVS[4]] == 0.0 && all(d[f] <= tolr(f) for f in CSVS[1:3])

leg = joinpath(root, "sb_legacy"); rm(leg; recursive=true, force=true)
c1, _ = stageb(dirname(@__DIR__), leg, "extra_states=0", "complement_tol=1e-10", "final_polish_trigger=0")
d1 = diffs(ref, leg); println("legacy vs v0.3.0: ", d1)
check(c1 == 0 && same_as(d1), "A legacy settings reproduce v0.3.0: same raw windows, KK/OPE within the noise floor")

dfl = joinpath(root, "sb_default"); rm(dfl; recursive=true, force=true)
c2, l2 = stageb(dirname(@__DIR__), dfl)
d2 = diffs(ref, dfl); println("default vs v0.3.0: ", d2)
man = TOML.parsefile(joinpath(dfl, "stageB_manifest.toml"))
println("certificates: ", man["window_certificate"])
check(c2 == 0 && all(<=(1e-7), values(d2)), "B default settings agree with v0.3.0 to 1e-7")
check(occursin("kind=extra_states", l2), "B grown windows are certified by the extra states")

rs = joinpath(root, "sb_restart"); rm(rs; recursive=true, force=true)
c3, l3 = stageb(dirname(@__DIR__), rs, "step=windows", "stop_after_k=1")
stoppedL = (m = match(r"STAGEB_PARTIAL_STOP N=\d+ sector=half L=(\d+)", l3); m === nothing ? -1 : parse(Int, m[1]))
check(c3 == 0 && stoppedL >= 0 && !isdir(joinpath(rs, "windows", "L$stoppedL.ckpt")) && !isdir(joinpath(rs, "windows", ".solving_L$stoppedL")),
      "C stop_after_k stops cleanly at the first partial window (L$stoppedL), no window or lock left")
c4, l4 = stageb(dirname(@__DIR__), rs)
d4 = diffs(dfl, rs); println("restart vs default: ", d4)
check(c4 == 0 && occursin("STAGEB_PARTIAL_RESUME L=$stoppedL", l4) && same_as(d4) &&
      isempty(filter(f -> endswith(f, ".ckpt"), isdir(joinpath(rs, "windows", "partial")) ? readdir(joinpath(rs, "windows", "partial")) : String[])),
      "C the rerun resumes from the partial window, partials removed, export equal to B")

top = LMAX + 1; pr = joinpath(root, "sb_prelim"); rm(pr; recursive=true, force=true); mkpath(joinpath(pr, "windows"))
for f in ("input_binding.toml", "segment.ckpt"); cp(joinpath(dfl, f), joinpath(pr, f)); end
for L in 0:top-1; cp(joinpath(dfl, "windows", "L$L.ckpt"), joinpath(pr, "windows", "L$L.ckpt")); end
c5, l5 = stageb(dirname(@__DIR__), pr, "step=windows", "windows=$top", "stop_after_k=1")
parts = isdir(joinpath(pr, "windows", "partial")) ? readdir(joinpath(pr, "windows", "partial")) : String[]
if c5 == 0 && length(parts) == 1
    ppath = joinpath(pr, "windows", "partial", only(parts))
    c6, l6 = stageb(dirname(@__DIR__), pr, "prelim_top_window=$ppath", "prelim_complement=true")
    mp = TOML.parsefile(joinpath(pr, "stageB_manifest.toml"))
    ctl(d) = TOML.parsefile(joinpath(d, "raw_current_control.toml"))["new_abs_ME"]
    function phiJ(d)
        A = readlines(joinpath(d, "xy_blocks_raw.csv")); h = cells(A[1]); col(n) = findfirst(==(n), h)
        r = [cells(x) for x in A[2:end] if (p = cells(x); p[col("insertion")] == "gamma2" && p[col("rank")] == "1" && p[col("Z_C2")] == "3")]
        isempty(r) ? NaN : maximum(abs(parse(Float64, p[col("me_1")])) for p in r if parse(Float64, p[col("X_C2")]) == 2.0 && parse(Float64, p[col("Z_Delta")]) < 2.5)
    end
    println("prelim: status=$(mp["status"]) truncated=$(mp["prelim"]["truncated_KK_sources"]) phiJ=$(phiJ(pr)) default=$(phiJ(dfl))")
    check(mp["status"] == "preliminary_partial_top_window_truncated_KK_sources" && isfile(joinpath(pr, "prelim_truncated_sources.csv")) &&
          abs(ctl(pr) - ctl(dfl)) <= 1e-10 && abs(phiJ(pr) - phiJ(dfl)) <= 1e-10 * max(1, phiJ(dfl)),
          "D preliminary export from a partial top window: phi-J control and phi->J element equal B")
    # a partial window may end inside a multiplet, so the complement check may fail; it must then exit non-zero
    cst = isfile(joinpath(pr, "prelim_complement_L$top.toml")) ? TOML.parsefile(joinpath(pr, "prelim_complement_L$top.toml"))["status"] : "missing"
    println("prelim complement: $cst exit=$c6")
    check((cst == "pass" && c6 == 0) || (cst == "FAIL" && c6 != 0), "D complement check of the partial window written after the export, exit code consistent")
else
    check(false, "D could not produce a partial top window L$top (exit $c5, partials $(parts))")
end

println(ok ? "STAGEB_V031_PASS N=$N" : "STAGEB_V031_FAIL N=$N")
