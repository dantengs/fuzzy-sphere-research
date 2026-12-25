const JULIA = raw"E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe"
const PROJ = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\v005\env"
const OLD = raw"E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\scripts\tcc_v027_copy\Tcc_v0.0.1"
const NEW = raw"E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\Tcc_v021\Tcc_v0.0.1"
const EXTEND = raw"E:\CodeXFiles\fuzzy sphere计算优化\analysis\xy_missing_submit_20261017\code\xy_half_extend.jl"
const FULLQ = raw"E:\CodeXFiles\fuzzy sphere计算优化\analysis\xy_missing_submit_20261017\code\xy_full_sources.jl"
const RAWT = raw"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\stageB_rawtarget_20261023\code\xy_half_rawtarget.jl"
# production lean script (e1ed38a0) with only its /proc memory telemetry made portable (Windows has no /proc)
const LEAN_ORIG = raw"E:\CodeXFiles\fuzzy sphere计算优化\analysis\xy_half_lean_v2_20261028\code\xy_half_lean.jl"
const LEAN = joinpath(@__DIR__, "xy_half_lean_win.jl")
if !isfile(LEAN)
    s = read(LEAN_ORIG, String); old = "function procmem()\n    s=read(\"/proc/self/status\",String)"
    occursin(old, s) || error("lean script changed")
    write(LEAN, replace(s, old => "function procmem()\n    isfile(\"/proc/self/status\") || return (rss=Float64(Base.gc_live_bytes()),hwm=Float64(Sys.maxrss()))   # REGRESSION COPY: Windows has no /proc\n    s=read(\"/proc/self/status\",String)"))
end
const THREADS = get(ENV, "REG_THREADS", "8")
const GVALS = Dict(4 => 0.86, 5 => 0.8642902899515241, 6 => 0.8614354464649371, 7 => 0.8715829719358338)
const NEV = Dict(4 => 20, 5 => 30, 6 => 40, 7 => 60)

function jl(args...; env=Dict{String,String}())
    e = copy(ENV); e["JULIA_DEPOT_PATH"] = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\depot"
    e["OMP_NUM_THREADS"] = "1"; e["JULIA_PKG_PRECOMPILE_AUTO"] = "0"; merge!(e, env)
    cmd = `$JULIA --startup-file=no --project=$PROJ --threads=$THREADS $(collect(args))`
    println(">>> ", join(string.(args), " ")); flush(stdout)
    t0 = time(); run(setenv(cmd, e)); println("<<< ", round(time() - t0; digits=1), " s"); flush(stdout)
end

"""Production-style run.toml of N (as the N5-N10 production runs: 6 pairs x L0-4, coverage 6.0/400)."""
function run_toml(N, out, cache; plan=false)
    blocks = [[a, b, L] for a in 0:2 for b in a:2 for L in 0:4]
    s = """
    [run]
    N = $N
    g = $(GVALS[N])
    out = $(repr(out))
    [basis]
    segment_checkpoint = ""
    [spectrum]
    lmax = 3
    exchange = true
    tol = 1.0e-10
    parity = "both"
    nev = $(NEV[N])
    residency = "all"
    """
    plan || (s *= "blocks = $(repr(blocks))\n")
    s *= """
    [targets]
    initial_nev = $(NEV[N])
    max_nev = 4000
    guard = 1.0e-5
    """
    plan || (s *= "source_delta_max = 6.2\n")
    s *= """
    [kk]
    cache = $(repr(cache))
    [threads]
    native = 8
    tile = 64
    """
    plan || (s *= "[ope]\nhalf = true\n")
    s
end
