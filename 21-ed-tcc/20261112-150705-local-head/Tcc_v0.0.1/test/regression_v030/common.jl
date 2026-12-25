# Paths of the machine running the regression, from the environment:
#   REG_JULIA      julia executable (1.11.7)              REG_PROJECT   environment of the production code
#   REG_DEPOT      JULIA_DEPOT_PATH of that environment   REG_OLD       copy of the production tree Tcc v0.2.7
#   REG_EXTEND, REG_FULLQ, REG_RAWT, REG_LEAN   the production scripts xy_half_extend.jl (53d551e2),
#                  xy_full_sources.jl (7d131f7d), xy_half_rawtarget.jl, xy_half_lean.jl (stageB-v2-lean, e1ed38a0)
reg_path(k) = haskey(ENV, k) ? ENV[k] : error("set $k (see the header of test/regression_v030/common.jl)")
const JULIA = reg_path("REG_JULIA")
const PROJ = reg_path("REG_PROJECT")
const OLD = reg_path("REG_OLD")
const NEW = normpath(joinpath(@__DIR__, "..", ".."))
const EXTEND = reg_path("REG_EXTEND")
const FULLQ = reg_path("REG_FULLQ")
const RAWT = reg_path("REG_RAWT")
# production lean script (e1ed38a0) with only its /proc memory telemetry made portable (Windows has no /proc)
const LEAN_ORIG = reg_path("REG_LEAN")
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
    e = copy(ENV); e["JULIA_DEPOT_PATH"] = reg_path("REG_DEPOT")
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
