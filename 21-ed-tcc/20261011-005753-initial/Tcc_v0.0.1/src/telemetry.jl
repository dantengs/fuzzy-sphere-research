# Minimal stage telemetry: wall, process CPU, VmRSS/VmHWM.
function memory_kib()
    isfile("/proc/self/status") || return (-1, -1)
    s = read("/proc/self/status", String)
    g(k) = (m = match(Regex("(?m)^" * k * ":\\s*(\\d+)"), s); m === nothing ? -1 : parse(Int, m[1]))
    (g("VmRSS"), g("VmHWM"))
end

struct _TS; s::Int64; ns::Int64; end
function cpu_seconds()
    Sys.islinux() || return NaN
    x = Ref(_TS(0, 0))
    ccall(:clock_gettime, Cint, (Cint, Ref{_TS}), 2, x) == 0 || return NaN
    x[].s + x[].ns * 1e-9
end

mutable struct Stage
    path::String
end

"""Run f(), append a TSV row (label, wall, cpu, busy cores, rss/hwm after) to st.path."""
function stage!(f, st::Stage, label::AbstractString; detail="")
    c0 = cpu_seconds(); t0 = time(); _, h0 = memory_kib()
    v = f()
    wall = time() - t0; cpu = cpu_seconds() - c0; rss, hwm = memory_kib()
    fresh = !isfile(st.path)
    open(st.path, "a") do io
        fresh && println(io, "label\twall_s\tcpu_s\tbusy_cores\trss_kib\thwm_kib\thwm_before_kib\tthreads\tblas\tdetail")
        println(io, join((label, round(wall; digits=4), round(cpu; digits=3), round(cpu / max(wall, 1e-9); digits=2),
                          rss, hwm, h0, Threads.nthreads(), BLAS.get_num_threads(), replace(string(detail), r"[\t\n]" => " ")), "\t"))
    end
    println("STAGE ", label, " wall=", round(wall; digits=3), " cpu=", round(cpu; digits=1), " hwm_kib=", hwm, " ", detail); flush(stdout)
    v
end
