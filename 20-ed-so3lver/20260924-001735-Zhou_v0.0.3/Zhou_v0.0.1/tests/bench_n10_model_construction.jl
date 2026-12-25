# Construction-only replication of scripts/run_so5_n10_original.jl.
# No segment spaces, composite spaces, Hamiltonian matrices, or eigensolves.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using SHA

FuzzifiED.ElementType = Float64
BLAS.set_num_threads(parse(Int, get(ENV, "BENCH_BLAS_THREADS", "16")))

struct CpuTimespec
    sec::Clong
    nsec::Clong
end

function cpu_seconds()
    ts = Ref{CpuTimespec}()
    ccall(:clock_gettime, Cint, (Cint, Ref{CpuTimespec}), 2, ts) == 0 || error("clock_gettime failed")
    return Float64(ts[].sec) + Float64(ts[].nsec) * 1e-9
end

function rss_kib()
    rss = 0
    hwm = 0
    for line in eachline("/proc/self/status")
        if startswith(line, "VmRSS:")
            rss = parse(Int, split(line)[2])
        elseif startswith(line, "VmHWM:")
            hwm = parse(Int, split(line)[2])
        end
    end
    return rss, hwm
end

coeff_pair(z, rounded) = rounded ?
    (abs(real(z)) < 1e-13 ? 0.0 : round(real(z); sigdigits=13),
     abs(imag(z)) < 1e-13 ? 0.0 : round(imag(z); sigdigits=13)) :
    (reinterpret(UInt64, Float64(real(z))), reinterpret(UInt64, Float64(imag(z))))

function canonical(x, rounded)
    if x isa FuzzifiED.Terms
        return sort([(Tuple(t.cstr), coeff_pair(t.coeff, rounded)) for t in x]; by=first)
    elseif x isa FuzzifiED.AngModes
        a = x.stored_q ? x : FuzzifiED.StoreComps(deepcopy(x))
        return (a.l2m, [(k, canonical(a.comps[k], rounded)) for k in sort(collect(keys(a.comps)))])
    elseif x isa FuzzifiED.SO3lver.CoupleDecomps
        rows = [(Tuple(vec(c.ch)), Tuple(vec(c.sec)), coeff_pair(c.coeff, rounded),
                 [a === :Identity ? "Identity" : canonical(a, rounded) for a in c.amd]) for c in x]
        return sort(rows; by=repr)
    elseif x isa Tuple
        return map(y -> canonical(y, rounded), x)
    elseif x isa AbstractDict
        return [(canonical(k, rounded), canonical(x[k], rounded)) for k in sort(collect(keys(x)))]
    elseif x isa AbstractVector
        return map(y -> canonical(y, rounded), x)
    elseif x isa Number
        return coeff_pair(x, rounded)
    else
        return repr(x)
    end
end

digest(x, rounded) = bytes2hex(sha256(repr(canonical(x, rounded))))

function stage(label, pass, f)
    cpu0 = cpu_seconds()
    t = @timed f()
    cpu = cpu_seconds() - cpu0
    result = t.value
    exact = digest(result, false)
    physical = digest(result, true)
    rss, hwm = rss_kib()
    println("STAGE\t", pass, "\t", label, "\t", t.time, "\t", cpu,
            "\t", rss, "\t", hwm, "\t", t.bytes, "\t", exact, "\t", physical)
    flush(stdout)
    return result
end

function construct(pass)
    nm = 10
    nf = 2
    s = (nm - 1) / 2
    pairmat = [0 1; 0 0]
    denmat = [1 0; 0 1]

    lzlp = stage("GetLzLpTerms", pass, () -> GetLzLpTerms(nm, nf))
    c2_pt = stage("GetC2Terms_segment", pass, () -> GetC2Terms(nm, nf, :SU))
    delta = stage("GetPairingMod", pass, () -> GetPairingMod(nm, nf, pairmat))
    den = stage("GetDensityMod", pass, () -> GetDensityMod(nm, nf, denmat))

    den1 = stage("GetDenIntTerms_1", pass, () -> GetDenIntTerms(nm, nf))
    den2 = stage("GetDenIntTerms_2", pass, () -> GetDenIntTerms(nm, nf))
    nn_a = stage("SingleSegCouple_nn_A", pass, () -> SingleSegCouple(2, 1, den1, [0, 0, 0]))
    nn_b = stage("SingleSegCouple_nn_B", pass, () -> SingleSegCouple(2, 2, den2, [0, 0, 0]))
    rec = stage("RecoupleAngMom_nn", pass, () -> RecoupleAngMom(s, [1]))
    nn_cross = stage("CoupleDecomps_nn", pass,
                     () -> CoupleDecomps([den, den], ConvPsPot(rec)..., [0 0; 0 0; 0 0]))
    cpd_nn = nn_a + nn_b + 2 * nn_cross

    pair1 = stage("GetPairIntTerms_1", pass, () -> GetPairIntTerms(nm, nf, pairmat))
    pair2 = stage("GetPairIntTerms_2", pass, () -> GetPairIntTerms(nm, nf, pairmat))
    pair_a = stage("SingleSegCouple_pair_A", pass, () -> SingleSegCouple(2, 1, pair1, [0, 0, 0]))
    pair_b = stage("SingleSegCouple_pair_B", pass, () -> SingleSegCouple(2, 2, pair2, [0, 0, 0]))
    pair_cross1 = stage("CoupleDecomps_pair_dag_delta", pass,
                        () -> CoupleDecomps([delta', delta], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]))
    pair_cross2 = stage("CoupleDecomps_pair_delta_dag", pass,
                        () -> CoupleDecomps([delta, delta'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0]))
    cpd_pair = pair_a + pair_b + pair_cross1 + pair_cross2
    hmt = cpd_nn - 0.9437 * cpd_pair

    c2sg1 = stage("GetC2Terms_global_A", pass, () -> GetC2Terms(nm, nf, :SU))
    pol1 = stage("GetPolTerms_global_A", pass, () -> GetPolTerms(nm, nf))
    c2sg = c2sg1 + (4 - 2) / 4 * pol1
    c2_a = stage("SingleSegCouple_C2_A", pass, () -> SingleSegCouple(2, 1, c2sg, [0, 0, 0]))
    c2_b = stage("SingleSegCouple_C2_B", pass, () -> SingleSegCouple(2, 2, c2sg, [0, 0, 0]))
    c2_nn = stage("CoupleDecomps_C2_nn", pass,
                  () -> CoupleDecomps([den, den],
                      ConvPsPot(Dict([2s - l => -0.5 for l = 0:2s]))..., [0 0; 0 0; 0 0]))
    c2_pair1 = stage("CoupleDecomps_C2_pair_dag_delta", pass,
                     () -> CoupleDecomps([delta', delta],
                         ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [2 -2; 0 0; 0 0]))
    c2_pair2 = stage("CoupleDecomps_C2_pair_delta_dag", pass,
                     () -> CoupleDecomps([delta, delta'],
                         ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [-2 2; 0 0; 0 0]))
    cpd_c2 = c2_a + c2_b + c2_nn + c2_pair1 + c2_pair2
    # Each constituent stage already has an exact and tolerance-normalized hash.
    # Re-serializing the full combined operator repeats large angular-mode data.
    println("FINAL\t", pass, "\t", length(hmt), "\t", length(cpd_c2))
    flush(stdout)
    return nothing
end

println("META\tvariant=", get(ENV, "BENCH_VARIANT", "unknown"),
        "\tthreads=", Threads.nthreads(), "\tblas=", BLAS.get_num_threads(),
        "\thost=", get(ENV, "SLURMD_NODENAME", "unknown"))
println("COLUMNS\tpass\tstage\twall_s\tcpu_s\trss_kib\thwm_kib\talloc_bytes\texact_sha256\tphysical_sha256")
flush(stdout)
construct("warmup")
for pass in 1:3
    GC.gc()
    construct(string(pass))
end
