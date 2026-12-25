using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Printf

const nm = 22
const s = (nm - 1) / 2
FuzzifiED.ElementType = Float64
FuzzifiED.NumThreads = 64
BLAS.set_num_threads(16)

function measure(f, name)
    value, seconds, bytes, gc_seconds, _ = @timed f()
    @printf("STEP %-28s seconds=%10.3f alloc_gib=%8.3f gc_s=%7.3f\n",
            name, seconds, bytes / 2.0^30, gc_seconds)
    flush(stdout)
    return value
end

println("MODEL_SETUP_PROFILE JULIA_THREADS=$(Threads.nthreads()) FuzzifiED_workers=$(FuzzifiED.NumThreads) node=$(gethostname())")
flush(stdout)

qnd_pt = measure("qnd") do
    [GetNeQNDiag(nm), GetLz2QNDiag(nm, 1)]
end
sec_pt = stack([[ne1, 0] for ne1 in 0:2:nm])
c = measure("GetElectronMod") do
    GetElectronMod(nm, 1, 1)
end
ps0 = measure("RecoupleAngMom") do
    RecoupleAngMom(s, [2.0])
end
cv0 = measure("ConvPsPot density") do
    ConvPsPot(ps0)
end
cpd_int_0 = measure("CoupleDecomps density") do
    CoupleDecomps([c' * c, c' * c], cv0..., zeros(Int64, 2, 2))
end
cpd_pair_a = measure("CoupleDecomps pair A") do
    CoupleDecomps([c' * c', c * c], ConvPsPot(s, [0, -1/2])...,
                  [2 -2; 0 0])
end
cpd_pair_b = measure("CoupleDecomps pair B") do
    CoupleDecomps([c * c, c' * c'], ConvPsPot(s, [0, -1/2])...,
                  [-2 2; 0 0])
end
den1 = measure("GetDenIntTerms A") do
    GetDenIntTerms(nm, 1, [0, 1/2])
end
den2 = measure("GetDenIntTerms B") do
    GetDenIntTerms(nm, 1, [0, 1/2])
end
cpd_int_1 = measure("combine pair terms") do
    cpd_pair_a + cpd_pair_b +
    SingleSegCouple(2, 1, den1, zeros(Int64, 2)) +
    SingleSegCouple(2, 2, den2, zeros(Int64, 2))
end
pol1 = measure("GetPolTerms A") do
    GetPolTerms(nm, 1)
end
pol2 = measure("GetPolTerms B") do
    GetPolTerms(nm, 1)
end
cpd_h = measure("combine field terms") do
    SingleSegCouple(2, 1, pol1, zeros(Int64, 2)) -
    SingleSegCouple(2, 2, pol2, zeros(Int64, 2))
end
cpd_hmt = measure("combine Hamiltonian") do
    4.75 * cpd_int_0 + cpd_int_1 - 3.16 * cpd_h -
    1000 * one(CoupleDecomps, 2, 2)
end
qnf = measure("parity and rotation") do
    GetParityQNOffd(nm, 1) * GetRotyQNOffd(nm, 1)
end
tms_lzlp_pt = measure("GetLzLpTerms") do
    GetLzLpTerms(nm, 1)
end
println("MODEL_SETUP_COMPLETE channels=$(length(cpd_hmt)) qnd=$(length(qnd_pt)) sectors=$(size(sec_pt, 2)) qnf=$(typeof(qnf)) lzlp=$(length(tms_lzlp_pt))")
