using O5Vector, LinearAlgebra, Printf
BLAS.set_num_threads(8)
# SO(5) B2 Casimir with T(vector)=1 normalization: C2(p,q) = (p(p+3)+q(q+1))/2
# singlet=0, spinor(0,1)=1, vector(1,0)=2, adjoint(0,2)=3, (2,0)=5
const IRREP_TARGETS = [(0.0,"singlet(0,0)"),(1.0,"spinor(0,1)"),(2.0,"vector(1,0)"),(3.0,"adjoint(0,2)"),(5.0,"(2,0)")]
function count_irreps(ev)
    out = Dict{String,Int}()
    for (t,name) in IRREP_TARGETS
        out[name] = count(e->abs(e-t)<1e-6, ev)
    end
    out
end
for N in (6,7,8)
    ctx = O5Vector.ExactLContext(N)
    for (label,q1,parity) in (("neutral",0,0),("charged",1,1))
        t0=time()
        p = O5Vector.prepare_exact_l(N;L=0,M=0,q1,q2=0,parity,context=ctx)
        d = length(p.space)
        C2 = p.observables.C2
        ev = eigvals(Hermitian(Matrix(C2)))
        counts = count_irreps(ev)
        emax = maximum(ev)
        @printf("N=%d %s dim=%d  singlets=%d (%.1f%%)  vectors=%d  spinors=%d adjoints=%d (2,0)=%d  emax=%.1f  wall=%.0fs\n",
            N, label, d, counts["singlet(0,0)"], 100counts["singlet(0,0)"]/d,
            counts["vector(1,0)"], counts["spinor(0,1)"], counts["adjoint(0,2)"], counts["(2,0)"], emax, time()-t0)
        flush(stdout)
        C2=nothing; ev=nothing; p=nothing; GC.gc(true)
    end
end
