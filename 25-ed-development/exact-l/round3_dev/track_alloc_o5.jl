import O5Vector
using Profile
N = parse(Int, ARGS[1])
ctx0 = O5Vector.ExactLContext(4)
O5Vector.prepare_exact_l(4; L=0, M=0, q1=0, q2=0, parity=0, context=ctx0)
GC.gc(true)
Profile.clear_malloc_data()
ctx = O5Vector.ExactLContext(N)
O5Vector.prepare_exact_l(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
println("TRACKDONE N=$N")
