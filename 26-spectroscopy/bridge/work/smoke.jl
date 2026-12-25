using Pkg; Pkg.instantiate()
t = time(); using FuzzifiED, KrylovKit
println("load ", time() - t, " s ", pathof(FuzzifiED), " threads ", Threads.nthreads())
