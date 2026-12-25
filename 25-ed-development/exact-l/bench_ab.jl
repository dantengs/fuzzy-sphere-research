using O5Vector, LinearAlgebra

w=O5Vector.prepare_exact_l(4)

function timed(f,reps=3)
    ts=Float64[]
    for _ in 1:reps
        t=@elapsed f()
        push!(ts,t)
    end
    sort(ts)[2], ts
end

# Steady-state: shared warm context, all caches filled by a first pass.
ctxw=O5Vector.ExactLContext(6)
O5Vector.prepare_exact_l(6;L=1,context=ctxw)
m,s=timed(()->O5Vector.prepare_exact_l(6;L=1,context=ctxw,parallel=false,num_th=1))
println("L1 warm th1 median: ",m,"  all=",s)
m,s=timed(()->O5Vector.prepare_exact_l(6;L=1,context=ctxw,parallel=true,num_th=4))
println("L1 warm th4 median: ",m,"  all=",s)
m,s=timed(()->O5Vector.prepare_exact_l(6;L=0,context=ctxw,parallel=false,num_th=1))
println("L0 warm th1 median: ",m,"  all=",s)
m,s=timed(()->O5Vector.prepare_exact_l(6;L=0,context=ctxw,parallel=true,num_th=4))
println("L0 warm th4 median: ",m,"  all=",s)

# Fresh context each rep (includes tower/rme/projection warm-up, still warm JIT).
function fresh(parallel,num_th,L)
    ts=Float64[]
    for _ in 1:3
        ctx=O5Vector.ExactLContext(6)
        t=@elapsed O5Vector.prepare_exact_l(6;L,context=ctx,parallel,num_th)
        push!(ts,t)
    end
    sort(ts)[2], ts
end
m,s=fresh(false,1,0); println("L0 fresh th1 median: ",m,"  all=",s)
m,s=fresh(true,4,0);  println("L0 fresh th4 median: ",m,"  all=",s)
m,s=fresh(false,1,1); println("L1 fresh th1 median: ",m,"  all=",s)
m,s=fresh(true,4,1);  println("L1 fresh th4 median: ",m,"  all=",s)
