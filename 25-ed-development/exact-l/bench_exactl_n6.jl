using O5Vector, LinearAlgebra

# Warm compilation on a small Hamiltonian; timings below exclude compile time.
w=O5Vector.prepare_exact_l(4)

function run_case(N,L,parallel,num_th,ctx=nothing)
    fresh=ctx===nothing
    if fresh
        ctx=O5Vector.ExactLContext(N)
    end
    t=@elapsed p=O5Vector.prepare_exact_l(N;L,context=ctx,parallel,num_th)
    chk=sum(norm.(p.family.terms))+norm(p.observables.C2)
    (;fresh=fresh,seconds=t,checksum=chk,dim=length(p.space))
end

println("baseline serial  N=6 L=0 th1: ", run_case(6,0,false,1))
println("baseline par     N=6 L=0 th4: ", run_case(6,0,true,4))
ctx1=O5Vector.ExactLContext(6)
println("baseline serial  N=6 L=0 warm-ctx th1: ", run_case(6,0,false,1,ctx1))
println("baseline par     N=6 L=0 warm-ctx th4: ", run_case(6,0,true,4,ctx1))
ctx2=O5Vector.ExactLContext(6)
println("baseline serial  N=6 L=1 th1: ", run_case(6,1,false,1,ctx2))
println("baseline par     N=6 L=1 th4: ", run_case(6,1,true,4,ctx2))

