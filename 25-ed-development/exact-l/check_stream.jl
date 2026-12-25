using O5Vector, LinearAlgebra

ctx=O5Vector.ExactLContext(6)
s=O5Vector.build_exact_l_space(6;L=0,context=ctx)
t=O5Vector.build_exact_l_space(6;L=1,context=ctx)

# eagerly-built reference semantics unchanged
all=O5Vector.generator_candidates(s,t;parallel=true,num_th=4)

# single-candidate constructor matches elementwise
for k in 1:3
    one=O5Vector.generator_candidate(s,t,k;parallel=true,num_th=4)
    println("k=",k," diff=",norm(one-all[k]))
end

# stream is lazy: each element materializes only on advance, and matches
stream=O5Vector.generator_candidate_stream(s,t;parallel=true,num_th=4)
i=0
for cand in stream
    global i
    i+=1
    println("stream i=",i," diff=",norm(cand-all[i]))
end
@assert i==3

# k=4 rejected
try
    O5Vector.generator_candidate(s,t,4)
    println("ERROR: k=4 accepted")
catch e
    println("k=4 correctly throws: ",e)
end
