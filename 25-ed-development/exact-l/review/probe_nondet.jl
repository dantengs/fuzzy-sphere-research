
repo, outfile = ARGS[1], ARGS[2]
include(joinpath(repo,"scripts","load.jl"))
using O5Vector, LinearAlgebra, SparseArrays, SHA
BLAS.set_num_threads(1)
function matdigest(A)
    I,J,V = findnz(A)
    ord = sortperm(collect(zip(J,I)))
    buf = IOBuffer()
    write(buf, Int64(size(A,1))); write(buf, Int64(size(A,2)))
    for k in ord
        write(buf, Int64(I[k])); write(buf, Int64(J[k])); write(buf, V[k])
    end
    bytes2hex(sha256(take!(buf)))
end
io = open(outfile,"w")
# within-process: two fresh contexts, both serial
c1, c2 = ExactLContext(4), ExactLContext(4)
p1 = prepare_exact_l(4;L=0,M=0,q1=0,parity=0,context=c1,parallel=false)
p2 = prepare_exact_l(4;L=0,M=0,q1=0,parity=0,context=c2,parallel=false)
for i in 1:3
    println(io,"withinproc term$i ctx1=$(matdigest(p1.family.terms[i])) ctx2=$(matdigest(p2.family.terms[i]))")
end
# terms-level: digest the simplified term coefficient sequences
t1 = O5Vector.SimplifyTerms(O5Vector.GetComponent(c1.terms.density_obs,1,0))
t2 = O5Vector.SimplifyTerms(O5Vector.GetComponent(c2.terms.density_obs,1,0))
println(io,"nchannels t1=$(length(t1.channels)) t2=$(length(t2.channels))")
for (ch1,ch2) in zip(t1.channels,t2.channels)
    println(io,"coeffs_equal=$(ch1.coefficients==ch2.coefficients) active_equal=$(ch1.signature.active==ch2.signature.active)")
end
close(io)
println("PROBEDONE")
