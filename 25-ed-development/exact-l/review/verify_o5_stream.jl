
repo, outdir = ARGS[1], ARGS[2]
mkpath(outdir)
include(joinpath(repo,"scripts","load.jl"))
using O5Vector, LinearAlgebra, SparseArrays, SHA, Printf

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
maxdiff(A,B) = (D=A-B; nnz(D)==0 ? 0.0 : maximum(abs, D))

io = open(joinpath(outdir,"o5_stream.txt"),"w")
if isdefined(O5Vector,:generator_candidate_stream)
    ctx = ExactLContext(4)
    s = prepare_exact_l(4;L=0,M=0,q1=0,parity=0,context=ctx).space
    t = prepare_exact_l(4;L=1,M=0,q1=0,parity=0,context=ctx).space
    lst = generator_candidates(s,t;parallel=false)
    stm = collect(generator_candidate_stream(s,t;parallel=false))
    stmp = collect(generator_candidate_stream(s,t;parallel=true))
    for k in 1:3
        println(io,"stream$k vs list maxdiff=$(maxdiff(lst[k],stm[k])) digest=$(matdigest(lst[k])) streamdigest=$(matdigest(stm[k]))")
        println(io,"stream$k parallel maxdiff=$(maxdiff(lst[k],stmp[k]))")
    end
end
close(io)
println("O5DONE")
