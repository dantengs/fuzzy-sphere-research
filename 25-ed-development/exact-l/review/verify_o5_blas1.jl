
repo, outdir = ARGS[1], ARGS[2]
mkpath(outdir)
include(joinpath(repo,"scripts","load.jl"))
using O5Vector, LinearAlgebra, SparseArrays, SHA, Printf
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
maxdiff(A,B) = (D=A-B; nnz(D)==0 ? 0.0 : maximum(abs, D))

io = open(joinpath(outdir,"o5.txt"),"w")
for N in (4,6), (L,M,q1,parity) in ((0,0,0,0),(1,0,0,0))
    cs, cp = ExactLContext(N), ExactLContext(N)
    ps = prepare_exact_l(N;L,M,q1,parity,context=cs,parallel=false)
    pp = prepare_exact_l(N;L,M,q1,parity,context=cp,parallel=true)
    println(io,"CASE N=$N L=$L dim=$(length(ps.space)) states_equal=$(ps.space.states==pp.space.states)")
    fsum = sum(norm(A) for A in ps.family.terms)
    println(io,@sprintf("family_norm_sum=%.17e C2_norm=%.17e",fsum,norm(ps.observables.C2)))
    for (i,(A,B)) in enumerate(zip(ps.family.terms,pp.family.terms))
        println(io,"term$i digest=$(matdigest(A)) par_digest=$(matdigest(B)) par_maxdiff=$(maxdiff(A,B))")
    end
    println(io,"C2 digest=$(matdigest(ps.observables.C2)) par_digest=$(matdigest(pp.observables.C2)) par_maxdiff=$(maxdiff(ps.observables.C2,pp.observables.C2))")
    flush(io)
end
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
