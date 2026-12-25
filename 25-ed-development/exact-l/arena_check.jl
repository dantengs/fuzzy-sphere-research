using O5Vector, SparseArrays, SHA, Printf
function matbytes(A::SparseMatrixCSC)
    io=IOBuffer(); write(io,A.colptr); write(io,A.rowval); write(io,A.nzval); take!(io)
end
function run(N,par)
    ctx=ExactLContext(N)
    println("== N=$N parallel=$par ==")
    for (L,M,q1,parity) in ((0,0,0,0),(1,0,0,0),(2,0,0,0),(0,0,1,1),(1,1,0,0))
        p=prepare_exact_l(N;L,M,q1,parity,context=ctx,parallel=par)
        for (i,A) in enumerate(p.family.terms)
            println("term$i ", bytes2hex(sha256(matbytes(A))))
        end
        println("C2 ", bytes2hex(sha256(matbytes(p.observables.C2))))
    end
end
run(4,true); run(4,false); run(5,true); run(5,false)
# allocation probe: second assembly reuses warm caches, isolates output staging churn
ctx=ExactLContext(5)
prepare_exact_l(5;L=0,M=0,q1=0,parity=0,context=ctx,parallel=true)
GC.gc(true)
a=@allocated prepare_exact_l(5;L=0,M=0,q1=0,parity=0,context=ExactLContext(5),parallel=true)
@printf("N5_L0_fresh_ctx_alloc_bytes=%d\n",a)
GC.gc(true)
b=@allocated prepare_exact_l(5;L=0,M=0,q1=0,parity=0,context=ctx,parallel=true)
@printf("N5_L0_warm_ctx_alloc_bytes=%d\n",b)
