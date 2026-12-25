using O5Vector, Printf
for N in (6,7)
    for par in (false,true)
        GC.gc(true)
        a=@allocated prepare_exact_l(N;L=0,M=0,q1=0,parity=0,context=ExactLContext(N),parallel=par)
        GC.gc(true)
        b=@allocated prepare_exact_l(N;L=1,M=0,q1=0,parity=0,context=ExactLContext(N),parallel=par)
        @printf("N%d_L0_par%d_alloc=%.1fMB  N%d_L1_par%d_alloc=%.1fMB\n",N,par,a/2^20,N,par,b/2^20)
    end
end
