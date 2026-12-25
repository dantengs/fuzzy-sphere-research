using O5Vector, LinearAlgebra, SparseArrays

for (L,M,q1,parity) in ((0,0,0,0),(1,0,0,0))
    cs=O5Vector.ExactLContext(4); cp=O5Vector.ExactLContext(4)
    s=O5Vector.build_exact_l_space(4;L,M,q1,parity,context=cs)
    t=O5Vector.build_exact_l_space(4;L,M,q1,parity,context=cp)
    for (name,terms) in (("density",cs.terms.density),("gradient",cs.terms.gradient),
                         ("field",cs.terms.field),("C2",cs.terms.C2))
        A=O5Vector.exact_operator(s,s,terms,0;parallel=false)
        B=O5Vector.exact_operator(t,t,terms,0;parallel=true)
        d=norm(A-B)
        println((L,q1,parity,name,dim=length(s),diff=d))
        if d>1e-12
            D=abs.(A-B); droptol!(D,1e-12)
            println("  nnz(D)=",nnz(D)," max=",maximum(D.nzval))
            I,J,V=findnz(D)
            for k in 1:min(10,length(V))
                println("   A[",I[k],",",J[k],"]=",A[I[k],J[k]]," B=",B[I[k],J[k]])
            end
        end
    end
end
