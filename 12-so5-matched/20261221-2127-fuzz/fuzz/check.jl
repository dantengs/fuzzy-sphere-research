# Independent pair-annihilation map using the binomial wavefunction of
# the maximal orbital-spin channel. Test both two-particle and half filling.
function brute_terms(n,c)
    d = zeros(c.ncf,c.ncf)
    p = zeros(c.ncf,c.ncf)
    for t in 0:2n-2
        a = zeros(1<<(4n),c.ncf)
        for f in 0:2, g in f+1:3
            b = zeros(size(a))
            for i in max(0,t-n+1):min(n-1,t)
                j = t-i
                w = sqrt(binomial(n-1,i)*binomial(n-1,j)/binomial(2n-2,t))
                for (col,x) in enumerate(c.conf)
                    ((x>>(4i+f)) & (x>>(4j+g)) & 1)==1 || continue
                    y,sy = annihilate(x,4i+f)
                    z,sz = annihilate(y,4j+g)
                    b[z+1,col] += w*sy*sz
                end
            end
            d .+= 2*(b'*b)
            if (f,g) in ((0,2),(1,3))
                a .+= b
            end
        end
        p .+= a'*a
    end
    return d,p
end

function test_small()
    n = 3
    c2 = Confs(4n,[2],[GetNeQNDiag(4n)])
    c,u,proj = build(n)
    d,p = contact(n)
    errs = Float64[]
    for b in (c2,c)
        a,q = brute_terms(n,b)
        push!(errs,norm(matrix(Basis(b),d)-a,Inf),norm(matrix(Basis(b),p)-q,Inf))
        if b===c2
            # Six normalized contact channels per t. The coherent pair has norm sqrt(2).
            push!(errs,abs(tr(a)-12*(2n-1)),abs(tr(q)-2*(2n-1)))
            push!(errs,norm(a*a-2a,Inf),norm(q*q-2q,Inf),norm(a*q-2q,Inf))
        end
    end
    @assert maximum(errs)<1e-11
    h,l,k = observables(c,n)
    comm = maximum(norm(x*y-y*x,Inf) for (x,y) in ((h,u),(l,u),(k,u),(h,k),(h,l),(l,k)))
    @assert comm<1e-11
    result = run(n)
    ref = eigvals(Symmetric(Matrix(h)))
    discrepancy = maximum(abs,ref-first.(result.levels))
    @assert discrepancy<1e-10
    open("small.metrics","w") do f
        println(f,"two_particle_dim=",c2.ncf)
        println(f,"N3_half_dim=",c.ncf)
        println(f,"contact_error=",maximum(errs))
        println(f,"commutator_error=",comm)
        println(f,"spectrum_projection_error=",discrepancy)
        println(f,"max_H_residual=",result.metrics.H_res)
    end
end
