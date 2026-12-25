# Ground projection r1. Reuse only the independent Hamiltonian and D.
include("model.jl")

const betas = (0.5, 1.0, 2.0, 4.0)
const n = 5

function reference(h, v1)
    # No M, L, rotation or flavor restriction. All magnetic partners count.
    bs = Basis(Confs(2n, [n], [GetNeQNDiag(2n)]))
    bs.dim == binomial(2n,n) || error("incomplete fixed-number basis")
    d = vec(boundary(bs,n,[1]))
    function dense(terms)
        op = Operator(bs,bs,terms; red_q=0, sym_q=0)
        Matrix(OpMat(op; type=Float64))
    end
    ham = dense(hamiltonian(n,h,v1))
    pol = dense(GetPolTerms(n,2,[0 1;1 0])) / n
    herm = max(norm(ham-ham'),norm(pol-pol'))
    herm <= 1e-10 || error("Hermiticity")
    norm(pol*d-d) <= 1e-10 || error("trial polarization")
    e,u = eigen(Symmetric(ham))
    c = u'*d
    eigen_res = norm(ham*u-u*Diagonal(e))
    orth = norm(u'*u-I)
    # Numerical cluster and conservative support resolution, not an interval proof.
    scale = max(1.0,maximum(abs,e))
    eta = herm + eigen_res + scale*(orth + 10*length(e)*eps(Float64))
    m = count(x -> x-e[1] <= 2*eta, e)
    gap = m < length(e) ? e[m+1]-e[m] : Inf
    p0d = u[:,1:m]*c[1:m]
    a = norm(p0d)
    q = a^2
    da = gap > 2*eta ? min(1.0, orth + 2*eta/(gap-2*eta)) : 1.0
    qlo,qhi = max(0.0,a-da)^2,min(1.0,a+da)^2
    failure = if eigen_res > 1e-9 || orth > 1e-10
        "eigensystem residual"
    elseif gap <= 4*eta
        "ground cluster unresolved"
    elseif a <= da
        "ground overlap absent or below resolution"
    else
        ""
    end
    x0 = isempty(failure) ? dot(p0d,pol*p0d)/q : missing
    ground = (e[1],x0,q,m,qlo,qhi,gap,e[m]-e[1],eta,herm,eigen_res,orth)
    function projected(beta)
        theta = beta/2
        w = u*(exp.(-theta*e).*c)
        z = dot(w,w)
        energy = dot(w,ham*w)/z
        x = dot(w,pol*w)/z
        r = try
            norm(w-exp(-theta*ham)*d)/norm(w)
        catch
            return energy,x,missing,"direct exponential unavailable"
        end
        ok = isfinite(energy) && isfinite(x) && isfinite(z) && z > 0 && r <= 1e-9
        (energy,x,r,ok ? "" : "finite projection check")
    end
    ground,failure,projected
end

reason(ex) = replace(sprint(showerror,ex),r"[,\r\n\x22]" => " ")
cell(x) = ismissing(x) || (x isa Real && !isfinite(x)) ? "" : string(x)

function main(out,source)
    VERSION == v"1.11.7" || error("Julia version")
    Base.pkgversion(FuzzifiED) == v"2.0.1" || error("FuzzifiED version")
    FuzzifiED.SilentStd = true
    BLAS.set_num_threads(1)
    mkdir(out)
    open(joinpath(out,"ground.csv"),"w") do io
        println(io,"p,V0,V1,h,beta,E_beta,x_beta,E0,x0,q,multiplicity,q_low,q_high,cluster_gap,cluster_width,eta,hermiticity,eigen_residual,orthogonality,projection_residual,ground_failure,finite_failure,source,julia,fuzzified")
        for p in 0:8
            h = (2.844,3.160,3.476)[div(p,3)+1]
            v1 = (1.8,2.0,2.2)[mod(p,3)+1]
            ground,why,projected = try
                reference(h,v1)
            catch ex
                (ntuple(_ -> missing,12),reason(ex),nothing)
            end
            for beta in betas
                energy,x,r,msg = try
                    isnothing(projected) ? (missing,missing,missing,why) : projected(beta)
                catch ex
                    (missing,missing,missing,reason(ex))
                end
                row = (p,9.5,v1,h,beta,energy,x,ground...,r,why,msg,source,VERSION,Base.pkgversion(FuzzifiED))
                println(io,join(cell.(row),","))
            end
            flush(io)
        end
    end
end

main(ARGS...)
