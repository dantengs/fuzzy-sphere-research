# Conditional N=10/15 path only. Never materialize a dense many-body matrix.
function sparse_low(h,l2,v,ids,seed)
    initial = normalize(randn(Xoshiro(seed),size(v,1)))
    values,vecs = GetEigensystem(h,12; tol=1e-12, ncv=40, initvec=initial)
    order = sortperm(values)
    e,z = values[order],vecs[:,order]
    all(isfinite,e) || error("nonfinite ARPACK result")
    norm(z'*z-I) < 1e-7 || error("ARPACK orthogonality")
    result = Dict{Int,Tuple{Float64,Float64}}()
    # Resolve L² within numerically coincident groups before assigning labels.
    i = 1
    while i <= length(e)
        j = i
        while j < length(e) && e[j+1]-e[j] <= 1e-9
            j += 1
        end
        a = z[:,i:j]
        d,r = eigen(Symmetric(a'*(l2*a)))
        for k in eachindex(d)
            u = a*r[:,k]
            hu = h*u
            energy = dot(u,hu)
            level = round(Int,(sqrt(1+4*max(d[k],0.0))-1)/2)
            target = level*(level+1)
            res = max(norm(hu-energy*u),norm(l2*u-target*u))
            if !(res <= 1e-7 && abs(energy-e[i]) <= 1e-7)
                # An unresolved group cannot establish any further minimum.
                return result
            end
            for id in ids
                if ell[id] == level && (!haskey(result,id) || energy < result[id][1])
                    result[id] = (energy,res)
                end
            end
        end
        i = j+1
    end
    result
end

function sparse_time(h,v,beta)
    w,term = copy(v),copy(v)
    early = copy(w)
    for j in 1:48
        term = (-beta/(2j)) * (h*term)
        w += term
        j == 40 && (early = copy(w))
    end
    g,k = w'*w,w'*(h*w)
    g,k,max(norm(g-early'*early),norm(k-early'*(h*early)))
end
