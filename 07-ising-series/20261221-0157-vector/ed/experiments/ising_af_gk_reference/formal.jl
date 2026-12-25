# Formal N=2 worker. No auxiliary solver or numerical input files.
import FuzzifiED
using FuzzifiED: Confs, GetNeQNDiag, Basis, Term, Operator, OpMat
using LinearAlgebra

const LABELS = ("L0+", "L0-", "L1+", "L1-")
const COLS = Dict("L0+" => [1,2], "L0-" => [3], "L1-" => [4])
const TOL = 1e-10
const residuals = Dict(String(k) => 0.0 for k in split(
    "hermiticity commutators orthonormality projection completeness eigenpairs imaginary exponential spectral"))
const failures = String[]

# Private protocol contains only controlled ASCII strings and finite data.
function encode(x::AbstractString)
    occursin(r"^[A-Za-z0-9_+ ./=:-]*\z", x) || error("protocol string")
    return string('"', x, '"')
end
encode(x::Real) = isfinite(x) ? string(x) : error("nonfinite")
encode(x::AbstractVector) = "[" * join(encode.(x), ",") * "]"
encode(x::AbstractMatrix) = encode(collect(eachrow(x)))
encode(x::AbstractDict) = "{" * join((encode(k)*":"*encode(v) for (k,v) in x), ",") * "}"
function emit(stage, data)
    println(encode(Dict("stage"=>stage, "data"=>data, "residuals"=>residuals, "failures"=>failures)))
    flush(stdout)
end

function check(category, name, delta)
    err = category == "spectral" ? maximum(abs, delta; init=0.0) : norm(delta)
    isfinite(err) || error("nonfinite residual")
    residuals[category] = max(residuals[category], err)
    err > TOL && push!(failures, category*"/"*name)
end

function compare(name, expected, found; lost=false)
    gap = length(expected) - length(found)
    if lost || gap != 0
        push!(failures, "$name unmatched missing=$(max(gap,0)) extra=$(max(-gap,0)) rank_loss=$lost")
    else
        check("spectral", name, expected - found)
    end
end

function symmetric(name, a)
    check("hermiticity", name, a-a')
    check("imaginary", name, imag.(a))
    real.(a)
end

function solve(name, a)
    b = symmetric(name, a)
    vals, vecs = eigen(Symmetric((b+b')/2))
    check("eigenpairs", name, b*vecs-vecs*Diagonal(vals))
    check("orthonormality", name, vecs'*vecs-I)
    vals, vecs
end

function model()
    cfs = Confs(4, [2], [GetNeQNDiag(4)]; num_th=1, disp_std=false)
    bs = Basis(cfs)
    bs.dim == 6 && length(unique(cfs.conf)) == 6 || error("basis size")
    function dense(name, terms)
        op = Operator(bs, bs, terms; red_q=0, sym_q=0)
        mat = OpMat(op; type=ComplexF64, num_th=1, disp_std=false)
        a = Matrix(mat; num_th=1)
        check("imaginary", name, imag.(a))
        real.(a)
    end
    hop(a,b,w=1.0) = Term(w, [1,a,0,b])
    flip(i,w) = [hop(2i+1,2i+2,w), hop(2i+2,2i+1,w)]
    terms = vcat(flip(0,-3.16), flip(1,-3.16))
    for a in 0:1, b in 0:1, i in 0:1, j in 0:1
        direct = (a == i && b == j)
        exchange = (a == j && b == i)
        u = (9.5*(direct+exchange) + 2.0*(direct-exchange))/2
        iszero(u) || push!(terms, Term(u, [1,2a+1,1,2b+2,0,2j+2,0,2i+1]))
    end
    h = dense("H", terms)
    m = dense("M", [hop(o,o,div(o-1,2)-0.5) for o in 1:4])
    plus = dense("ladder", [hop(3,1), hop(4,2)])
    l2 = plus'*plus + m*m + m
    function swap(i)
        ops = vcat(flip(i,1.0), [hop(k,k,-1.0) for k in (2i+1,2i+2)])
        I + dense("swap", ops)
    end
    x = swap(0)*swap(1)
    check("commutators","ladder",plus*plus'-plus'*plus-2m)
    check("commutators","H_ladder",h*plus-plus*h)
    check("commutators","X_ladder",x*plus-plus*x)

    # The ascending creator determinant |1,2> fixes the common phase.
    # |a,b><1,2| = c+a c+b c2 c1 in this fixed-number space.
    seed = only(findall(==(3), cfs.conf))
    dets = Dict{Tuple{Int,Int},Vector{Float64}}()
    for a in 1:3, b in (a+1):4
        col = dense("transfer", [Term(1.0, [1,a,1,b,0,2,0,1])])[:,seed]
        mask = (1 << (a-1)) | (1 << (b-1))
        check("projection","occupation",abs.(col) - Float64.(cfs.conf .== mask))
        dets[(a,b)] = col
    end
    function determinant(s,t)
        sum((s^f*t^g/2)*dets[(1+f,3+g)] for f in 0:1, g in 0:1)
    end
    a, b = determinant(1,-1), determinant(-1,1)
    v = hcat(determinant(1,1), determinant(-1,-1), (a+b)/sqrt(2), (a-b)/sqrt(2))
    h,m,l2,x,v
end

function resolve(h,m,l2,x)
    ops = [h,m,l2,x]
    for (i,a) in enumerate(ops)
        symmetric("operator$i",a)
        for j in 1:i-1
            check("commutators","op$i/$j",a*ops[j]-ops[j]*a)
        end
    end
    check("projection","X",x*x-I)
    check("projection","M",m*(m*m-I))
    check("projection","L2",l2*(l2-2I))
    total = zeros(size(h))
    basis = zeros(size(h,1),0)
    energies = Float64[]
    spectra = Dict{String,Vector{Float64}}()
    counts = Dict{String,Int}()
    projectors = Dict{String,Matrix{Float64}}()
    for label in LABELS
        ell = label[2] == '1' ? 1 : 0
        parity = endswith(label,"+") ? 1 : -1
        angular = ell == 1 ? l2/2 : I-l2/2
        counts[label] = 0
        for z in (0,-1,1)
            key = "$label/M$z"
            pm = z == 0 ? I-m*m : (m*m+z*m)/2
            p = pm*angular*(I+parity*x)/2
            total += p
            check("projection",key,p*p-p)
            check("commutators",key,h*p-p*h)
            d,b = solve(key*"/P",p)
            q = b[:,d .> 0.5]
            r = size(q,2)
            counts[label] += r
            check("projection",key*"/rank",tr(p)-r)
            check("projection",key*"/range",p-q*q')
            vals = Float64[]
            if r > 0
                vals,rotation = solve(key,q'*h*q)
                v = q*rotation
                check("projection",key*"/M",m*v-z*v)
                check("projection",key*"/L",l2*v-ell*(ell+1)*v)
                check("projection",key*"/X",x*v-parity*v)
                check("eigenpairs",key,h*v-v*Diagonal(vals))
                basis = hcat(basis,v)
                append!(energies,vals)
            end
            if z == 0
                projectors[label] = p
                width = length(get(COLS,label,Int[]))
                if r > 0 || width > 0
                    spectra[label] = vals
                end
                gap = width-r
                gap == 0 || push!(failures,"$key missing=$(max(0,gap)) extra=$(max(0,-gap))")
            else
                compare(key,ell == 1 ? get(spectra,label,Float64[]) : Float64[],vals)
            end
        end
    end
    check("completeness","resolution",total-I)
    check("orthonormality","pooled",basis'*basis-I)
    check("completeness","pooled",basis*basis'-I)
    check("eigenpairs","pooled",h*basis-basis*Diagonal(energies))
    spectra,counts,projectors,energies,basis
end

function pencil(key,g,k)
    metric,u = solve(key*"/metric",g)
    keep = metric .> max(1e-12,1e-9*last(metric))
    if !any(keep)
        return metric,Float64[]
    end
    z = u[:,keep]*Diagonal(1 ./ sqrt.(metric[keep]))
    roots,r = solve(key*"/white",z'*k*z)
    c = z*r
    check("orthonormality",key,c'*g*c-I)
    check("eigenpairs",key,k*c-g*c*Diagonal(roots))
    metric,roots
end

function run_ed()
    h,m,l2,x,v = model()
    spectra,counts,p,e,b = resolve(h,m,l2,x)
    dim = size(h,1)
    emit("spectra",Dict("spectra"=>spectra,"dimension"=>dim,"multiplicities"=>counts))
    raw,u = solve("unsplit",h)
    compare("unsplit",raw,sort(e))
    emit("unsplit",Dict("residuals"=>residuals,"failures"=>failures))
    check("orthonormality","V",v'*v-I)
    check("completeness","M0",v*v'-(I-m*m))
    h0 = symmetric("H0",v'*h*v)
    emit("H0",h0)
    projected = Dict{String,Vector{Float64}}()
    for label in LABELS
        haskey(COLS,label) || continue
        ix = COLS[label]
        a = v[:,ix]
        check("projection",label,p[label]*a-a)
        check("completeness",label,a*a'-p[label])
        vals,r = solve("H0/"*label,h0[ix,ix])
        lifted = a*r
        check("eigenpairs",label,h*lifted-lifted*Diagonal(vals))
        projected[label] = vals
        compare("H0/"*label,spectra[label],vals)
    end
    emit("projected",projected)
    for (i,beta) in enumerate((0.02,0.04))
        stage = "finite_$(i-1)"
        half = symmetric(stage*"/half",b*Diagonal(exp.((-beta/2)*e))*b')
        direct = symmetric(stage*"/direct",u*Diagonal(exp.(-beta*raw))*u')
        check("exponential",stage*"/square",half*half-direct)
        w = similar(v)
        for (label,ix) in COLS
            w[:,ix] = p[label]*half*v[:,ix]
        end
        g = symmetric(stage*"/G",w'*w)
        k = symmetric(stage*"/K",w'*h*w)
        check("exponential",stage*"/G",g-v'*direct*v)
        check("exponential",stage*"/K",k-v'*h*direct*v)
        row = Dict{String,Any}("beta"=>beta,"G"=>g,"K"=>k)
        emit(stage*"_matrices",row)
        metric = Dict{String,Vector{Float64}}()
        roots = Dict{String,Vector{Float64}}()
        for label in LABELS
            haskey(COLS,label) || continue
            ix = COLS[label]
            key = stage*"/"*label
            metric[label],roots[label] = pencil(key,g[ix,ix],k[ix,ix])
            lost = length(roots[label]) != length(ix)
            compare(key,spectra[label],roots[label]; lost=lost)
            compare(key*"/H0",projected[label],roots[label]; lost=lost)
        end
        row["metric"],row["roots"] = metric,roots
        emit(stage,row)
    end
    emit("diagnostics",Dict("dimension"=>dim,"multiplicities"=>counts,
                            "residuals"=>residuals,"failures"=>failures))
end

Base.pkgversion(FuzzifiED) == v"2.0.1" || error("package version")
string(Base.PkgId(FuzzifiED).uuid) == "b45b6d2d-92f2-400f-a7df-d2d897927e5f" || error("package UUID")
Threads.nthreads() == 1 && BLAS.get_num_threads() == 1 || error("threads")
println("ED-v3-FuzzifiED-2.0.1")
flush(stdout)
run_ed()
