# SO5-contact-v2, V0=1. Julia indices 1,2,3,4 correspond to f=0,1,3,2.
using FuzzifiED, LinearAlgebra, SparseArrays, Printf
BLAS.set_num_threads(1)
FuzzifiED.SilentStd = true
FuzzifiED.NumThreads = 1
@assert pkgversion(FuzzifiED) == v"2.0.1" && VERSION == v"1.11.7"
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
const G = 1.0
const EPS_E = 1e-9
const EPS_VEC = 5e-8

function contact(n)
    # Density sums both ordered flavours. Triangular pairing counts each
    # pair once, with equal signs and no factor of 1/sqrt(2).
    omega = zeros(4,4)
    omega[1,3] = omega[2,4] = 1.0
    GetDenIntTerms(n,4,[1.0]), GetPairIntTerms(n,4,[1.0],omega)
end

function matrix(b, terms)
    @assert all(isreal(t.coeff) for t in terms)
    # Compute both triangles to test symmetry before diagonalizing.
    op = Operator(b, terms; red_q=0, sym_q=0)
    a = sparse(Matrix(OpMat{Float64}(op; num_th=1, disp_std=false)))
    @assert norm(a-a',Inf) < 2e-12
    return a
end

function annihilate(x, j) # zero-based site j
    mask = 1 << j
    @assert x & mask != 0
    return xor(x,mask), isodd(count_ones(x & (mask-1))) ? -1 : 1
end

# U|vac> = |full>.  U c†_{j,f} U⁻¹ = (-,-,+,+)_f c_{j,f xor 2}.
function ph_matrix(c)
    idx = Dict(x=>i for (i,x) in enumerate(c.conf))
    rows, signs = Int[], Float64[]
    for x in c.conf
        y, phase = (1<<c.no)-1, 1
        for i in c.no-1:-1:0
            iszero((x >> i) & 1) && continue
            y, s = annihilate(y,xor(i,2))
            phase *= (i%4 < 2 ? -s : s)
        end
        push!(rows,idx[y])
        push!(signs,phase)
    end
    u = sparse(rows,1:c.ncf,signs,c.ncf,c.ncf)
    @assert u == u' && u*u == I
    u
end

function build(n)
    q = [GetNeQNDiag(4n),GetLz2QNDiag(n,4),GetFlavQNDiag(n,4,[1,0,-1,0]),
         GetFlavQNDiag(n,4,[0,1,0,-1],2)]
    c = Confs(4n,[2n,0,0,0],q)
    u = ph_matrix(c)
    ph = GetParityQNOffd(n,4,[3,4,1,2],[-1,-1,1,1])
    proj = Dict{Int,SparseMatrixCSC{Float64,Int}}()
    for p in (-1,1)
        b = Basis(c,[p],[ph])
        rows = findall(>(0), b.cfgr)
        @assert maximum(abs,imag.(b.cffac[rows])) < 1e-13
        t = sparse(rows,b.cfgr[rows],real.(b.cffac[rows]),c.ncf,b.dim)
        @assert norm(t'*t-I,Inf) < 1e-13
        # Fock-vacuum phase may differ by one global sign between conventions.
        sign_u = norm(u*t-t,Inf) < 1e-13 ? 1 : -1
        @assert norm(u*t-sign_u*t,Inf) < 1e-13
        proj[sign_u] = t
    end
    @assert size(proj[1],2)+size(proj[-1],2)==c.ncf
    c,u,proj
end

function observables(c,n)
    d,p = contact(n)
    b = Basis(c)
    h = matrix(b,SimplifyTerms(d - G*p))
    l = matrix(b,GetL2Terms(n,4))
    k = matrix(b,GetC2Terms(n,4,:Sp))
    h,l,k
end

maxnorm(a) = maximum(norm,eachcol(a))
function sectors(h,l,k,u,proj)
    # Integer SO(5) Casimirs at even filling. N<=5 gives L<=12 and
    # L(L+1)<=156, so L²+256*C₂ labels distinct joint eigenspaces.
    levels = Tuple{Float64,Int,Int,Int}[]
    worst = zeros(5)
    for parity in (-1,1)
        t = proj[parity]
        w = Symmetric(Matrix(t'*(l+256*k)*t))
        f = eigen(w)
        lab = round.(Int,f.values)
        @assert maximum(abs,f.values-lab) < EPS_VEC
        @assert norm(f.vectors'*f.vectors-I,Inf) < 1e-10
        for z in unique(lab)
            ll,cc = z%256,z÷256
            ell = round(Int,(sqrt(1+4ll)-1)/2)
            @assert ell*(ell+1)==ll && 0<=ell<=12 && cc>=0
            a = t * f.vectors[:,findall(==(z),lab)]
            e,v = eigen(Symmetric(a'*(h*a)))
            x = a*v
            err = [maxnorm(h*x-x*Diagonal(e)), maxnorm(l*x-ll*x),
                   maxnorm(k*x-cc*x), maxnorm(u*x-parity*x), norm(x'*x-I,Inf)]
            worst .= max.(err,worst)
            append!(levels, [(ei,ll,cc,parity) for ei in e])
        end
    end
    @assert length(levels)==size(h,1) && all(isfinite(x[1]) for x in levels)
    @assert all(worst .< [1e-9,EPS_VEC,EPS_VEC,1e-11,1e-10])
    sort!(levels)
    levels,worst
end

function select_targets(levels)
    e0,l0,c0,p0 = first(levels)
    @assert (l0,c0)==(0,0) && levels[2][1]-e0 > EPS_E
    function first_excited(ll,cc)
        block = [e for (e,l,c,p) in levels if (l,c,p)==(ll,cc,p0) && e-e0>EPS_E]
        @assert !isempty(block)
        cluster = filter(e -> abs(e-first(block))<=EPS_E, block)
        return sum(cluster)/length(cluster),length(cluster)
    end
    es,ns = first_excited(0,0)
    ej,nj = first_excited(2,3)
    @assert iseven(nj) # rank 2 => two zero-weight vectors per adjoint
    return (e0,es,ej,es-e0,ej-e0,2*(es-e0)/(ej-e0),ns,nj,p0)
end

function run(n)
    ta = time_ns()
    c,u,proj = build(n)
    tb = time_ns()
    h,l,k = observables(c,n)
    tc = time_ns()
    levels,res = sectors(h,l,k,u,proj)
    tag = select_targets(levels)
    td = time_ns()
    metrics = (dimension=c.ncf, ph_minus=size(proj[-1],2), ph_plus=size(proj[1],2),
               basis_s=(tb-ta)*1e-9, matrices_s=(tc-tb)*1e-9, spectrum_s=(td-tc)*1e-9,
               pipeline_s=(td-ta)*1e-9, H_res=res[1], L2_res=res[2],
               C2_res=res[3], PH_res=res[4], ortho_err=res[5])
    return (;tag,levels,metrics)
end

function save(result,path)
    e0,es,ej,s,j,ratio,ns,nj,p = result.tag
    open(path*".sealed.json","w") do f
        @printf(f,"{\"N\":5,\"g\":1,\"E0\":%.17g,\"E_S\":%.17g,\"E_J\":%.17g,",e0,es,ej)
        @printf(f,"\"S\":%.17g,\"J\":%.17g,\"Delta\":%.17g,\"ratio\":%.17g,",s,j,ratio,ratio)
        @printf(f,"\"S_mult_M0_q00\":%d,\"J_mult_M0_q00\":%d,\"PH0\":%d}\n",ns,nj,p)
    end
    open(path*".sealed.tsv","w") do f
        println(f,"E\tL2\tC2\tPH_absolute\tPH_relative")
        for (e,ll,cc,ph) in result.levels
            @printf(f,"%.17g\t%d\t%d\t%d\t%d\n",e,ll,cc,ph,p*ph)
        end
    end
    open(path*".metrics","w") do f
        for (k,v) in pairs(result.metrics)
            println(f,k,"=",v)
        end
        println(f,"process_hwm_kib=",Sys.maxrss()÷1024)
        println(f,"blas=",BLAS.get_config())
        println(f,"lib=",FuzzifiED.Libpath)
    end
end

function main(mode)
    if mode=="test"
        include("check.jl")
        Base.invokelatest(test_small)
    elseif mode=="cold"
        save(run(5),"cold")
    elseif mode=="warm"
        base = run(5)
        GC.gc()
        touch("begin.warm")
        hot = run(5)
        touch("end.warm")
        @assert base.tag==hot.tag && base.levels==hot.levels
        save(hot,"warm")
    else
        error("unknown mode")
    end
    touch(mode*".pass")
end
main(only(ARGS))
