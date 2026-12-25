# SO5-contact-v2. Package flavours 1,2,3,4 map to physical 0,1,3,2.
using FuzzifiED, Random, LinearAlgebra, Printf
const KK = FuzzifiED.KrylovKit
BLAS.set_num_threads(1)
FuzzifiED.SilentStd = true
FuzzifiED.NumThreads = 1
@assert VERSION==v"1.11.7" && pkgversion(FuzzifiED)==v"2.0.1" && pkgversion(KK)==v"0.10.4"
@assert Threads.nthreads()==BLAS.get_num_threads()==1
const N = 5
const NEV = 8
const E_TOL = 1e-9
const Q_TOL = 5e-8
const SEED = 20261221

function model(n)
    @assert n==5
    omega = zeros(4,4)
    omega[1,3] = omega[2,4] = 1.0
    h = SimplifyTerms(GetDenIntTerms(n,4,[1.0])-GetPairIntTerms(n,4,[1.0],omega))
    l = GetL2Terms(n,4)
    k = GetC2Terms(n,4,:Sp)
    @assert all(all(isreal(t.coeff) for t in terms) for terms in (h,l,k))
    charges = [GetNeQNDiag(4n),GetLz2QNDiag(n,4),GetFlavQNDiag(n,4,[1,0,-1,0]),
               GetFlavQNDiag(n,4,[0,1,0,-1],2)]
    @assert all(q.modul==1 for q in charges)
    ph = GetParityQNOffd(n,4,[3,4,1,2],[-1,-1,1,1])
    w1 = GetFlavPermQNOffd(n,4,[[1,3]],Dict(1=>-1))
    w2 = GetFlavPermQNOffd(n,4,[[2,4]],Dict(2=>-1))
    x = GetFlavPermQNOffd(n,4,[2,1,4,3])
    r = GetRotyQNOffd(n,4)
    (;n,h,l,k,charges,ph,w1,w2,x,r)
end

function configs(m,weight)
    @assert weight in (0,1)
    Confs(4*m.n,[2*m.n,0,weight,weight],m.charges)
end

function signs(m,channel,p)
    channel==:scalar && return ([p,1,1,1,1], [m.ph,m.w1,m.w2,m.x,m.r])
    channel==:cartan1 && return ([p,-1,1,-1], [m.ph,m.w1,m.w2,m.r])
    channel==:cartan2 && return ([p,1,-1,-1], [m.ph,m.w1,m.w2,m.r])
    # J_0 ~ sum_j m_j (c†_1 c_4 + c†_2 c_3), weight (1,1).
    channel==:raising && return ([p,1,-1], [m.ph,m.x,m.r])
    error("bad channel")
end

function lift_vector(b,v)
    y = zeros(b.cfs.ncf)
    for i in eachindex(y)
        j = b.cfgr[i]
        j>0 || continue
        @assert abs(imag(b.cffac[i]))<1e-13
        y[i] = v[j]*real(b.cffac[i])
    end
    @assert abs(norm(y)-1)<1e-10
    y
end

# Independently apply unprojected operators on the M=0 Cartan-weight basis.
# No dense matrix and no stored sparse Casimir matrices are required.
function certify(m,b,sgns,syms,e,v,ll,cc)
    u = Basis(b.cfs)
    y = lift_vector(b,v)
    opres(t,a) = norm(Operator(u,t;red_q=0,sym_q=0)*y-a*y)
    hres = opres(m.h,e)
    lres = opres(m.l,ll)
    cres = opres(m.k,cc)
    dres = maximum(norm(Transf(u,q)*y-s*y) for (s,q) in zip(sgns,syms))
    @assert hres<E_TOL && max(lres,cres)<Q_TOL && dres<1e-11
    (;hres,lres,cres,dres)
end

function sector(m,c,channel,p,seed)
    t0 = time_ns()
    sgns,syms = signs(m,channel,p)
    b = Basis(c,sgns,syms)
    @assert b.dim>2*NEV
    t1 = time_ns()
    a = OpMat{Float64}(Operator(b,m.h;red_q=1,sym_q=1))
    t2 = time_ns()
    x0 = normalize(randn(Xoshiro(seed),b.dim))
    kd = min(36,b.dim-1)
    e,v,info = KK.eigsolve(x->a*x, x0, NEV, :SR; ishermitian=true,
                            krylovdim=kd,tol=5e-12,verbosity=0)
    @assert info.converged>=NEV && issorted(e) && all(isfinite,e)
    @assert all(isfinite,info.normres[1:NEV])
    @assert maximum(info.normres[1:NEV])<E_TOL
    t3 = time_ns()
    l = Operator(b,m.l)
    k = Operator(b,m.k)
    ll,cc = channel==:scalar ? (0,0) : (2,3)
    matches = Int[]
    lowres = 0.0
    for i in 1:NEV
        vec = v[i]
        @assert abs(norm(vec)-1)<1e-10
        @assert all(abs(dot(v[j],vec))<1e-10 for j in 1:i-1)
        lowres = max(lowres,norm(a*vec-e[i]*vec))
        if norm(l*vec-ll*vec)<Q_TOL && norm(k*vec-cc*vec)<Q_TOL
            push!(matches,i)
        end
    end
    @assert lowres<E_TOL
    # Only use isolated levels; a target touching the Ritz cutoff or an
    # unresolved multiplet is a failed audit, not a reason to drop a state.
    t4 = time_ns()
    function audit(i)
        @assert i<NEV && e[i+1]-e[i]>E_TOL && (i==1 || e[i]-e[i-1]>E_TOL)
        certify(m,b,sgns,syms,e[i],v[i],ll,cc)
    end
    target = channel==:scalar ? first(matches,min(2,length(matches))) : first(matches,1)
    checks = [audit(i) for i in target]
    t5 = time_ns()
    stats = (;ncf=c.ncf,dim=b.dim,stored_entries=a.nel,krylovdim=kd,requested=NEV,
             numops=info.numops,iterations=info.numiter,lowres,
             basis_s=(t1-t0)*1e-9,assembly_s=(t2-t1)*1e-9,krylov_s=(t3-t2)*1e-9,
             classify_s=(t4-t3)*1e-9,unreduced_check_s=(t5-t4)*1e-9)
    (;lowest=e[1],energies=e[target],checks,stats)
end

function run_sparse(seed)
    ta = time_ns()
    m = model(N)
    c = configs(m,0)
    @assert c.ncf==2420
    tb = time_ns()
    neg = sector(m,c,:scalar,-1,seed)
    pos = sector(m,c,:scalar, 1,seed+1)
    p = neg.lowest<pos.lowest ? -1 : 1
    s = p<0 ? neg : pos
    @assert abs(neg.lowest-pos.lowest)>E_TOL
    @assert length(s.energies)==2 && s.energies[1]==s.lowest
    e0,es = s.energies
    ja = sector(m,c,:cartan1,p,seed+2)
    jb = sector(m,c,:cartan2,p,seed+3)
    jr = sector(m,configs(m,1),:raising,p,seed+4)
    ej = only(jr.energies)
    @assert ej>e0+E_TOL
    @assert max(abs(only(ja.energies)-ej),abs(only(jb.energies)-ej))<1e-10
    tc = time_ns()
    allsectors = (;neg,pos,ja,jb,jr)
    checks = vcat((sec.checks for sec in values(allsectors))...)
    residuals = (;H=maximum(t.hres for t in checks),L2=maximum(t.lres for t in checks),
                 C2=maximum(t.cres for t in checks),sym=maximum(t.dres for t in checks))
    targets = (e0,es-e0,ej-e0,2*(es-e0)/(ej-e0))
    @assert all(isfinite,targets)
    (;targets,allsectors,residuals,model_s=(tb-ta)*1e-9,pipeline_s=(tc-ta)*1e-9)
end

function save(result,name)
    e0,s,j,d = result.targets
    open(name*".sealed.json","w") do f
        @printf(f,"{\"E0\":%.17g,\"S\":%.17g,\"J\":%.17g,\"Delta\":%.17g}\n",e0,s,j,d)
    end
    open(name*".metrics","w") do f
        println(f,"model_s=",result.model_s,"\npipeline_s=", result.pipeline_s)
        println(f,"three_current_weights_agree=true")
        println(f,"peak_kib=",Sys.maxrss()÷1024)
        for (key,val) in pairs(result.residuals)
            println(f,"max_",key,"_residual=",val)
        end
        for (label,sec) in pairs(result.allsectors), (key,val) in pairs(sec.stats)
            println(f,label,"_",key,"=",val)
        end
    end
end

function main(mode)
    @assert mode in ("cold","warm")
    r = run_sparse(SEED)
    if mode=="warm"
        GC.gc()
        touch("begin.warm")
        second = run_sparse(SEED+100)
        touch("end.warm")
        @assert maximum(abs.(second.targets .- r.targets))<1e-10
        r = second
    end
    save(r,mode)
    touch(mode*".pass")
end
main(only(ARGS))
