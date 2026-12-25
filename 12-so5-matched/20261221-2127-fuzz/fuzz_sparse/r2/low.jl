# SO5-contact-v2. Package flavours 1,2,3,4 map to physical 0,1,3,2.
using FuzzifiED, Random, LinearAlgebra, Printf
const KK = FuzzifiED.KrylovKit
BLAS.set_num_threads(1)
FuzzifiED.SilentStd = true
FuzzifiED.NumThreads = parse(Int, ENV["SLURM_CPUS_PER_TASK"])
@assert VERSION==v"1.11.7" && pkgversion(FuzzifiED)==v"2.0.1" && pkgversion(KK)==v"0.10.4"
@assert Threads.nthreads()==BLAS.get_num_threads()==1
const BLOCK = 4
const NEV = 8
const E_TOL = 1e-9
const Q_TOL = 5e-8
const SEED = 20261221
const SEPARATION = 1e-7

function model(n)
    @assert n in (5,8)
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

function low_end(a,seed)
    rng = Xoshiro(seed)
    initial = KK.Block([randn(rng,a.dimd) for _ in 1:BLOCK])
    alg = KK.BlockLanczos(krylovdim=64,tol=5e-12,qr_tol=1e-13,verbosity=0)
    e,v,info = KK.eigsolve(x->a*x,initial,NEV,:SR,alg)
    @assert info.converged>=NEV && issorted(e) && all(isfinite,e)
    @assert all(isfinite,info.normres[1:NEV]) && maximum(info.normres[1:NEV])<E_TOL
    e = e[1:NEV]
    x = hcat(v[1:NEV]...)
    @assert norm(x'*x-I,Inf)<1e-10
    err = maximum(norm(a*x[:,i]-e[i]*x[:,i]) for i in 1:NEV)
    @assert err<E_TOL
    (;e,x,err,ops=info.numops,it=info.numiter)
end

function sector(m,c,channel,p,seed)
    t0 = time_ns()
    sgns,syms = signs(m,channel,p)
    b = Basis(c,sgns,syms)
    @assert b.dim>64
    t1 = time_ns()
    a = OpMat{Float64}(Operator(b,m.h;red_q=1,sym_q=1))
    t2 = time_ns()
    left = low_end(a,seed)
    right = low_end(a,seed+100)
    t3 = time_ns()
    @assert abs(left.e[1]-right.e[1])<1e-10
    stats = (;configs=c.ncf,dim=b.dim,entries=a.nel,operator_bytes=Base.summarysize(a),
              basis_s=(t1-t0)*1e-9,assembly_s=(t2-t1)*1e-9,krylov_pair_s=(t3-t2)*1e-9,
              ops1=left.ops,ops2=right.ops,iter1=left.it,iter2=right.it,
              max_ritz_residual=max(left.err,right.err))
    (;b,sgns,syms,p,left,right,stats)
end

# For an energy cluster with columns X, the null space of
# [(L²-ll)X ; (C₂-cc)X] contains precisely the requested joint eigenspace.
# This SVD only has as many columns as the cluster, never a dense H.
function identify(result,lop,kop,ll,cc,needed)
    e = result.e
    selected = NamedTuple[]
    i = 1
    while i<length(e) && length(selected)<needed
        j = i
        while j<length(e) && e[j+1]-e[i]<=E_TOL
            j += 1
        end
        @assert j<length(e) && j-i+1<BLOCK
        @assert e[j+1]-e[j]>SEPARATION
        x = result.x[:,i:j]
        rx = hcat((lop*x[:,q]-ll*x[:,q] for q in axes(x,2))...)
        ry = hcat((kop*x[:,q]-cc*x[:,q] for q in axes(x,2))...)
        decomp = svd(vcat(rx,ry);full=false)
        @assert all(s->s<Q_TOL || s>0.5,decomp.S)
        keep = findall(<(Q_TOL),decomp.S)
        if !isempty(keep)
            z = x*decomp.V[:,keep]
            @assert norm(z'*z-I,Inf)<1e-10
            # The energy centroid uses only the selected joint subspace.
            vals = diag(decomp.V[:,keep]'*Diagonal(e[i:j])*decomp.V[:,keep])
            push!(selected,(;i,j,x,z,energy=sum(vals)/length(vals)))
        end
        i = j+1
    end
    @assert length(selected)==needed
    selected
end

function compare_subspaces(x,y)
    @assert size(x)==size(y)
    defect = maximum(abs,1 .- svdvals(x'*y))
    @assert defect<1e-10
    defect
end

function targets(m,r,ll,cc,needed,tag)
    l,k = Operator(r.b,m.l),Operator(r.b,m.k)
    a,b = (identify(t,l,k,ll,cc,needed) for t in (r.left,r.right))
    @assert all(abs(a[j].energy-b[j].energy)<1e-10 for j in eachindex(a))
    defect = 0.0
    checks = NamedTuple[]
    for (idx,(u,v)) in enumerate(zip(a,b))
        @assert (u.i,u.j)==(v.i,v.j)
        @assert maximum(abs,r.left.e[1:u.j]-r.right.e[1:v.j])<1e-10
        defect = max(defect,compare_subspaces(u.x,v.x),compare_subspaces(u.z,v.z))
        for (start,hit) in enumerate((u,v))
            for col in axes(hit.z,2)
                push!(checks,certify(m,r.b,r.sgns,r.syms,hit.energy,hit.z[:,col],ll,cc))
            end
            # Store all columns of both the energy and joint-symmetry clusters.
            file = "$(tag)_$(idx)_$(start).sealed"
            open(file*".bin","w") do f
                write(f,hit.x)
                write(f,hit.z)
            end
            open(file*".meta","w") do f
                println(f,"layout=Float64-le-column-major energy_cluster then symmetry_cluster")
                println(f,"basis_dim=",size(hit.x,1),"\nenergy_rank=",size(hit.x,2))
                println(f,"symmetry_rank=",size(hit.z,2),"\nPH=",r.p,"\nL2=",ll,"\nC2=",cc)
                println(f,"energy=",hit.energy,"\nfirst=",hit.i,"\nlast=",hit.j)
            end
        end
    end
    quality = (;max_H=maximum(t.hres for t in checks),max_L2=maximum(t.lres for t in checks),
               max_C2=maximum(t.cres for t in checks),max_discrete=maximum(t.dres for t in checks),
               max_subspace_defect=defect)
    (;left=[t.energy for t in a],right=[t.energy for t in b],first=a[1].i,
     first_rank=size(a[1].x,2),quality)
end

function mark(name)
    open("progress.status","a") do f
        println(f,name)
    end
end

function singlets(m)
    c = configs(m,0)
    m.n==5 && @assert c.ncf==2420
    minus = sector(m,c,:scalar,-1,SEED)
    mark("negative_scalar_branch_converged")
    GC.gc()
    plus = sector(m,c,:scalar,1,SEED+1)
    mark("positive_scalar_branch_converged")
    GC.gc()
    @assert abs(plus.left.e[1]-minus.left.e[1])>SEPARATION
    p = plus.left.e[1]<minus.left.e[1] ? 1 : -1
    @assert p==(plus.right.e[1]<minus.right.e[1] ? 1 : -1)
    s = targets(m,p==1 ? plus : minus,0,0,2,"singlet")
    @assert s.first==1 && s.first_rank==1
    (;s,p,minus=minus.stats,plus=plus.stats)
end

function current(m,p)
    # Only one physical weight is needed. The two zero-weight Cartan
    # components were checked separately in the N=5 sparse validation.
    r = sector(m,configs(m,1),:raising,p,SEED+2)
    mark("current_branch_converged")
    GC.gc()
    j = targets(m,r,2,3,1,"current")
    (;j,stats=r.stats)
end

function target_summary(energies,j)
    e0,es = energies
    s,g = es-e0,only(j)-e0
    @assert min(s,g)>E_TOL
    d = 2*s/g
    @assert all(isfinite,(e0,s,g,d))
    (e0,s,g,d)
end

function main(n)
    @assert n in (5,8) && Base.ENDIAN_BOM==0x04030201
    t = time_ns()
    m = model(n)
    s = singlets(m)
    mark("singlets_certified")
    GC.gc()
    c = current(m,s.p)
    mark("current_certified")
    a,b = target_summary(s.s.left,c.j.left),target_summary(s.s.right,c.j.right)
    @assert maximum(abs.(a.-b))<1e-10
    sec = (time_ns()-t)*1e-9
    for (name,pred) in zip(("start1","start2"),(a,b))
        open(name*".sealed.json","w") do f
            @printf(f,"{\"E0\":%.17g,\"S\":%.17g,\"J\":%.17g,\"Delta\":%.17g}\n",pred[1],pred[2],pred[3],pred[4])
        end
    end
    open("metrics.txt","w") do f
        println(f,"n=",n,"\nthreads=",FuzzifiED.NumThreads,"\npipeline_s=",sec)
        println(f,"peak_kib=",Sys.maxrss()÷1024,"\ndual_start_agreement=true")
        println(f,"target_clusters_closed=true\nfull_weight_residual_gate=true")
        for (name,record) in pairs((;minus=s.minus,plus=s.plus,current=c.stats,
                                      singlet_check=s.s.quality,current_check=c.j.quality))
            for (key,val) in pairs(record)
                println(f,name,"_",key,"=",val)
            end
        end
    end
    mark("both_starts_sealed")
end
main(parse(Int,only(ARGS)))
