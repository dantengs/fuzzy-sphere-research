# Independent bit-string ED oracle. Only enabled for N <= 4, never used as a
# DMRG starting wavefunction. Orbital i corresponds to bit i-1.
function sector_configs(charges, target)
    no = length(charges[1]); out = UInt64[]
    function walk(i, rem, bits)
        if i > no
            all(iszero, rem) && push!(out,bits)
            return
        end
        for a in 1:4
            lo=sum(min(0,charges[a][j]) for j in i:no)
            hi=sum(max(0,charges[a][j]) for j in i:no)
            lo <= rem[a] <= hi || return
        end
        walk(i+1,rem,bits)
        walk(i+1,ntuple(a->rem[a]-charges[a][i],4),bits | (UInt64(1)<<(i-1)))
    end
    walk(1,Tuple(target),UInt64(0)); out
end

"Find one product state with exact charges without enumerating the Hilbert space."
function initial_occupations(charges,target,seed)
    no=length(charges[1]); rng=MersenneTwister(seed)
    failed=Set{NTuple{5,Int}}(); occ=zeros(Int,no)
    lo=[sum(min(0,charges[a][j]) for j in i:no;init=0) for a in 1:4,i in 1:no+1]
    hi=[sum(max(0,charges[a][j]) for j in i:no;init=0) for a in 1:4,i in 1:no+1]
    function walk(i,rem)
        all(a->lo[a,i]<=rem[a]<=hi[a,i],1:4) || return false
        i>no && return all(iszero,rem)
        key=(i,rem...); key in failed && return false
        for n in (rand(rng,Bool) ? (0,1) : (1,0))
            occ[i]=n
            walk(i+1,ntuple(a->rem[a]-n*charges[a][i],4)) && return true
        end
        push!(failed,key); false
    end
    walk(1,Tuple(target)) || error("empty quantum number sector $target")
    occ
end

function term_action(bits::UInt64,cstr)
    phase=1; b=bits
    for k in length(cstr)-1:-2:1
        kind=cstr[k]; i=cstr[k+1]
        kind == -1 && continue
        mask=UInt64(1)<<(i-1); occupied=!iszero(b & mask)
        ((kind==1 && occupied)||(kind==0 && !occupied)) && return nothing
        isodd(count_ones(b & (mask-1))) && (phase=-phase)
        b=xor(b,mask)
    end
    b,phase
end

function fock_matrix(terms,configs)
    ids=Dict(b=>i for (i,b) in enumerate(configs)); I=Int[]; J=Int[]; V=Float64[]
    for (j,b) in enumerate(configs), t in terms
        abs(imag(t.coeff))<1e-12 || error("complex oracle term")
        x=term_action(b,t.cstr); x===nothing && continue
        c,sgn=x; i=get(ids,c,0)
        i==0 && error("operator left selected sector")
        push!(I,i);push!(J,j);push!(V,real(t.coeff)*sgn)
    end
    A=sparse(I,J,V,length(configs),length(configs))
    norm(A-A',Inf)<1e-9 || error("oracle not Hermitian")
    A
end

function exact_sector(model,target)
    model.N<=4 || error("full ED oracle restricted to N <= 4")
    configs=sector_configs(model.charges,target)
    H=fock_matrix(model.H,configs); L=fock_matrix(model.L2,configs); C=fock_matrix(model.C2,configs)
    F=eigen(Symmetric(Matrix(H))); U=F.vectors; E=F.values
    # Resolve genuine degenerate eigenspaces of the PHYSICAL Hamiltonian.
    i=1
    while i<=length(E)
        j=i
        while j<length(E) && abs(E[j+1]-E[i])<1e-9; j+=1; end
        if j>i
            W=U[:,i:j]; G=eigen(Symmetric(W'*(C+sqrt(2)*L)*W)); U[:,i:j]=W*G.vectors
        end
        i=j+1
    end
    E=[dot(U[:,j],H*U[:,j]) for j in eachindex(E)]
    order=sortperm(E);E=E[order];U=U[:,order]
    maximum(norm(H*U[:,j]-E[j]*U[:,j]) for j in eachindex(E))<1e-7 || error("ED rotation residual")
    cv=[dot(U[:,j],C*U[:,j]) for j in eachindex(E)]
    lv=[dot(U[:,j],L*U[:,j]) for j in eachindex(E)]
    (;configs,H,L,C,E,U,cv,lv)
end

function mps_coefficients(psi,configs,sites)
    [begin
        t=ITensor(1.0)
        for i in eachindex(sites)
            n=Int((b>>(i-1)) & UInt64(1))+1
            t *= psi[i]*onehot(dag(sites[i])=>n)
        end
        real(scalar(t))
    end for b in configs]
end

function ph_image(b::UInt64,N)
    no=4N; c=(UInt64(1)<<no)-UInt64(1); sg=1
    for o in no:-1:1
        iszero(b & (UInt64(1)<<(o-1))) && continue
        f=mod1(o,4); p=o-f+(3,4,1,2)[f]; mask=UInt64(1)<<(p-1)
        sg *= (-1,-1,1,1)[f] * (isodd(count_ones(c & (mask-1))) ? -1 : 1)
        c &= ~mask
    end
    c,sg
end

function fock_parity(v,configs,N)
    ids=Dict(b=>i for (i,b) in enumerate(configs)); pv=zero(v)
    for (j,b) in enumerate(configs)
        c,s=ph_image(b,N); pv[ids[c]]=s*conj(v[j])
    end
    p=real(dot(v,pv)); (;mean=p,residual=norm(pv-p*v))
end

"Exact four-site PH contractions in a real MPS gauge, without MPS compression."
function mps_parity_dense(psi)
    length(psi)%4==0 || error("four flavours required")
    env=ITensor(1.0)
    for a in 1:4:length(psi)
        A=dense(psi[a])
        for i in a+1:a+3; A*=dense(psi[i]); end
        ss=[ITensors.removeqns(siteind(psi,i)) for i in a:a+3]
        gate=ITensor(Float64,prime.(ss)...,dag.(ss)...)
        for b in UInt64(0):UInt64(15)
            c,sg=ph_image(b,1)
            vin=[Int((b>>(j-1))&1)+1 for j in 1:4]
            vout=[Int((c>>(j-1))&1)+1 for j in 1:4]
            gate[vcat(vout,vin)...]=sg
        end
        env=(env*A)*gate*dag(prime(A))
    end
    p=real(scalar(env))/real(inner(psi,psi))
    (;mean=p,residual=sqrt(max(0.0,1-p^2)))
end
