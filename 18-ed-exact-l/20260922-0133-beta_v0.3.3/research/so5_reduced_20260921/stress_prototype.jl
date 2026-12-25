using LinearAlgebra, TOML, Random, Serialization
const CODE=get(ENV,"DQCP_CODE",normpath(joinpath(@__DIR__,"../..")))
pushfirst!(LOAD_PATH,joinpath(CODE,"models")); pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore, SO5DQCP
include(joinpath(@__DIR__,"dimensions.jl"))
const D=SO5DQCP
BLAS.set_num_threads(min(4,Threads.nthreads()))

function rootmatrix(dx,dy)
    gen=[-im*(D.SO5_GAMMAS[a]*D.SO5_GAMMAS[b]-D.SO5_GAMMAS[b]*D.SO5_GAMMAS[a]) for a in 1:5 for b in a+1:5]
    pieces=[vec([D.SO5_CHARGES[f].-D.SO5_CHARGES[g]==(dx,dy) ? T[f,g] : 0im for f in 1:4,g in 1:4]) for T in gen]
    factor=svd(hcat(pieces...)); @assert count(>(1e-10),factor.S)==1
    F=reshape(factor.U[:,1],4,4)
    phase=F[argmax(abs.(F))]; F .*= conj(phase)/abs(phase)
    @assert norm(imag.(F))<1e-12
    F=real.(F)
    for (index,shift) in ((1,dx),(2,dy))
        cartan=Diagonal([q[index] for q in D.SO5_CHARGES])
        @assert norm(cartan*F-F*cartan-shift*F)<1e-12
    end
    F
end

# Direct contraction of the existing interaction factors into the target block.
# No full H matrix and no lifted H action is used to assemble this matrix.
function reduced_component(s,B,tasks;reverse=false)
    r=size(B,2)
    layouts=[zeros(g.dim24,g.dim13,r) for g in s.groups]
    for k in 1:r
        D.gather_layout!([view(t,:,:,k) for t in layouts],s,view(B,:,k))
    end
    h=zeros(r,r)
    for t in tasks
        left=layouts[t.out_group]; right=layouts[t.in_group]
        for b in 1:r
            v=t.R24*view(right,:,:,b)*transpose(t.R13)
            for a in 1:r
                z=t.coefficient*dot(view(left,:,:,a),v)
                h[a,b]+=z
                reverse && (h[b,a]+=z)
            end
        end
    end
    h
end
function timings(A,d;reps=300)
    rng=MersenneTwister(814); x=randn(rng,d); y=zeros(d)
    mul!(y,A,x)
    samples=Float64[]
    for sample in 1:3
        elapsed=@elapsed begin
            for _ in 1:reps; mul!(y,A,x); end
        end
        push!(samples,elapsed/reps)
    end
    minimum(samples)
end

function runprobe(N,out)
    mkpath(out); phases=Dict{String,Float64}(); allstart=time()
    phases["source_basis_and_factors"]=@elapsed begin
        tower=D.Tower(N); D.prepare_highest_weights!(tower)
        s=D.build_sector(N;two_L=4,tower)
        U=D.compact_isometry(s;C=1,X1=1,X2=1,X=1)
        Umat=apply(U,Matrix{Float64}(I,size(U,2),size(U,2)))
    end
    println("basis N=$N raw=$(s.dim) compact=$(size(U,2))"); flush(stdout)
    phases["highest_weight_kernel"]=@elapsed begin
        roots=[rootmatrix(1,-1),rootmatrix(0,2)]
        targets=[D.observable_sector(s;q1=1,q2=-1),D.observable_sector(s;q1=0,q2=2)]
        R=[apply(D.flavour_charge(s,t,F),Matrix{Float64}(I,s.dim,s.dim)) for (t,F) in zip(targets,roots)]
        @assert maximum(norm(imag.(r)) for r in R)<1e-10
        stacked=vcat(real.(R[1]),real.(R[2]))
        fullbasis=nullspace(stacked;atol=1e-10)
        W=nullspace(stacked*Umat;atol=1e-10)
        B=Umat*W
        @assert size(W,2)>0
    end
    phases["direct_reduced_assembly"]=@elapsed begin
        hden=reduced_component(s,B,s.hden_tasks)
        hpair=reduced_component(s,B,s.hpair_base_tasks)+reduced_component(s,B,s.transfer_forward_tasks;reverse=true)
    end
    # Diagonalization receives only the reduced matrices; U/W/B are validation data.
    phases["reduced_full_spectrum"]=@elapsed reduced=eigen(Hermitian(hden-0.9437hpair))
    checks=Dict{String,Float64}()
    phases["independent_full_space_checks"]=@elapsed begin
        A=D.hamiltonian(s,-0.9437)
        Aden=D.BlockAction(s,1.0,0.0); Apair=D.BlockAction(s,0.0,1.0)
        C=D.so5_casimir(s)
        V=B*reduced.vectors
        checks["orthogonality"]=norm(B'*B-I)
        checks["raising_annihilation"]=norm(stacked*B)
        checks["full_H_residual"]=norm(apply(A,V)-V*Diagonal(reduced.values))
        checks["full_C2_residual"]=norm(apply(C,V))
        checks["direct_density_matrix_error"]=norm(hden-B'*apply(Aden,B))
        checks["direct_pair_matrix_error"]=norm(hpair-B'*apply(Apair,B))
        checks["density_invariant_leakage"]=norm(apply(Aden,B)-B*hden)
        checks["pair_invariant_leakage"]=norm(apply(Apair,B)-B*hpair)
        for (i,((dx,dy),F)) in enumerate(zip(((1,-1),(0,2)),roots))
            t=D.build_sector(N;two_L=4,q1=dx,q2=dy,tower)
            for (label,den,pair) in (("density",1.0,0.0),("pair",0.0,1.0))
                hs=apply(D.BlockAction(s,den,pair),Matrix{Float64}(I,s.dim,s.dim))
                ht=apply(D.BlockAction(t,den,pair),Matrix{Float64}(I,t.dim,t.dim))
                checks["root$(i)_$(label)_intertwining"]=norm(ht*R[i]-R[i]*hs)
            end
        end
        hc=Umat'*apply(A,Umat)
        cc=Hermitian(Umat'*apply(C,Umat)); cf=eigen(cc)
        zero=findall(x->abs(x)<1e-8,cf.values); Z=cf.vectors[:,zero]
        @assert length(zero)==size(W,2)
        checks["casimir_projector_error"]=norm(W*W'-Z*Z')
        checks["complete_singlet_spectrum_error"]=maximum(abs.(reduced.values-eigvals(Hermitian(Z'*hc*Z))))
        # Rank-2 density insertion, checked as an operator in two independently obtained bases.
        O=D.density_tensor(s,s;two_rank=4)
        o_direct=B'*apply(O,B)
        Bz=Umat*Z; transform=Bz'*B
        o_reference=transform'*(Bz'*apply(O,Bz))*transform
        checks["density_rank2_insertion_error"]=norm(o_direct-o_reference)
        character=weights(N)
        expected=multiplicity(character,N,2,0,0)
        @assert size(fullbasis,2)==expected
        @assert orbital(character,N,2,0,0)==s.dim
        @assert maximum(values(checks))<2e-8
    end
    compact=D.hamiltonian(s,-0.9437;compact=true,isometry=U)
    phases["compact_matvec_seconds"]=timings(compact,size(U,2))
    phases["reduced_matvec_seconds"]=timings(hden-0.9437hpair,size(W,2))
    phases["total_seconds"]=time()-allstart
    result=Dict("N"=>N,"coupling"=>-0.9437,"raw_dimension"=>s.dim,"compact_dimension"=>size(U,2),
        "singlet_dimension_before_discrete"=>size(fullbasis,2),"target_dimension"=>size(W,2),
        "phases"=>phases,"checks"=>checks,"energies"=>reduced.values,
        "status"=>"PASS_SMALL_N_DIRECT_REDUCED_OPERATOR",
        "limitation"=>"Highest-weight basis uses small-N dense kernel; not scalable recursive CFP construction, not N10-12 validation or full KK/OPE acceptance",
        "reduced_operator_bytes"=>Base.summarysize(hden)+Base.summarysize(hpair),"embedding_bytes"=>Base.summarysize(B))
    open(joinpath(out,"prototype_N$(N).toml"),"w") do io; TOML.print(io,result); end
    serialize(joinpath(out,"reduced_N$(N).jls"),(hden=hden,hpair=hpair,energies=reduced.values))
    write(joinpath(out,"PROTOTYPE_COMPLETE"),"small N checks passed; recursive large N basis remains future work\n")
    println(result); flush(stdout)
end
runprobe(parse(Int,ARGS[1]),ARGS[2])
