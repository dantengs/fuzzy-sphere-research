using LinearAlgebra, Serialization, TOML, Random, Test
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
include("raw_helpers.jl")
module OldRME
include("memory_reference_channels.jl")
end
module OldSnapshot
include("memory_reference_snapshot.jl")
end
module OldLabels
include("memory_reference_raw_helpers.jl")
end
BLAS.set_num_threads(1)
function report(out,name,r)
    open(joinpath(out,name*".toml"),"w") do io;TOML.print(io,r;sorted=true);end
    println(name);TOML.print(stdout,r;sorted=true);flush(stdout)
end
function old_adjoint(A)
    blocks=[(out_group=t.input,in_group=oi,coefficient=t.coefficient,
        R13=Matrix(t.right'),R24=Matrix(t.left')) for (oi,ts) in enumerate(A.owners) for t in ts]
    D.tensor_from_blocks(A.target,A.source,blocks;two_rank=A.two_rank,parallel=A.parallel)
end
function check(refpath,out,N)
    mkpath(out);ref=deserialize(refpath)
    # Keep tables for measurement, then strip only the Tower cache explicitly.
    s=D.build_sector(N;strip_transients=false);tower=s.transition_sector.tower
    entries=length(tower.pair_scalar_cache);before=Base.summarysize(s)
    tower.pair_scalar_cache=Dict{Any,Matrix{Float64}}()
    after=Base.summarysize(s)
    report(out,"m19",Dict("N"=>N,"cache_entries_before"=>entries,"sector_graph_before"=>before,
        "sector_graph_after"=>after,"released_bytes"=>before-after,
        "scope"=>"Tower cache roots only; transition tables deliberately retained to avoid crediting M01 twice"))
    @test entries>0 && after<before
    U=D.compact_isometry(s);A=D.hamiltonian(s,-0.8904;compact=true,isometry=U,parallel=true)
    fullH=apply(A,Matrix{Float64}(I,size(A,1),size(A,2)))
    herror=maximum(abs,fullH-ref.H)
    @test herror<1e-10
    # Same prewarmed leaf/gauge context, but fresh scalar cache on every trial.
    cs=unique(D.cluster13(c) for c in s.channels);K=2*(N-1)
    sort!(cs;by=c->(c.ma*c.mb,c.na+c.nb),rev=true)
    c=first(c for c in cs if c.na>0 && c.nb>0 && norm(D.cluster_pair_scalar(tower,c,c,K))>1e-12)
    scalar(f)=begin
        tower.pair_scalar_cache=Dict{Any,Matrix{Float64}}()
        f(tower,c,c,K)
    end
    old=scalar(OldRME.cluster_pair_scalar);new=scalar(D.cluster_pair_scalar)
    oldbytes=minimum(@allocated(scalar(OldRME.cluster_pair_scalar)) for _ in 1:3)
    newbytes=minimum(@allocated(scalar(D.cluster_pair_scalar)) for _ in 1:3)
    report(out,"m22",Dict("N"=>N,"old_allocated_bytes"=>oldbytes,"new_allocated_bytes"=>newbytes,
        "cluster_matrix_error"=>maximum(abs,old-new),"complete_H_error"=>herror,
        "scope"=>"Largest leaf multiplicity cluster pair scalar and complete compact H versus frozen pre-optimization H"))
    @test maximum(abs,old-new)<1e-10 && newbytes<oldbytes
    t=D.observable_sector(s;two_L=2)
    O=D.density_tensor(s,t;two_rank=2,two_M_source=0,two_M_target=0,
        flavour_weights=(1.,-1.,1.,-1.),parallel=true)
    oldadj=old_adjoint(O);newadj=adjoint(O)
    rng=MersenneTwister(23);x=randn(rng,size(O,2));x/=norm(x)
    y=randn(rng,size(O,1));y/=norm(y)
    oldimage=oldadj*y;newimage=newadj*y
    dest=similar(newimage);mul!(dest,newadj,y);mul!(dest,oldadj,y)
    report(out,"m23",Dict("N"=>N,"old_pair_graph_bytes"=>Base.summarysize((O,oldadj)),
        "new_pair_graph_bytes"=>Base.summarysize((O,newadj)),"adjoint_action_error"=>norm(newimage-oldimage),
        "inner_product_error"=>abs(dot(y,O*x)-dot(newimage,x)),
        "old_mul_allocated_bytes"=>minimum(@allocated(mul!(dest,oldadj,y)) for _ in 1:3),
        "new_mul_allocated_bytes"=>minimum(@allocated(mul!(dest,newadj,y)) for _ in 1:3)))
    @test norm(newimage-oldimage)<1e-10 && abs(dot(y,O*x)-dot(newimage,x))<1e-10
    @test Base.summarysize((O,newadj))<Base.summarysize((O,oldadj))
    # Duplicate and complex dependent columns test rank and phase handling.
    blocks=[complex.(ref.V),complex.(ref.V[:,1:8],0.3.*ref.V[:,1:8])]
    oldbasis()=OldSnapshot._snapshot_basis(hcat(blocks...))
    newbasis()=FuzzySphereCore._snapshot_blocks(blocks)
    oldQ=oldbasis();newQ=newbasis()
    fam=D.affine_family(s;compact=true,isometry=U,parallel=true)
    rb=reduced_basis(fam,blocks)
    oldE=eigvals(Hermitian(oldQ'*ref.H*oldQ))
    newE=reduced_states(rb,-0.8904;nev=length(oldE)).E
    report(out,"m25",Dict("N"=>N,"old_allocated_bytes"=>@allocated(oldbasis()),
        "new_allocated_bytes"=>@allocated(newbasis()),"old_rank"=>size(oldQ,2),"new_rank"=>size(newQ,2),
        "basis_error"=>norm(newQ-oldQ),"reduced_energy_error"=>maximum(abs,newE-oldE)))
    @test size(newQ)==size(oldQ) && norm(newQ-oldQ)<1e-10 && maximum(abs,newE-oldE)<1e-10
    V=apply(U,ref.V);C=D.so5_casimir(s;parallel=true)
    states=StateSet(ref.E,complex.(V,0.2.*V)./sqrt(1.04),zeros(length(ref.E)))
    oldlabels=OldLabels.labelled(states,C,D.hamiltonian(s,-0.8904;parallel=true))
    newlabels=labelled(states,C,D.hamiltonian(s,-0.8904;parallel=true))
    gram(X,Y)=real.(diag(X'*Y))
    diagonal(X,Y)=[real(dot(view(X,:,j),view(Y,:,j))) for j in axes(X,2)]
    HV=apply(D.hamiltonian(s,-0.8904;parallel=true),states.V)
    gram(states.V,HV);diagonal(states.V,HV)
    report(out,"m38",Dict("N"=>N,"old_expectation_allocated_bytes"=>@allocated(gram(states.V,HV)),
        "new_expectation_allocated_bytes"=>@allocated(diagonal(states.V,HV)),
        "energy_error"=>maximum(abs,oldlabels.E-newlabels.E),
        "full_H_residual"=>maximum(newlabels.info.absolute_residuals),
        "full_C2_residual"=>maximum(newlabels.C2_residuals)))
    @test maximum(abs,oldlabels.E-newlabels.E)<1e-10
    @test maximum(newlabels.C2_residuals)<2e-5 && maximum(newlabels.info.absolute_residuals)<1e-8
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)
