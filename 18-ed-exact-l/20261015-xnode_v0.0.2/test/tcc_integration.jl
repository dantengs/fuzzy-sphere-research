using Test, LinearAlgebra, Random, KrylovKit
include(joinpath(@__DIR__,"..","src","XNode.jl"))
using .XNode
include(get(ENV,"TCC_SRC",joinpath(@__DIR__,"..","..",".agent-worktrees","Tcc_v021","Tcc_v0.0.1","src","Tcc.jl")))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver
FuzzifiED.SilentStd=true
FuzzifiED.NumThreads=Threads.nthreads()
BLAS.set_num_threads(1)
N = isempty(ARGS) ? 4 : parse(Int,ARGS[1])
spaces=build_segment_spaces(N)
tpl=hamiltonian_template(N)
lib=SegLibrary(builder=:tiled,tile_width=32,workers=Threads.nthreads(),opmat_threads=Threads.nthreads())
rng=MersenneTwister(1427)
worst=0.0
@testset "Real Tcc N=$N full-space owner compute" begin
    for (a,b) in ((0,0),(0,1),(1,1)), L in 0:1
        ss=[spaces[a+1],spaces[b+1]]
        cp=BuildCompSpace(ss,[2N,0,0],2L)
        cp.dim==0 && continue
        sH,fH=segops_shared!(lib,ss,tpl.template)
        H=absorb!(set_g!(BuildCompOperator(cp,tpl.template,sH),tpl,0.8),fH)
        x=randn(rng,cp.dim)
        ref=*(H,x;num_th=Threads.nthreads())
        for mode in (:row1,:row2), P in (1,2,3)
            p=owner_partition(H;ranks=P,mode)
            actual=zeros(cp.dim)
            for r in 1:P
                op=compile_rank(H,p,r;krylov_vectors=20)
                localx=zeros(local_length(op.layout))
                pack_owned!(localx,op.layout,x)
                y=similar(localx)
                local_mul!(y,op,x;scratch=rank_scratch(op))
                unpack_owned!(actual,op.layout,y)
            end
            err=norm(actual-ref)/max(norm(ref),1.0)
            global worst=max(worst,err)
            @test err < 2e-12
        end
        if a==0 && b==1 && L==0
            sel=choose_partition(H;ranks=1,budgets=[2^30],krylov_vectors=40)
            p=sel.partition
            op=compile_rank(H,p,1;krylov_vectors=40)
            ctx=DistContext(SerialTransport(),[cp.dim])
            act=DistributedAction(op,p,ctx;memory_budget_bytes=2^30,vector_slots=40)
            initial=zeros(cp.dim); pack_owned!(initial,op.layout,x)
            v=DistVector(initial,ctx)
            @test norm(act(v).data - (pack_owned!(similar(initial),op.layout,ref))) < 2e-12*max(norm(ref),1.0)
            nev=min(3,cp.dim-1)
            vals,vecs,info=KrylovKit.eigsolve(act,v,nev,:SR;ishermitian=true,krylovdim=min(cp.dim,30),tol=1e-10,maxiter=100)
            @test info.converged>=nev
            # Explicit matrix is small-N reference only; never used by runtime.
            exact=eigvals(Symmetric(Matrix(H)))
            @test vals[1:nev] ≈ exact[1:nev] atol=1e-8
            residual=maximum(norm(act(vecs[k])-vals[k]*vecs[k]) for k in 1:nev)
            @test residual < 1e-8
            @test [dot(vecs[i],vecs[j]) for i in 1:nev,j in 1:nev] ≈ Matrix{Float64}(I,nev,nev) atol=1e-9
            mktempdir() do parent
                path=joinpath(parent,"shards")
                write_shards(path,H,p;budgets=[2^30],krylov_vectors=40,
                    provenance=Dict("N"=>N,"g"=>0.8,"sA"=>a,"sB"=>b,"L"=>L,"Tcc"=>string(TCC_VERSION)))
                loaded=read_shard(path,1)
                @test loaded.operator.matrices==op.matrices
                @test loaded.manifest["symmetry_reduced"]==false
                restored=DistributedAction(loaded.operator,loaded.partition,ctx;
                    memory_budget_bytes=2^30,vector_slots=40)
                @test restored(v).data ≈ act(v).data atol=1e-12
            end
            println("EIGEN_PASS D=",cp.dim," residual=",residual," mode=",p.mode)
        end
    end
end
println("TCC_OWNER_PASS N=",N," worst_relative_action_error=",worst)
