using Test, LinearAlgebra, SparseArrays, Serialization, TOML
include(joinpath(@__DIR__,"../src/MinimalCFT.jl"))
using .MinimalCFT
BLAS.set_num_threads(1)

mutable struct CountedSparse <: AbstractMatrix{Float64}
    A::SparseMatrixCSC{Float64,Int}
    calls::Int
end
Base.size(A::CountedSparse)=size(A.A)
LinearAlgebra.ishermitian(::CountedSparse)=true
LinearAlgebra.issymmetric(::CountedSparse)=true
function LinearAlgebra.mul!(y,A::CountedSparse,x)
    A.calls+=1;mul!(y,A.A,x)
end
Base.:*(A::CountedSparse,x::AbstractVector)=mul!(similar(x),A,x)

@testset "Target sparse ARPACK and window reuse" begin
    H=CountedSparse(spdiagm(0=>collect(0.:47.)),0)
    s=MinimalCFT.solve_lowest(H,12)
    @test s.E≈collect(0.:11.) atol=1e-10
    @test maximum(s.info.absolute_residuals)<2e-8
    H.calls=0
    w=solve_window(H,3.5;states=s)
    @test H.calls==0
    @test w.E≈collect(0.:3.) atol=1e-10
    @test w.info.guard_states==8
    @test_throws ErrorException solve_window(H,40.;initial=6,maxstates=6)
    @test_throws ErrorException MinimalCFT.solve_lowest(Matrix(H.A),4)
    @test_throws ErrorException MinimalCFT.run_cft("missing", "unused",10,-0.9437)
end

@testset "Minimal CFT/OPE synthetic integration, not a DQCP benchmark" begin
    mktempdir() do tmp
        input=joinpath(tmp,"input");mkpath(input)
        levels=Dict("scalar"=>vcat([0.,1.,2.5,4.],collect(10.:53.)),
                    "stress"=>vcat([3.],collect(10.:56.)),
                    "descendant"=>vcat([2.,5.],collect(10.:55.)),
                    "vector"=>vcat([.8],collect(10.:56.)))
        for k in MinimalCFT.SECTORS
            spec=MinimalCFT.SPECS[k]
            metadata=(N=4,sector=k,coupling=-.7,L=spec.L,C2=spec.C2,rank=48,
                coordinate_id=k*"-synthetic",coordinate_scope="SO5_irrep",
                provenance="synthetic unit test only, not physical SO5 data")
            serialize(joinpath(input,k*".jls"),(H=spdiagm(0=>levels[k]),metadata))
        end
        lambda=sparse([1,1],[2,3],ComplexF64[im,2im],48,48)
        insertion=sparse([1,1,1,1],[1,2,3,4],ComplexF64[2-im,2+3im,3,4],48,48)
        serialize(joinpath(input,"transitions.jls"),(N=4,coupling=-.7,
            scalar_id="scalar-synthetic",descendant_id="descendant-synthetic",
            vector_id="vector-synthetic",lambda,insertion))
        out=joinpath(tmp,"out")
        r=run_cft(input,out,4,-.7)
        @test r["alpha"]≈1 atol=1e-10
        @test r["delta_s"]≈1 atol=1e-10
        @test r["K2_eigenvalues"]≈[0.,0.,0.,24.] atol=1e-8
        @test r["projected_gaps"]≈[0.,1.,4.] atol=1e-8
        @test r["ope_original"]≈sqrt(13/5) atol=1e-8
        @test r["ope_projected"]≈sqrt(13/5) atol=1e-8
        @test isfile(joinpath(out,"summary.toml"))
        @test_throws ErrorException run_cft(input,out,4,-.7)
        # Sparse input metadata must not permit an exact-L-only fallback.
        p=deserialize(joinpath(input,"scalar.jls"))
        serialize(joinpath(input,"scalar.jls"),(H=p.H,metadata=merge(p.metadata,(coordinate_scope="exact-L",))))
        @test_throws ErrorException MinimalCFT.load_sector(input,"scalar",4,-.7)
    end
end
