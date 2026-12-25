# Exact characters and reduced tensor Hermiticity, no raw-space operator or H.
using LinearAlgebra, TOML, Test
include("../src/singlet_coordinates.jl")
using .SingletCoordinates
module ExactCharacters
include("../../beta_v0.3.3/research/so5_reduced_20260921/dimensions.jl")
end

function rme_hermiticity(layer)
    worst=0.0
    for ((Lo,Li,k),E) in layer.E
        haskey(layer.E,(Li,Lo,k)) || continue
        for Mi in -Li:Li,q in -k:k
            Mo=Mi+q;abs(Mo)<=Lo || continue
            a=SingletCoordinates.cg0(Li,Mi,k,q,Lo,Mo)
            b=SingletCoordinates.phase(q)*SingletCoordinates.cg0(Lo,Mo,k,-q,Li,Mi)
            worst=max(worst,norm(a*E-b*transpose(layer.E[(Li,Lo,k)])))
        end
    end
    worst
end

reports=Dict{String,Any}[]
@testset "Independent single-R coordinates" begin
    for N in (2,4)
        W=ExactCharacters.weights(N)
        for R in ((0,0),(1,0),(1,1))
            ctx=Context(N;R);p=(2N-ctx.seed_particles)÷2
            layer=build!(ctx,p)
            a,b=R[1]+R[2],R[1]-R[2]
            expected=Dict(L=>m for L in 0:N*N÷2 for m in (ExactCharacters.multiplicity(W,N,L,a,b),) if m>0)
            @test layer.dims==expected
            for lay in ctx.layers,F in values(lay.factors)
                @test length(F.data)==F.rank*(F.rank+1)÷2
            end
            herm=maximum(rme_hermiticity(lay) for lay in ctx.layers)
            number=maximum(get(lay.metrics,"number_operator_error",0.0) for lay in ctx.layers)
            @test herm<2e-9
            @test number<2e-9
            if N==4 && R==(1,1)
                lean=Context(N;R);leanlayer=build!(lean,p;retain_history=false)
                @test leanlayer.dims==layer.dims
                @test all(isempty(q.D) && isempty(q.E) for q in lean.layers[1:end-1])
                @test all(isempty(q.factors) && isempty(q.selected) for q in lean.layers)
                @test all(norm(leanlayer.D[key]-value)<1e-13 for (key,value) in layer.D)
                @test all(norm(leanlayer.E[key]-value)<1e-13 for (key,value) in layer.E)
            end
            factor_bytes=sum(sizeof(F.data) for lay in ctx.layers for F in values(lay.factors);init=0)
            push!(reports,Dict("N"=>N,"R"=>collect(R),"Ne"=>2N,
                "status"=>"PASS_CHARACTER_RANK_AND_RME",
                "dimensions"=>Dict(string(L)=>d for (L,d) in layer.dims),
                "RME_hermiticity_max_error"=>herm,"number_operator_max_error"=>number,
                "all_layers_packed_factor_bytes"=>factor_bytes,
                "final_layer"=>layer.metrics,
                "scope"=>"Exact full-L multiplicities and tensor identities; no full Gram, W, H, Fock lift or spectral solve."))
        end
    end
    @test_throws ArgumentError Context(4;R=(2,0))
    @test_throws ArgumentError Context(6)
end
open(joinpath(@__DIR__,"coordinate_results.toml"),"w") do io
    TOML.print(io,Dict("cases"=>reports,"status"=>"PASS_LOCAL_COORDINATES"))
end
