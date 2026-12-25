using Test, SHA, LinearAlgebra

# Execute unchanged comparison functions extracted from today's actual source.
# No packages, N=8 operators, Slurm context, or physical solve are loaded.
repo = normpath(joinpath(@__DIR__, "..", "..", "kimi-ds-gemini"))
function source_lines(file, first_line, last_line)
    path = joinpath(repo, "experiments", file)
    include_string(Main, join(readlines(path)[first_line:last_line], "\n"), path)
end
source_lines("n8_pipeline.jl", 10, 12)
source_lines("n8_legacy_regression.jl", 49, 55)
source_lines("n8_atlas_regression.jl", 38, 43)
source_lines("n8_pipeline.jl", 692, 698)
source_lines("n8_legacy_regression.jl", 269, 409)
struct AuditIdentityIsometry <: AbstractMatrix{Float64}
    compact_dimension::Int
end
Base.size(a::AuditIdentityIsometry)=(a.compact_dimension,a.compact_dimension)
Base.getindex(a::AuditIdentityIsometry,i::Int,j::Int)=Float64(i==j)
legacy_tuple_id(tuple)=join(tuple, "_")
source_lines("n8_legacy_regression.jl", 138, 148)
source_lines("n8_legacy_regression.jl", 249, 260)
source_lines("n8_legacy_regression.jl", 712, 863)
source_lines("n8_q11_global_regression.jl", 113, 127)
source_lines("n8_q11_global_regression.jl", 447, 579)
source_lines("n8_atlas_regression.jl", 45, 79)
source_lines("n8_atlas_regression.jl", 316, 330)
source_lines("n8_atlas_regression.jl", 357, 514)

tuple=(1,1,1,1,1)
spec=(name="synthetic", request="q11_synthetic", tag="synthetic", P=1, X=1, Ry=1, target=40)
function compare_three(oldE, newE; c2error=0.0)
    oldraw=[LegacyN8State(tuple,i,0,"singlet",0,c2error,0.0,oldE[i],1) for i in 1:12]
    newraw=[(;physical_tuple=tuple,ell=0,so5_rep="singlet",c2_label=0,l2=0.0,
        energy=newE[i],zero_weight_multiplicity=1,h_residual=0.0,c2_residual=0.0) for i in 1:12]
    oldq=[LegacyN8Q11State("synthetic","synthetic",i,0,0,c2error,0.0,oldE[i],0.0,0.0,0.0,1.0) for i in 1:40]
    newq=[(;ell=0,c2_label=0,l2=0.0,energy=newE[i],h_residual=0.0,c2_residual=0.0,
        branch_id="synthetic",local_index=i) for i in 1:40]
    oldatlas=[AtlasN8State(tuple,"p$i",i,"r$i",1,i,0,"singlet","+",1,0,c2error,0.0,oldE[i],0.0,0.0,0.0,0.0) for i in 1:72]
    newatlas=[ComputedAtlasN8State(tuple,0,"singlet","+",0,0.0,newE[i],0.0,0.0,0.0,"passed","passed") for i in 1:72]
    (compare_legacy_tuple(oldraw,newraw,tuple),
     q11_compare_global_sector(spec,oldq,newq,true,2,1,false),
     compare_atlas_tuple(oldatlas,newatlas,tuple;window_evidence_ok=true))
end

@testset "Unmodified runner counterexamples" begin
    println("Actual tolerances: H=",N8_LEGACY_H_TOL," C2=",N8_LEGACY_C2_TOL,
        " orthogonality=",N8_LEGACY_ORTHOGONALITY_TOL)
    U=AuditIdentityIsometry(2)
    theta=5e-7
    states=(E=[1.0],V=reshape([cos(theta),sin(theta)],2,1),C2=[0.0],residuals=[0.0])
    fullcheck=action_verify_full(states,zeros(2),U,Matrix{Float64}(I,2,2),
        ComplexF64[0 0;0 2],2,Dict(0=>"singlet"))
    @test fullcheck.c2_full_action_residuals[1] > 5e-7
    @test fullcheck.numerical_status=="passed" && fullcheck.representation_status=="passed"
    println("C2 residual=",fullcheck.c2_full_action_residuals[1],
        "; numerical=",fullcheck.numerical_status," representation=",fullcheck.representation_status)
    normstates=(E=[1.0],V=reshape([sqrt(1+1.5e-8),0.0],2,1),C2=[0.0],residuals=[0.0])
    normcheck=action_verify_full(normstates,zeros(2),U,Matrix{Float64}(I,2,2),
        zeros(ComplexF64,2,2),2,Dict(0=>"singlet"))
    @test normcheck.orthogonality_defect > 1e-8
    @test normcheck.numerical_status=="passed" && normcheck.representation_status=="passed"
    println("Gram defect=",normcheck.orthogonality_defect,
        "; numerical=",normcheck.numerical_status," representation=",normcheck.representation_status)
    oldE=Float64.(1:72)
    baseline=compare_three(oldE,oldE)
    @test all(r.pass for r in baseline)
    tolerance_case=compare_three(oldE,oldE;c2error=2e-7)
    @test all(r.pass for r in tolerance_case)
    println("C2 mismatch=2e-7 (> documented 1e-8), raw240/q11/Atlas pass=", getfield.(tolerance_case,:pass))
    oldE[1:2]=[0.0,0.9e-8]
    newE=copy(oldE)
    newE[1:2]=[-0.8e-8,0.1e-8]
    @test maximum(abs.(oldE-newE)) <= 1e-8
    greedy_case=compare_three(oldE,newE)
    @test all(!r.pass for r in greedy_case)
    println("Sorted bijection max energy error=",maximum(abs.(oldE-newE)),
        "; greedy raw240/q11/Atlas pass=",getfield.(greedy_case,:pass))
    println("Matched row counts: ",(greedy_case[1].row_match_count,greedy_case[2].matched_count,greedy_case[3].row_match_count))
end
for file in ("n8_pipeline.jl","n8_legacy_regression.jl","n8_q11_global_regression.jl","n8_atlas_regression.jl")
    println(file," SHA256=",bytes2hex(sha256(read(joinpath(repo,"experiments",file)))))
end
