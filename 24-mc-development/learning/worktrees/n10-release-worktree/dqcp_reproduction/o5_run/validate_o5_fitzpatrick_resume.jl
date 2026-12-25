#!/usr/bin/env julia
# Real N6 integration: complete cache, current scale, deeper cutoff, replay.
using Test
include(joinpath(@__DIR__,"o5_fitzpatrick_generator.jl"))
length(ARGS) == 2 || error("usage: validate_o5_fitzpatrick_resume.jl FRESH_OUTPUT_ROOT CACHE_ROOT")
root,cache = abspath.(ARGS)
ispath(root) && error("integration output root must be fresh")
mkdir(root)
common = (u1=0.197,h1=-0.0985,eig_tol=1e-8,ncv=0,num_th=8,
    scale=:current,k2_threshold=0.25,scalar_delta_max=4.2,cache_dir=cache)
rows = NamedTuple[]
stress_output = joinpath(root,"stress")
stress = compute_size(6; merge(common,(scale=:stress,k2_threshold=0.8,scalar_delta_max=Inf))...,
    nstates=48,target_nstates=48,anchor_nstates=64,artifact_dir=stress_output)
write_rows(joinpath(stress_output,"generator_ope_comparison.csv"),[stress])
GC.gc()
for (label,source,target,anchor,only_cache) in
    (("coarse",48,48,64,false),("fine",64,64,96,false),("replay",48,48,64,true))
    output = joinpath(root,label)
    row = compute_size(6; common...,nstates=source,target_nstates=target,
        anchor_nstates=anchor,cache_only=only_cache,artifact_dir=output)
    write_rows(joinpath(output,"generator_ope_comparison.csv"),[row])
    push!(rows,row)
    GC.gc()
end
@testset "Real N6 current/cache integration" begin
    coarse,fine,replay = rows
    @test coarse.local_validation_accepted
    @test fine.local_validation_accepted
    @test coarse.delta_current ≈ 2.0 atol=1e-12
    @test coarse.current_l2_residual < 1e-4
    @test coarse.current_c2_residual < 1e-4
    @test coarse.max_eigenvector_overlap < 1e-6
    @test fine.max_eigenvector_overlap < 1e-6
    @test replay.eigencache_hits == 7
    @test replay.eigensolve_seconds_total == 0
    @test !coarse.physical_accepted && !fine.physical_accepted
    for field in (:delta_phi,:delta_s,:delta_t2,:delta_stress,:delta_sprime_k_candidate,
                  :lambda_s_k,:lambda_t2_k,:lambda_sprime_k_candidate,
                  :fidelity_phi_improved,:fidelity_t2_improved)
        @test getproperty(coarse,field) ≈ getproperty(replay,field) atol=1e-9 rtol=1e-9
    end
end
main(["--stage=sectors","--nms=6","--sector-select=11m","--cache-only=true",
    "--cache-dir=$cache","--outdir=$(joinpath(root,"current_sector_receipt"))","--num-th=2"])
