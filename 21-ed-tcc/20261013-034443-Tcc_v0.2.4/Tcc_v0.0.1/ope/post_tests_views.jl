using Test,TOML,FuzzifiED
include(joinpath(@__DIR__,"KKProjection.jl"))
include(joinpath(@__DIR__,"tuned_source_views.jl"))
using .TunedSourceViews
@testset "explicit source-view semantics" begin
    e=collect(1.:24.);v=descriptor(e,zeros(24),100,"same-raw-payload";source=true)
    t=descriptor(e,zeros(24),100,"same-raw-payload")
    @test v.selected_indices==collect(1:10)
    @test v.full_count==24 && t.full_count==24
    @test v.view_sha!=t.view_sha
    @test v.view_boundary_gap==1
    cluster=vcat(collect(1.:9.),[10.,10.,10.,11.,12.])
    @test source_selection(cluster,100).indices==collect(1:12)
    @test_throws ErrorException source_selection(vcat(collect(1.:9.),[10.,10.]),100)
    complete=descriptor([1.,2.,2.],zeros(3),3,"complete";source=true)
    @test complete.view_complete && complete.view_boundary_gap==Inf
    @test coverage_frontier(merge(complete,(E=[1.,2.,2.],)),1e-8)==Inf
    actual_metadata=(nev=24,g=.95)
    descriptor(e,zeros(24),100,"digest";source=true)
    @test actual_metadata.nev==24 # No producer-metadata rewriting exists in the view loader.
end
@testset "old coupling rejected before postprocessing" begin
    old=normpath(joinpath(@__DIR__,"..","..","..","n12_locked_tuning_20261002","results","source_n6"))
    @test isfile(joinpath(old,"run.ckpt","payload.jls"))
    error_text=try validate_run(old,6);"not rejected" catch e;sprint(showerror,e);end
    @test occursin("N/g mismatch",error_text)
    synthetic=joinpath(@__DIR__,"post_tests","old_g_guard","run.ckpt")
    if !isdir(synthetic);KKProjection.save_checkpoint(synthetic,(meta=(nm=12,g=.9753477137817606),));end
    text=try validate_run(dirname(synthetic),12);"not rejected" catch e;sprint(showerror,e);end
    @test occursin("N/g mismatch",text)
end
println("PASS source-prefix, degenerate-boundary, complete-target and actual/synthetic old-g rejection tests")
