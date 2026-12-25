# Decisive acceptance/cache regressions, using the real production functions and tiny dense actions.
# No FuzzifiED install or production data needed. All checkpoint writes go to mktempdir().
using Test, LinearAlgebra
module AcceptanceHarness
using LinearAlgebra, Random, Serialization, SHA, TOML
struct SegLibrary
    marker::Int
end
SegLibrary(; kwargs...) = SegLibrary(0)
module FuzzifiED
NumThreads = 1
end
include(joinpath(@__DIR__, "..", "src", "version.jl"))
include(joinpath(@__DIR__, "..", "src", "digest.jl"))
include(joinpath(@__DIR__, "..", "src", "gates.jl"))
include(joinpath(@__DIR__, "..", "src", "runner.jl"))
include(joinpath(@__DIR__, "..", "src", "targets.jl"))
include(joinpath(@__DIR__, "..", "src", "kkstage.jl"))
include(joinpath(@__DIR__, "..", "src", "pipeline.jl"))
include(joinpath(@__DIR__, "..", "src", "stageb.jl"))
include(joinpath(@__DIR__, "..", "src", "target_audit.jl"))
struct DenseAction
    matrix::Matrix{Float64}
end
Base.:*(A::DenseAction, x; num_th=1) = A.matrix * x
act_block!(Y, A::DenseAction, X; workers=1) = mul!(Y, A.matrix, X)
BuildCompSpace(ss, qn, L) = (dim=5,)
hamiltonian_template(N) = (template=:H, c2=:C)
segops_shared!(lib, ss, term) = (nothing, nothing)
BuildCompOperator(cp, term, ops; kwargs...) = DenseAction(term == :H ? Matrix(Diagonal(collect(0.:4.))) : zeros(5, 5))
set_g!(H, tpl, g) = H
absorb!(H, f) = H
release!(lib, space) = nothing
load_segment_spaces(path) = (spaces=_checked_load(path).spaces,)
const edge_calls = Ref(0)
const incremental_calls = Ref(0)
function edge_arrays(lib::SegLibrary, ss, cs, ct, terms, rank, S, T; kwargs...)
    edge_calls[] += 1
    (overlaps=[T' * S, 2T' * S], image_gram=zeros(2, 2, size(S, 2)))
end
function edge_arrays_incremental(lib::SegLibrary, ss, cs, ct, terms, rank, S, SE, T, TE, old; kwargs...)
    incremental_calls[] += 1
    edge_arrays(lib, ss, cs, ct, terms, rank, S, T)
end
end
const A = AcceptanceHarness

@testset "saved-window completeness is not a frontier/residual test" begin
    H = A.DenseAction(Matrix(Diagonal(collect(0.0:4.0))))
    I5 = Matrix{Float64}(I, 5, 5)
    bad = (energy=[0., 2., 3.], parity=zeros(Int, 3), vectors=I5[:, [1, 3, 4]])
    good = (energy=[0., 1., 2.], parity=zeros(Int, 3), vectors=I5[:, 1:3])
    sd = Dict(0 => 5); cp = (dim=5,)
    @test A.window_frontier(bad.energy, bad.parity, sd) == 3.0
    @test A.window_gate("incomplete exact eigenpairs", bad.energy, bad.vectors; rh=zeros(3)).max_H_residual == 0
    @test A._complement_check(H, cp, 0, 1, bad, sd, false, 1, 1e-10, 7).min_margin ≈ -2.0
    @test_throws A.GateError A._certify_reused_target(H, cp, 0, 1, bad, sd, false, 1, 1e-10, 7, 1e-5, "complement")
    @test_throws A.GateError A._certify_reused_target(H, cp, 0, 1, bad, sd, false, 1, 1e-10, 7, 1e-5, "fresh")
    cert = A._certify_reused_target(H, cp, 0, 1, good, sd, false, 1, 1e-10, 7, 1e-5, "complement")
    @test cert.independent_min_margin ≈ 1.0
    @test A._target_certified(merge(good, cert), sd, 1e-5)
    @test !A._target_certified(good, sd, 1e-5)
    whole = (energy=collect(0.0:4.0), parity=zeros(Int, 5), vectors=I5)
    @test A._target_certified(whole, sd, 1e-5)
    @test A._complement_check(H, cp, 0, 1, whole, sd, false, 1, 1e-10, 7).min_margin == Inf
    @test A.lean_complement_check(H, 5, bad.energy, bad.vectors, 1, 1e-10, 7).min_margin ≈ -2.0
    @test A.lean_complement_check(H, 5, good.energy, good.vectors, 1, 1e-10, 7).min_margin ≈ 1.0
    @test A.certified_top([0., 1., 2., 3.], 3, 1e-5) == 3
    @test A.certified_top([0., 1., 1., 1.], 2, 1e-5) == 0
    f = x -> H.matrix * x
    @test_throws A.GateError A._complement_result_gate(f, Float64[], Vector{Float64}[], (converged=0,), 1)
    @test_throws A.GateError A._complement_result_gate(f, [4.], [I5[:, 5]], (converged=0,), 1)
    @test_throws A.GateError A._complement_result_gate(f, [4.], [I5[:, 4]], (converged=1,), 1)
    @test A._complement_result_gate(f, [4.], [I5[:, 5]], (converged=1,), 1) == 0
end

@testset "legacy receipts and exact KK cache identities" begin
    mktempdir() do root
        V = Matrix{Float64}(I, 5, 5); E = collect(0.0:4.0)
        t = (N=1, g=1.0, key="s0_s1_L1", basis_sha="basis", dim=5, energy=E, vectors=V,
             parity=zeros(Int, 5), c2=zeros(5), rh=zeros(5), rc=zeros(5), frontier=Inf,
             status="reused_run_window", sector_dims=Dict(0 => 5), colsha=A.column_shas(V))
        @test A._target_invalid(t, Dict(0 => 5), 1e-5) === nothing
        partial = merge(t, (energy=E[1:3], vectors=V[:, 1:3], parity=zeros(Int, 3), c2=zeros(3), rh=zeros(3), rc=zeros(3),
                            frontier=2., colsha=A.column_shas(V[:, 1:3])))
        @test A._target_invalid(partial, Dict(0 => 5), 1e-5) == "missing current completeness certificate"
        tp = joinpath(root, "targets", "s0_s1_L1.ckpt")
        A._atomic_save(tp, partial)
        @test A.target_window(root, 0, 1, 1).frontier == -Inf
        A._replace!([tp => t]; tag="test")
        @test A.target_window(root, 0, 1, 1).frontier == Inf
        bd = joinpath(root, "blocks", "s0_s1_L0")
        source = (N=1, g=1., energy=E[1:2], vectors=V[:, 1:2], parity=zeros(Int, 2), dim=5, basis_sha="basis", colsha=A.column_shas(V[:, 1:2]))
        A._atomic_save(joinpath(bd, "eig.ckpt"), source)
        A._atomic_save(joinpath(bd, "result.ckpt"), (rows=[(energy=x, c2=0., rh=0.) for x in E[1:2]],))
        ctx = A.KKContext(Dict{String,Any}(), root, 1, s -> nothing, "basis", A.SegLibrary(), nothing, 1)
        edge = A.kk_edge!(ctx, 0, 1, 0, 1); calls = A.edge_calls[]
        @test A.kk_edge!(ctx, 0, 1, 0, 1) == edge
        @test A.edge_calls[] == calls
        ep = joinpath(root, "kk", "edges", "s0_s1_L0_to_L1.ckpt")
        A._replace!([ep => merge(edge, (identity=merge(edge.identity, (generator="different-generator",)),))]; tag="test")
        inc = A.incremental_calls[]
        A.kk_edge!(ctx, 0, 1, 0, 1)
        @test A.edge_calls[] == calls + 1
        @test A.incremental_calls[] == inc
        # Same shape, changed target columns: source/target SHA mismatch must rebuild the cached edge.
        V2 = copy(V); V2[:, 1] .*= -1
        A._replace!([tp => merge(t, (vectors=V2, colsha=A.column_shas(V2)))]; tag="test")
        e2 = A.kk_edge!(ctx, 0, 1, 0, 1)
        @test e2.identity.target_sha != edge.identity.target_sha
        @test e2.overlaps[1][1, 1] == -edge.overlaps[1][1, 1]
        @test A.incremental_calls[] == inc + 1
        # Archived reused target can be recovered only through exact SHA/energy/sector witnesses.
        A._atomic_save(joinpath(root, "blocks", "s0_s1_L1", "eig.ckpt"), merge(t, (vectors=V2, colsha=A.column_shas(V2))))
        mv(joinpath(tp, "payload.jls"), joinpath(root, "archived_target_payload.jls"))
        input = A._audit_target_input(root, "s0_s1_L1", 0, 1, 1, "basis")
        @test input.kind == "exact_reused_run_columns"
        recovered = A._audit_load_target(input, "s0_s1_L1", 1, 1., "basis", false, "both", 1e-5)
        @test recovered.vectors == V2
        wrong = merge(input, (edge=merge(input.edge, (target_colsha=fill("wrong", 5),)),))
        @test_throws A.GateError A._audit_load_target(wrong, "s0_s1_L1", 1, 1., "basis", false, "both", 1e-5)
    end
end

@testset "source cap is part of stage identity" begin
    c = Dict{String,Any}("N"=>5, "g"=>1.0, "source_delta_max"=>6.2)
    before = A._stage_digest(c, "targets")
    c["source_delta_max"] = 6.8
    @test A._stage_digest(c, "targets") != before
end

@testset "read-only receipt runner: resume, changed input and missing target" begin
    mktempdir() do temp
        run = joinpath(temp, "run"); rec = joinpath(temp, "receipts")
        A._atomic_save(joinpath(run, "segment_spaces.ckpt"), (spaces=[nothing, nothing],))
        bsha = A._ckpt_sha(joinpath(run, "segment_spaces.ckpt"))
        V = Matrix{Float64}(I, 5, 5)
        bd = joinpath(run, "blocks", "s0_s1_L0")
        A._atomic_save(joinpath(bd, "eig.ckpt"), (energy=[0., 1.],))
        A._atomic_save(joinpath(bd, "result.ckpt"), (rows=[(energy=0.,), (energy=1.,)],))
        tp = joinpath(run, "targets", "s0_s1_L1.ckpt")
        t = (N=1, g=1., key="s0_s1_L1", basis_sha=bsha, dim=5, energy=[0., 1., 2.], vectors=V[:, 1:3],
             parity=zeros(Int, 3), c2=zeros(3), rh=zeros(3), rc=zeros(3), frontier=2., status="reused_run_window")
        A._atomic_save(tp, t)
        cfg = Dict{String,Any}("out"=>run, "N"=>1, "g"=>1., "lmax"=>0, "blocks"=>[[0,1,0]], "exchange"=>false)
        before = A._ckpt_sha(tp)
        r = A.audit_target_windows(cfg; receipt_out=rec, blocks=[(0,1,1)])
        @test r["s0_s1_L1"]["status"] == "pass"
        @test r["s0_s1_L1"]["min_margin"] ≈ 1.
        @test A._ckpt_sha(tp) == before
        @test A.audit_target_windows(cfg; receipt_out=rec, blocks=[(0,1,1)]) == r
        A._replace!([tp => merge(t, (energy=[0.,2.,3.], vectors=V[:,[1,3,4]], frontier=3.))]; tag="test")
        changed = A._ckpt_sha(tp)
        r = A.audit_target_windows(cfg; receipt_out=rec, blocks=[(0,1,1)])
        @test r["s0_s1_L1"]["status"] == "failed"
        @test r["s0_s1_L1"]["min_margin"] ≈ -2.
        @test A._ckpt_sha(tp) == changed
        @test_throws ErrorException A.audit_target_windows(cfg; receipt_out=joinpath(run, "invalid"), blocks=[(0,1,1)])
        @test_throws ErrorException A.audit_target_windows(cfg; receipt_out=rec, blocks=[])
        @test_throws ErrorException A.audit_target_windows(cfg; receipt_out=rec, blocks=[(0,1,99)])
        @test_throws ErrorException A.audit_target_windows(cfg; receipt_out=rec, blocks=[(0,1,1), (0,1,1)])
        mv(tp, joinpath(temp, "archived"))
        r = A.audit_target_windows(cfg; receipt_out=rec, blocks=[(0,1,1)])
        @test r["s0_s1_L1"]["status"] == "missing"
    end
end
println("WINDOW_CERTIFICATES_PASS")
