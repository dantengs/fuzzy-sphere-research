using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerDQCP.jl"))
using .FourTowerDQCP

BLAS.set_num_threads(1)

checks = Ref(0)
function check(condition, label)
    condition || error("N=9 block-lazy gate failed: $label")
    checks[] += 1
end

let
    # These are action-level equivalence gates against the already accepted
    # factorized (N=4,6) and packed-CSC (N=8) implementations.
    expected = Dict(
        4 => (26,15,458,22,20),
        6 => (556,42,3700,72,170),
        8 => (26452,93,16354,170,688),
    )
    for N in (4,6,8)
        result=validate_block_lazy_equivalence(N)
        dim,groups,hden,pairbase,forward=expected[N]
        check(result.dimension==dim, "N=$N dimension")
        check(result.group_count==groups, "N=$N group count")
        check((result.hden_block_task_count,result.hpair_base_block_task_count,
               result.transfer_forward_block_task_count)==(hden,pairbase,forward),
              "N=$N block-task census")
        check(result.hden_relative<=1e-11, "N=$N Hden action equivalence")
        check(result.hpair_relative<=1e-11, "N=$N Hpair action equivalence")
        println("BLOCK_EQUIVALENCE_N",N,"=",result)
    end

    result=validate_n9(nev=4,krylov_dim=120)
    check(result.julia_threads==1, "fixed Julia thread count")
    check(result.blas_threads==1, "fixed BLAS thread count")
    check(result.channel_dimension==213944, "exact-L additive-q00 dimension")
    check(result.channel_count==81136, "FourChannel count")
    check(result.group_count==130, "coupled-group count")
    check(result.multiplicity_channel_count==52872, "multiplicity-channel count")
    check(result.maximum_channel_size==16, "maximum channel block")
    check(result.tower_multiplicity_sectors==[
              (3,6,2),(4,4,2),(4,8,2),(4,12,2),
              (5,4,2),(5,8,2),(5,12,2),(6,6,2)],
          "one-tower alpha multiplicities")
    check((result.preflight_hden_task_count,result.preflight_hpair_task_count,
           result.preflight_transfer_task_count)==(0,0,0),
          "channel-only preflight does not build edges")
    check((result.hden_block_task_count,result.hpair_base_block_task_count,
           result.transfer_forward_block_task_count)==(30148,242,1199),
          "N=9 block-task census")
    check(result.block_bytes<800_000_000, "retained block backend memory bound")
    check(result.finite_action, "finite matrix-free action")
    check(result.hden_hermiticity<=1e-11, "matrix-free Hden Hermiticity")
    check(result.hpair_hermiticity<=1e-11, "matrix-free Hpair Hermiticity")

    expected_energies=[
        12.482947731823408,
        13.454580409810887,
        14.903393854580430,
        14.903393854580479,
    ]
    check(length(result.low_energies)==4, "low-energy count")
    check(maximum(abs.(result.low_energies-expected_energies))<=1e-9,
          "low-energy regression")
    check(maximum(result.low_residuals)<=1e-11, "normalized Ritz residuals")
    check(result.ritz_norm_max<=1e-12, "Ritz normalization")
    check(result.lanczos_iterations==120, "Lanczos dimension")

    println("JULIA_VERSION=",VERSION)
    println("N9_METRICS")
    for name in (
        :channel_dimension,:channel_count,:group_count,
        :multiplicity_channel_count,:maximum_channel_size,
        :tower_multiplicity_sectors,
        :preflight_hden_task_count,:preflight_hpair_task_count,
        :preflight_transfer_task_count,:hden_block_task_count,
        :hpair_base_block_task_count,:transfer_forward_block_task_count,
        :preflight_wall_seconds,:preflight_cpu_seconds,
        :build_wall_seconds,:build_cpu_seconds,
        :matvec_wall_seconds,:matvec_cpu_seconds,
        :eigensolve_wall_seconds,:eigensolve_cpu_seconds,
        :block_bytes,:build_rss_before_bytes,:build_peak_rss_bytes,
        :matvec_peak_rss_bytes,:eigensolve_peak_rss_bytes,
        :julia_threads,:blas_threads,:finite_action,:action_norm,
        :hden_hermiticity,:hpair_hermiticity,
        :low_energies,:low_residuals,:ritz_norm_max,:lanczos_iterations,
    )
        println(name,"=",getproperty(result,name))
    end
    println("N9_TESTS_PASSED=",checks[])
end
