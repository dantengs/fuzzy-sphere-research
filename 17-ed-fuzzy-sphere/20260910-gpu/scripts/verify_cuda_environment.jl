include(joinpath(@__DIR__, "Phase0Common.jl"))
using .Phase0Common
using FuzzifiED, CUDA, KrylovKit, SparseArrays

function main()
    started = utc_now(); failures = String[]; metrics = Dict{String,Any}(); environment = Dict{String,Any}()
    try
        CUDA.allowscalar(false)
        extensions = extension_status(FuzzifiED)
        functional = CUDA.functional()
        functional || error("CUDA.functional() returned false")
        dev = CUDA.device()
        memory_before = cuda_memory_snapshot(CUDA)
        pool_before = sprint(CUDA.pool_status)
        x = CUDA.fill(1.0, 16); y = 2.0 .* x; CUDA.synchronize()
        memory_after_allocation = cuda_memory_snapshot(CUDA)
        pool_after_allocation = sprint(CUDA.pool_status)
        fp64_sum = sum(Array(y))
        x = nothing; y = nothing; GC.gc(); CUDA.reclaim(); CUDA.synchronize()
        memory_after_reclaim = cuda_memory_snapshot(CUDA)
        pool_after_reclaim = sprint(CUDA.pool_status)
        environment = Dict("versions" => package_versions(["FuzzifiED", "CUDA", "KrylovKit"]),
            "extensions" => extensions, "cuda_functional" => functional,
            "cuda_versioninfo" => sprint(CUDA.versioninfo), "device" => Dict(
                "summary" => sprint(show, dev), "name" => CUDA.name(dev),
                "total_memory_bytes" => memory_before["total_bytes"],
                "compute_capability" => string(CUDA.capability(dev))))
        metrics = Dict("fp64_sum" => fp64_sum, "scalar_indexing_disabled" => true,
            "memory_before" => memory_before, "memory_after_allocation" => memory_after_allocation,
            "memory_after_reclaim" => memory_after_reclaim,
            "memory_pool_before" => pool_before, "memory_pool_after_allocation" => pool_after_allocation,
            "memory_pool_after_reclaim" => pool_after_reclaim)
        all(values(extensions)) || push!(failures, "required FuzzifiED extension object missing")
        metrics["fp64_sum"] == 32.0 || push!(failures, "FP64 CuArray smoke result incorrect")
    catch err
        push!(failures, sprint(showerror, err, catch_backtrace()))
    end
    write_component("0A"; started_utc=started, environment=environment, metrics=metrics, failures=failures)
    return isempty(failures) ? 0 : 1
end
exit(main())
