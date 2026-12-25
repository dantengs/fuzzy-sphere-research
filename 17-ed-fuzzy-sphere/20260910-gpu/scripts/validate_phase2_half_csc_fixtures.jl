include(joinpath(@__DIR__, "Phase2HalfCSC.jl"))
using .Phase2HalfCSC
using CUDA
using LinearAlgebra

CUDA.functional() || error("Phase 2 fixture smoke requires functional CUDA; fallback is prohibited")
CUDA.allowscalar(false)

relative_error(reference, candidate) =
    norm(reference - candidate) / max(norm(reference), norm(candidate), 1.0)

function main()
maximum_matvec_error = 0.0
maximum_bilinear_defect = 0.0
maximum_repeat_spread = 0.0
comparison_count = 0

for id in PHASE2_FIXTURE_IDS
    fixture = phase2_fixtures()[id]
    cpu = prepare_backend(fixture.full, :cpu)
    upstream = prepare_backend(fixture.full, :upstream_cuda)
    resident = prepare_backend(fixture.full, :half_csc_cuda)
    vectors = phase2_vectors(id)
    for vector_id in ("random-1", "random-2", "random-3", "zeros", "ones",
            "alternating-sign", "first-basis", "last-basis")
        x = vectors[vector_id]
        reference = apply_backend(cpu, x)
        upstream_value = apply_backend(upstream, x)
        resident_repeats = [apply_backend(resident, x) for _ in 1:3]
        upstream_error = relative_error(reference, upstream_value)
        resident_error = relative_error(reference, first(resident_repeats))
        repeat_spread = maximum(relative_error(first(resident_repeats), value)
            for value in resident_repeats)
        maximum_matvec_error = max(maximum_matvec_error, upstream_error, resident_error)
        maximum_repeat_spread = max(maximum_repeat_spread, repeat_spread)
        upstream_error <= 1e-12 || error("upstream CUDA fixture gate failed: $id/$vector_id => $upstream_error")
        resident_error <= 1e-12 || error("resident half-CSC fixture gate failed: $id/$vector_id => $resident_error")
        repeat_spread <= 1e-12 || error("resident repeat gate failed: $id/$vector_id => $repeat_spread")
        comparison_count += 2
    end
    for pair in (("random-1","random-2"),("random-2","random-3"),("random-3","ones"))
        u, v = vectors[pair[1]], vectors[pair[2]]
        hu, hv = apply_backend(resident, u), apply_backend(resident, v)
        defect = abs(dot(u, hv) - dot(hu, v)) /
            max(abs(dot(u, hv)), abs(dot(hu, v)), 1.0)
        maximum_bilinear_defect = max(maximum_bilinear_defect, defect)
        defect <= 1e-12 || error("resident bilinear gate failed: $id/$(pair) => $defect")
    end
end

println("PHASE2_FIXTURE_CUDA_SMOKE_PASS")
println("comparison_count=$comparison_count")
println("maximum_matvec_relative_error=$maximum_matvec_error")
println("maximum_hermiticity_bilinear_defect=$maximum_bilinear_defect")
println("maximum_repeat_relative_spread=$maximum_repeat_spread")
end

main()
