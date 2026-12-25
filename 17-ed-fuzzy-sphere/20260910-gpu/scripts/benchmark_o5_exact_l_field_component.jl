#!/usr/bin/env julia

using CUDA
using FuzzifiED
using LinearAlgebra
using SparseArrays

include(joinpath(@__DIR__, "O5NativeExactLMinimal.jl"))
using .O5NativeExactLMinimal
const Common = O5NativeExactLMinimal.O5Phase1Common

seconds_since(started) = (time_ns() - started) / 1e9

function _arg(name, default)
    prefix = "--$name="
    index = findfirst(value -> startswith(value, prefix), ARGS)
    return index === nothing ? default : split(ARGS[index], "="; limit=2)[2]
end

function _field_terms(N, coefficient)
    matrix = zeros(Float64, 6, 6)
    matrix[6, 6] = 1.0
    return SimplifyTerms(coefficient * GetPolTerms(N, 6, matrix))
end

function _old_mscheme_diagonal(N, coefficient)
    spec = only(filter(value -> value.tag == "00p", Common.COARSE_SECTORS))
    build_started = time_ns()
    model = Common.build_o5_sector(N, spec; observables=false)
    field_matrix = SparseMatrixCSC(OpMat(
        Operator(model.basis, _field_terms(N, coefficient)); disp_std=false))
    diagonal = Vector{Float64}(diag(field_matrix))
    offdiagonal = copy(field_matrix)
    for index in axes(offdiagonal, 2)
        offdiagonal[index, index] = 0.0
    end
    dropzeros!(offdiagonal)
    nnz(offdiagonal) == 0 || error("m-scheme n6 field component is not diagonal")
    all(isfinite, diagonal) || error("m-scheme field diagonal is nonfinite")
    return diagonal, seconds_since(build_started), Dict{String,Any}(
        "full_mscheme_dimension" => length(diagonal),
        "operator_nnz" => nnz(field_matrix),
    )
end

function _new_jscheme_diagonal(N, coefficient)
    report = native_exact_l_field_report(; N=N, sector="00p", ell=0,
        field_coefficient=coefficient)
    diagonal = Float64[]
    for row in report["field_spectrum"]
        append!(diagonal, fill(Float64(row["energy"]), Int(row["multiplicity"])))
    end
    length(diagonal) == report["native_exact_l_dimension"] ||
        error("native field diagonal length mismatch")
    return diagonal, Float64(report["native_construction_seconds"]), report
end

function main()
    mode = Symbol(lowercase(_arg("mode", "new")))
    mode in (:old, :new) || error("mode must be old or new")
    N = parse(Int, _arg("N", "6"))
    repeats = parse(Int, _arg("repeats", "5000"))
    repeats > 0 || error("repeats must be positive")
    coefficient = parse(Float64, _arg("coefficient", "-0.0985"))
    output = abspath(_arg("output", joinpath(@__DIR__, "..", "results",
        "paper-native-exact-l-field-benchmark", "$(mode)-n$(N).json")))
    isfile(output) && error("output already exists: $output")
    mkpath(dirname(output))
    CUDA.functional() || error("CUDA is unavailable")
    CUDA.allowscalar(false)

    total_started = time_ns()
    diagonal, host_build_seconds, source = mode === :old ?
        _old_mscheme_diagonal(N, coefficient) : _new_jscheme_diagonal(N, coefficient)
    dim = length(diagonal)

    transfer_started = time_ns()
    device_diagonal = CuArray(diagonal)
    device_x = CuArray(sin.(Float64.(1:dim)))
    device_y = similar(device_x)
    CUDA.synchronize()
    transfer_seconds = seconds_since(transfer_started)

    device_y .= device_diagonal .* device_x
    CUDA.synchronize()
    apply_started = time_ns()
    for _ in 1:repeats
        device_y .= device_diagonal .* device_x
    end
    CUDA.synchronize()
    apply_seconds = seconds_since(apply_started)
    checksum = sum(Array(device_y))
    all(isfinite, (apply_seconds, checksum)) || error("invalid GPU benchmark result")

    # Give the external 50 ms sampler a deterministic window in which the
    # live allocations are visible.  This delay is excluded from every timing.
    sleep(0.25)
    exact_payload_bytes = 3 * 8 * dim
    report = Dict{String,Any}(
        "schema_version" => "o5-exact-l-field-component-benchmark-v1",
        "status" => "validated",
        "scope" => "n6 field component only",
        "mode" => String(mode),
        "N" => N,
        "sector" => "00p",
        "target_ell" => 0,
        "dimension" => dim,
        "repeats" => repeats,
        "host_build_seconds" => host_build_seconds,
        "gpu_transfer_seconds" => transfer_seconds,
        "gpu_apply_seconds" => apply_seconds,
        "gpu_seconds_per_apply" => apply_seconds / repeats,
        "compute_seconds" => host_build_seconds + transfer_seconds + apply_seconds,
        "process_seconds_excluding_telemetry_hold" => seconds_since(total_started) - 0.25,
        "exact_gpu_payload_bytes" => exact_payload_bytes,
        "exact_gpu_payload_mib" => exact_payload_bytes / 2.0^20,
        "checksum" => checksum,
        "source" => source,
    )
    Common.write_json(output, report)
    println("mode=$(mode) N=$N dim=$dim build=$(host_build_seconds) " *
            "transfer=$(transfer_seconds) apply=$(apply_seconds) " *
            "per_apply=$(apply_seconds/repeats) payload_mib=$(exact_payload_bytes/2.0^20) " *
            "output=$output")
end

main()
