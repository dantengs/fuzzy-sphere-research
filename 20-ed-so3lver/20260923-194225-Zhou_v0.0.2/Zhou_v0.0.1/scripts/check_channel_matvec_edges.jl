#!/usr/bin/env julia

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra

function synthetic_space(::Type{T}, n) where T <: Union{Float64, ComplexF64}
    sec = reshape(Int64[0, 0], 2, 1)
    sg = SegSpace{T}(sec, Int64[1, 1], [Int64[0]],
        [Dict{Int64,Int64}(0 => 1)], [Int64[1, n + 1]],
        FuzzifiED.Basis[], FuzzifiED.Basis[], Matrix{T}[], Matrix{T}[])
    return CompSpace{T}(1, 1, n, 0, AbstractSegSpace{T}[sg],
        reshape(Int64[1], 1, 1), [Matrix{Int64}[reshape(Int64[0, 0], 2, 1)]],
        Int64[1, 2], [Int64[1, n + 1]])
end

function synthetic_operator(A::Matrix{T}, coeff::T) where T <: Union{Float64, ComplexF64}
    dest = synthetic_space(T, size(A, 1))
    src = synthetic_space(T, size(A, 2))
    sgop = reshape(SegOperator[SegOperator{T}(Int64[1, 2], Int64[1],
        [reshape(Matrix{T}[A], 1, 1)])], 1, 1)
    return CompOperator{T}(src, dest, 1, 0, T[coeff], sgop,
        reshape(Int64[1, 2], 2, 1), [Int64[1]], [reshape(Int64[1], 1, 1)],
        [Matrix{Float64}[reshape([1.0], 1, 1)]], [(1, 1, 1)])
end

function empty_operator(::Type{T}) where T <: Union{Float64, ComplexF64}
    dest = synthetic_space(T, 3)
    src = synthetic_space(T, 2)
    return CompOperator{T}(src, dest, 0, 0, T[],
        Matrix{SegOperator}(undef, 1, 0), Matrix{Int64}(undef, 2, 0),
        Vector{Int64}[], Matrix{Int64}[], Vector{Matrix{Float64}}[],
        Tuple{Int64,Int64,Int64}[])
end

for T in (Float64, ComplexF64)
    A, x = if T == Float64
        (Float64[1 2; 3 4; 5 6], Float64[2, -1])
    else
        (ComplexF64[1+2im 2-im; 3+0.5im 4-3im; 5+im 6+2im],
         ComplexF64[2+im, -1+0.5im])
    end
    coeff = T == Float64 ? 1.0 : 1 + 0.25im
    op = synthetic_operator(A, coeff)
    for nthread in (0, 1, 4)
        y = *(op, x; num_th=nthread)
        @assert size(y) == (3,)
        @assert isapprox(y, coeff * (A * x); rtol=1e-13, atol=1e-13)
        @assert *(empty_operator(T), x; num_th=nthread) == zeros(T, 3)
    end
end

println("empty, rectangular, ComplexF64, and num_th<=0 checks passed")
