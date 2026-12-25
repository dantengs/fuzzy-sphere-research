module SO5RemainingOPECG

using LinearAlgebra

export stt_projector, stt_cartesian_basis, ttt_isometric_scale,
    paper_weight_components, paper_vvt_component, paper_ttt_trace_component

"""Projector onto real symmetric-traceless rank-two tensors of SO(n)."""
function stt_projector(n::Int)
    n >= 2 || error("n must be at least two")
    projector = zeros(Float64, n, n, n, n)
    for i in 1:n, j in 1:n, k in 1:n, l in 1:n
        projector[i, j, k, l] =
            ((i == k && j == l) + (i == l && j == k)) / 2 -
            (i == j && k == l) / n
    end
    return projector
end

"""An orthonormal Cartesian basis for the SO(n) symmetric-traceless irrep."""
function stt_cartesian_basis(n::Int)
    n >= 2 || error("n must be at least two")
    basis = Matrix{Float64}[]
    for a in 1:n-1, b in a+1:n
        matrix = zeros(Float64, n, n)
        matrix[a, b] = inv(sqrt(2))
        matrix[b, a] = inv(sqrt(2))
        push!(basis, matrix)
    end
    for k in 1:n-1
        matrix = zeros(Float64, n, n)
        normalization = sqrt(k * (k + 1))
        for index in 1:k
            matrix[index, index] = inv(normalization)
        end
        matrix[k + 1, k + 1] = -k / normalization
        push!(basis, matrix)
    end
    return basis
end

"""
Scale converting tr(E_A E_B E_C) into an isometric T x T -> T Clebsch.

For SO(5), D_ABC = sqrt(20/27) tr(E_A E_B E_C).
"""
ttt_isometric_scale(n::Int) = sqrt(4n / ((n - 2) * (n + 4)))

"""
Return the normalized manuscript weight components v_plus, F, and G.

v_plus is the paper's (sigma1,sigma2)=(1,1) vector, F is its unit-norm
symmetric-traceless tensor paired with e2, and G is a unit-norm zero-weight
tensor whose component has a nonzero F-G-F contraction.
"""
function paper_weight_components()
    n = 5
    e2 = zeros(ComplexF64, n)
    e2[2] = 1
    vplus = zeros(ComplexF64, n)
    vplus[4] = inv(sqrt(2))
    vplus[3] = -im / sqrt(2)
    tensor_f = (e2 * transpose(vplus) + vplus * transpose(e2)) / sqrt(2)
    tensor_g = ComplexF64.(Diagonal([-1, 4, -1, -1, -1]) / sqrt(20))
    return (e2=e2, vplus=vplus, tensor_f=tensor_f, tensor_g=tensor_g)
end

function paper_vvt_component()
    component = paper_weight_components()
    return only(component.vplus' * component.tensor_f * component.e2)
end

function paper_ttt_trace_component()
    component = paper_weight_components()
    return tr(component.tensor_f' * component.tensor_g * component.tensor_f)
end

end
