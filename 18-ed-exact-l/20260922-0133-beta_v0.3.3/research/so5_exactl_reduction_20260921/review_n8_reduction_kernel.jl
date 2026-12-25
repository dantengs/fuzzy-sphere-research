# Independent review: use the already verified N8 W, without rebuilding a small-N model.
include("basis.jl")
using .ExactLReduction, LinearAlgebra, Serialization, TOML
BLAS.set_num_threads(4)
struct ReviewDiagonalAction
    diagonal::Vector{Float64}
    output::Vector{Float64}
end
function LinearAlgebra.mul!(y::AbstractVector,A::ReviewDiagonalAction,x::AbstractVector)
    A.output .= A.diagonal .* x
    copyto!(y,A.output)
end
function main()
    p=deserialize(joinpath(@__DIR__,"cluster_N8/results/reduced/reduced.jls"))
    # Seventeen columns exercise both a full batch and the final partial batch.
    W=p.W[:,1:17];d=size(W,1)
    diagonal=[1+sin(i/17) for i=1:d]
    A=ReviewDiagonalAction(diagonal,zeros(d));U=Diagonal(ones(d))
    h,checks=ExactLReduction.reduce_component(A,U,W;batch=16)
    HW=diagonal.*W;reference=W'*HW
    errors=Dict("matrix_error"=>norm(h-reference),
      "leakage_norm_error"=>abs(checks["full_ambient_leakage_frobenius"]-norm(HW-W*reference)),
      "hermiticity_norm_error"=>abs(checks["hermiticity_frobenius"]-norm(reference-reference')))
    @assert maximum(values(errors))<2e-10
    @assert checks["character_leakage_frobenius"]<2e-12
    # Warm allocation isolates this reduction; it does not include loading the N8 artifact.
    allocated=@allocated ExactLReduction.reduce_component(A,U,W;batch=16)
    result=Dict("status"=>"PASS_INDEPENDENT_N8_COORDINATE_KERNEL_REVIEW",
      "compact_dimension"=>d,"columns"=>17,"batch"=>16,
      "errors"=>errors,"warm_allocated_bytes"=>allocated,
      "scope"=>"Actual N8 basis with independent diagonal action tests contraction/leakage math; full physical N8 comparison still required")
    open(joinpath(@__DIR__,"review_n8_reduction_kernel.toml"),"w") do io;TOML.print(io,result);end
    TOML.print(stdout,result)
end
main()
