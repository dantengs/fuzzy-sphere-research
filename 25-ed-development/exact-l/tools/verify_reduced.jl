# N1 verification: streaming reduced matrix elements vs materialised
# W' * (exact_operator * W), on the flavour-HW isometries, with deliberately
# small blocks to exercise the blocking path.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, LinearAlgebra, Printf

function compare(label, M_stream, M_mat)
    size(M_stream) == size(M_mat) || error("$label: shape mismatch")
    d = maximum(abs.(M_stream .- M_mat); init = 0.0)
    scale = maximum(abs.(M_mat); init = 1.0)
    @printf("   %-30s shape=%s  max|d|=%.3e  rel=%.3e\n", label, string(size(M_mat)), d, d / max(scale, eps()))
end

for N in (4, 6, 7)
    ctx = O5Vector.ExactLContext(N)
    scalar = O5Vector.prepare_flavour_hw(N; L=0, M=0, q1=0, q2=0, parity=0, casimir=0.0, context=ctx)
    desc = O5Vector.prepare_flavour_hw(N; L=1, M=0, q1=0, q2=0, parity=0, casimir=0.0, context=ctx)
    vec = O5Vector.prepare_flavour_hw(N; L=0, M=0, q1=1, q2=0, parity=1, casimir=2.0, context=ctx)
    println("== N=$N  compressed dims: scalar=$(size(scalar.W,2)) descendant=$(size(desc.W,2)) vector=$(size(vec.W,2))")
    for k in 1:3
        A = O5Vector.generator_candidate(scalar.space, desc.space, k)
        M_mat = desc.W' * (A * scalar.W)
        for (cb, rb) in ((4096, 64), (97, 5))
            M_stream = O5Vector.generator_candidate_reduced(scalar.space, desc.space, k,
                                                            scalar.W, desc.W;
                                                            column_block=cb, rhs_block=rb)
            compare("generator k=$k block=($cb,$rb)", M_stream, M_mat)
        end
    end
    A = O5Vector.transition(scalar.space, vec.space; channel=:vector, component=1, l=0)
    M_mat = vec.W' * (A * scalar.W)
    for (cb, rb) in ((4096, 64), (97, 5))
        M_stream = O5Vector.transition_reduced(scalar.space, vec.space, scalar.W, vec.W;
                                               channel=:vector, component=1, l=0,
                                               column_block=cb, rhs_block=rb)
        compare("vector insertion block=($cb,$rb)", M_stream, M_mat)
    end
end
