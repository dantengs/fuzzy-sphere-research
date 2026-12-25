# tools/p2_multiplet_table.jl
#
# Automatically extract SO(5) multiplet structures and produce physical classification tables.
#
# Theoretical Basis:
# In SO(5) = B_2, an irreducible representation (p, q) has quadratic Casimir:
#   C_2(p, q) = p^2 + p*q + q^2/2 + 3*p + 2*q
# Specifically:
#   (0, 0) : Casimir = 0.0 (Singlet, Dim 1)
#   (1, 0) : Casimir = 2.0 (Vector, Dim 5)
#   (2, 0) : Casimir = 5.0 (Tensor, Dim 14)
#   (0, 1) : Casimir = 3.0 (Adjoint, Dim 10)
#
# Flavour parity = (-1)^(sum n_i) is an SO(5) scalar (singlet under SO(5)),
# so each irrep belongs strictly to a definite parity sector.
# For SO(5) vector model with N particles:
#   Vector (1, 0) and Tensor (2, 0) zero-weight partners sit in parity=1 when charged HW is parity=1.

import Pkg
root = normpath(joinpath(@__DIR__, ".."))
root in LOAD_PATH || pushfirst!(LOAD_PATH, root)

using O5Vector, FuzzySphereCore, LinearAlgebra, Printf

const THETA = (U1 = 0.197, h1 = -0.0985)

"""
Channel spectrum structure
"""
struct ChannelData
    N::Int
    L::Int
    q1::Int
    parity::Int
    casimir::Float64
    dim::Int
    energies::Vector{Float64}
end

function get_channel_spectrum(N, L, q1, parity, casimir; context=O5Vector.ExactLContext(N), nev=nothing)
    prep = O5Vector.prepare_flavour_hw(N; L=L, M=0, q1=q1, q2=0,
                                       parity=parity, casimir=casimir, context=context)
    n = size(prep.W, 2)
    n == 0 && return ChannelData(N, L, q1, parity, casimir, 0, Float64[])
    
    target_nev = isnothing(nev) ? n : min(n, nev)
    s = lowest_states(at(prep.family, THETA); nev=target_nev, method=:dense, tol=1e-10)
    ChannelData(N, L, q1, parity, casimir, n, sort(s.E))
end

"""
Match spectra between neutral and charged sectors to identify SO(5) multiplets.
"""
function match_multiplets(neutral_data::ChannelData, charged_data::ChannelData; atol=1e-9)
    # Match every charged energy in neutral sector
    remaining = copy(neutral_data.energies)
    matched_pairs = Tuple{Float64, Float64, Float64}[] # (e_ch, e_ne, dE)
    
    for (idx, e_ch) in enumerate(charged_data.energies)
        isempty(remaining) && break
        diffs = abs.(remaining .- e_ch)
        min_val, min_idx = findmin(diffs)
        if min_val < atol
            push!(matched_pairs, (e_ch, remaining[min_idx], min_val))
            deleteat!(remaining, min_idx)
        end
    end
    
    return (; matched_pairs=matched_pairs,
              matched_count=length(matched_pairs),
              total_charged=length(charged_data.energies),
              worst_dE=isempty(matched_pairs) ? 0.0 : maximum(p[3] for p in matched_pairs),
              mean_dE=isempty(matched_pairs) ? 0.0 : sum(p[3] for p in matched_pairs)/length(matched_pairs))
end

function generate_report(N_list=(6, 7))
    println("="^84)
    println("              SO(5) MULTIPLET CLASSIFICATION AND CONSISTENCY REPORT")
    println("="^84)
    println("Parameters: U1 = $(THETA.U1), h1 = $(THETA.h1)")
    println()
    
    for N in N_list
        ctx = O5Vector.ExactLContext(N)
        println("-"^84)
        println("  System Size: N = $N")
        println("-"^84)
        
        for (irrep_name, casimir, mult_in_ne) in [("Vector (1,0)", 2.0, 1), ("Tensor (2,0)", 5.0, 2)]
            println("▶ Representation: $irrep_name, C2 = $casimir (Weight-0 multiplicity in neutral = $mult_in_ne)")
            
            # Charged sector (q1=1, parity=1) is the HW sector
            ch = get_channel_spectrum(N, 0, 1, 1, casimir; context=ctx)
            
            # Neutral sector parity=1 (matching parity)
            ne1 = get_channel_spectrum(N, 0, 0, 1, casimir; context=ctx)
            
            # Neutral sector parity=0 (orthogonal parity)
            ne0 = get_channel_spectrum(N, 0, 0, 0, casimir; context=ctx)
            
            res1 = match_multiplets(ne1, ch)
            res0 = match_multiplets(ne0, ch)
            
            @printf("  • HW Charged Sector (q1=1, p=1):  %3d states\n", ch.dim)
            @printf("  • Neutral Sector (q1=0, p=1):      %3d states | Matched: %3d / %3d (Worst |ΔE| = %.2e)\n",
                    ne1.dim, res1.matched_count, ch.dim, res1.worst_dE)
            @printf("  • Neutral Sector (q1=0, p=0):      %3d states | Matched: %3d / %3d\n",
                    ne0.dim, res0.matched_count, ch.dim)
            
            if res1.matched_count == ch.dim && res0.matched_count == 0
                println("  ✔ [VERIFICATION PASSED] Strict SO(5) multiplet match confirmed!")
            else
                println("  ✖ [VERIFICATION WARNING] Incomplete match or unexpected parity mixing!")
            end
            
            # Show first few matched multiplet levels
            n_show = min(5, length(res1.matched_pairs))
            if n_show > 0
                println("  Lowest $n_show Matched Multiplet Levels:")
                for i in 1:n_show
                    e_ch, e_ne, diff = res1.matched_pairs[i]
                    @printf("    Level %2d: E_ch = %.12f  |  E_ne(p=1) = %.12f  |  |ΔE| = %.2e\n",
                            i, e_ch, e_ne, diff)
                end
            end
            println()
        end
    end
    println("="^84)
end

if abspath(PROGRAM_FILE) == @__FILE__
    generate_report()
end
