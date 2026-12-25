# Small, complete-matrix check of the runner-level cache against upstream.
# Run with the pinned FuzzifiED project and one Julia/BLAS thread.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "segment_operator_row_cache.jl"))

FuzzifiED.ElementType = Float64
BLAS.set_num_threads(1)
nm = parse(Int, get(ENV, "SO5_TEST_NM", "3"))
nm in (3, 4) || error("This complete-matrix test supports N=3 or N=4")
ne = 2nm
s = (nm - 1) / 2
qnd_pt = [GetNeQNDiag(2nm), GetLz2QNDiag(nm, 2),
    GetFlavQNDiag(nm, 2, [1, -1])]
sec_pt = stack([[ne1, ((nm + 1) * ne1) % 2, 0] for ne1 = 0:ne])
sec_tot = [ne, 0, 0]

Δ = GetPairingMod(nm, 2, [0 1; 0 0])
n = GetDensityMod(nm, 2, [1 0; 0 1])
cpd_nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
    SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
    2 * CoupleDecomps([n, n], ConvPsPot(RecoupleAngMom(s, [1]))...,
        [0 0; 0 0; 0 0])
cpd_ΔΔ = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
    SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
    CoupleDecomps([Δ', Δ], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
    CoupleDecomps([Δ, Δ'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
cpd_hmt = cpd_nn - 0.9437 * cpd_ΔΔ

tms_c2_sg = GetC2Terms(nm, 2, :SU) +
    (4 - 2) / 4 * GetPolTerms(nm, 2)
cpd_c2 = SingleSegCouple(2, 1, tms_c2_sg, [0, 0, 0]) +
    SingleSegCouple(2, 2, tms_c2_sg, [0, 0, 0]) +
    CoupleDecomps([n, n], ConvPsPot(Dict([2s - l => -0.5 for l = 0:2s]))...,
        [0 0; 0 0; 0 0]) +
    CoupleDecomps([Δ', Δ], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))...,
        [2 -2; 0 0; 0 0]) +
    CoupleDecomps([Δ, Δ'], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))...,
        [-2 2; 0 0; 0 0])

s_rng = 0:(nm - 2)
sgsp = BuildSegSpaces(2nm, sec_pt, qnd_pt, GetLzLpTerms(nm, 2),
    GetC2Terms(nm, 2, :SU),
    [Float64[s * (s + 1)] for s in s_rng])

let
budget = parse(Int, get(ENV, "SO5_SEG_CACHE_TEST_BYTES",
    string(typemax(Int))))
cache = SegmentOperatorRowCache(budget)
checked_blocks = 0
max_dim = 0
for is in eachindex(sgsp), js in is:length(sgsp)
    # Same pair traversal and final-use policy as the N=10 example.
    keep_a = js < length(sgsp)
    keep_b = is < js
    spaces = [sgsp[is], sgsp[js]]
    for cpd in (cpd_hmt, cpd_c2)
        raw = BuildSegOperators(spaces, cpd; num_th = 1, disp_std = false)
        cached = build_segment_operators_with_optional_cache!(cache,
            spaces[1], spaces[2], cpd;
            num_th = 1, keep_a, keep_b)
        fallback = build_segment_operators_with_optional_cache!(nothing,
            spaces[1], spaces[2], cpd; num_th = 1)
        for l in 0:2
            cpsp = BuildCompSpace(spaces, sec_tot, 2l; disp_std = false)
            cpsp.dim == 0 && continue
            raw_op = BuildCompOperator(cpsp, cpsp, cpd, raw;
                disp_std = false)
            cached_op = BuildCompOperator(cpsp, cpsp, cpd, cached;
                disp_std = false)
            fallback_op = BuildCompOperator(cpsp, cpsp, cpd, fallback;
                disp_std = false)
            matrix_raw = Matrix(raw_op; num_th = 1, disp_std = false)
            matrix_cached = Matrix(cached_op; num_th = 1, disp_std = false)
            matrix_fallback = Matrix(fallback_op; num_th = 1,
                disp_std = false)
            @test matrix_cached ≈ matrix_raw atol = 1e-11 rtol = 1e-11
            @test matrix_fallback ≈ matrix_raw atol = 1e-11 rtol = 1e-11
            x = [sin(Float64(k)) for k in 1:cpsp.dim]
            @test cached_op * x ≈ raw_op * x atol = 1e-11 rtol = 1e-11
            @test eigvals(Symmetric(matrix_cached)) ≈
                eigvals(Symmetric(matrix_raw)) atol = 1e-10 rtol = 1e-10
            checked_blocks += 1
            max_dim = max(max_dim, cpsp.dim)
        end
    end
    if js == length(sgsp)
        retire_segment_operator_rows!(cache, sgsp[is], 1)
    end
    if is == js
        retire_segment_operator_rows!(cache, sgsp[js], 2)
    end
end

stats = segment_operator_cache_stats(cache)
@test checked_blocks > 0
pair_count = length(sgsp) * (length(sgsp) + 1) ÷ 2
unique_rows = 2 * 2 * length(sgsp) # two parts and H/C₂
@test stats.hits + stats.builds == 4 * pair_count
@test stats.max_resident_bytes <= budget
if budget == typemax(Int)
    @test stats.hits == 4 * pair_count - unique_rows
    @test stats.builds == unique_rows
end
@test stats.mutations == 0
@test stats.resident_bytes == 0
mutable_cpd = deepcopy(cpd_hmt)
mutation_cache = SegmentOperatorRowCache(typemax(Int))
first_row = get_segment_operator_row!(mutation_cache, sgsp[1], mutable_cpd,
    1; num_th = 1)
mutable_cpd[1].coeff *= 1.01
@test get_segment_operator_row!(mutation_cache, sgsp[1], mutable_cpd,
    1; num_th = 1) === first_row
mutable_cpd[1].sec[1, 1] += 2
@test get_segment_operator_row!(mutation_cache, sgsp[1], mutable_cpd,
    1; num_th = 1) !== first_row
@test segment_operator_cache_stats(mutation_cache).mutations == 1
println("nm=$nm cache_budget=$budget checked_blocks=$checked_blocks max_dim=$max_dim cache_stats=$stats")
end
