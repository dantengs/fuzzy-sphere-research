using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerCompactRBMAdapter.jl"))
using .FourTowerCompactRBMAdapter
using .FourTowerCompactRBMAdapter.FourTowerRBMAdapter

checks = 0
function check(condition, message)
    global checks += 1
    condition || error("adapter test failed: $message")
end

hden = Diagonal([1.0, 2.0, 4.0, 7.0])
hpair = [
    0.0 0.2 0.0 0.0
    0.2 0.0 0.1 0.0
    0.0 0.1 0.0 0.3
    0.0 0.0 0.3 0.0
]
backend = build_lazy_backend(
    9, 4,
    (y, x) -> mul!(y, hden, x),
    (y, x) -> mul!(y, hpair, x);
    label="test:N9-lazy-contract",
)
x = [0.2, -0.3, 0.5, 0.7]
X = hcat(x, reverse(x))
v = -0.915

check(backend.N == 9, "N=9 identity")
check(hasmethod(build_four_tower_lazy_backend, Tuple{}),
      "FourTower N=9 block-lazy constructor is exposed")
check(hasmethod(build_four_tower_edge_lazy_backend, Tuple{}),
      "FourTower edge-lazy diagnostic constructor is exposed")
check(hasmethod(FourTowerCompactRBMAdapter.build_four_tower_compact_backend, Tuple{}),
      "FourTower compact C+ W+++ constructor is exposed")
compact_n4 = FourTowerCompactRBMAdapter.build_four_tower_compact_backend(4)
check(hasproperty(compact_n4.native, :sector),
      "compact native sector remains available")
check(hasproperty(compact_n4.native, :isometry),
      "compact native isometry remains available")
check(!hasproperty(compact_n4.native, :actions),
      "construction-only symmetry actions are released")
check(!hasproperty(compact_n4.native, :projector),
      "construction-only compact projector is released")
check(backend.dimension == 4, "lazy dimension")
check(norm(apply_hden(backend, x) - hden * x) < 1e-14, "Hden vector action")
check(norm(apply_hpair(backend, x) - hpair * x) < 1e-14, "Hpair vector action")
check(norm(apply_affine(backend, v, x) - (hden + v * hpair) * x) < 1e-14,
      "affine vector action")
check(norm(apply_affine(backend, v, X) - (hden + v * hpair) * X) < 1e-14,
      "affine block action")
affine_a = affine_operator(backend, v)
affine_b = affine_operator(backend, -0.910)
check(affine_a.temporary !== affine_b.temporary,
      "concurrent eigensolves must not share affine scratch")
check(norm(affine_a * x - (hden + v * hpair) * x) < 1e-14,
      "scratch-backed affine action")
operator_backend = build_operator_backend(
    9, Matrix(hden), hpair; label="test:compact-operator-contract",
)
check(norm(apply_affine(operator_backend, v, x) - (hden + v * hpair) * x) < 1e-14,
      "generic compact-operator bridge")
solution = solve_lowest(backend, v, 2; krylov_dim=4)
reference = eigen(Symmetric(Matrix(hden) + v * hpair))
check(maximum(abs.(solution.energies - reference.values[1:2])) < 1e-12,
      "lazy Lanczos energies")
check(maximum(solution.residual_normalized) < 1e-12,
      "lazy Lanczos residual")
check(solution.orthogonality_error < 1e-12, "lazy Lanczos orthogonality")

println("FourTowerRBMAdapter tests: $checks/$checks passed")
