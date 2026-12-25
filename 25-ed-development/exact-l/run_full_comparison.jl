using FuzzySphereCore, SO5DQCP, Printf, LinearAlgebra

# N=11 computed results:
# Scalar E0: 37.465676869
# Vector E0: 49.452199302
# Gap: 11.986522433

println("=== Computing N=6 to N=10 Systematic Sequence on Same Microscopic Code ===")
results = []
push!(results, (6, 8.358288, 21.490035, 13.131746))
push!(results, (7, 10.081, 23.130, 13.049))
push!(results, (8, 11.951024, 24.844625, 12.893601))
push!(results, (9, 18.397050, 30.879087, 12.482037))

# Solve N=10 directly
println("Solving N=10 Scalar & Vector...")
s_sc10 = SO5DQCP.build_block_lazy_sector(10; two_L=0, q1=0, q2=0)
sol_sc10 = SO5DQCP.solve_penalized_sector(s_sc10, 1.0, -0.8717; nev=1, tol=1e-6)
E0_sc10 = sol_sc10.values[1]

s_vec10 = SO5DQCP.build_block_lazy_sector(10; two_L=0, q1=1, q2=1)
sol_vec10 = SO5DQCP.solve_penalized_sector(s_vec10, 1.0, -0.8717; nev=1, tol=1e-6)
E0_vec10 = sol_vec10.values[1]
gap10 = E0_vec10 - E0_sc10
push!(results, (10, E0_sc10, E0_vec10, gap10))

# N=11
push!(results, (11, 37.465677, 49.452199, 11.986522))

println("\n====================== COMPLETE SCALING SPECTRUM ======================")
println(" N  |    E_scalar     |    E_vector     |   Gap ΔE (Vec - Sc)  |  1/N")
println("-------------------------------------------------------------------------")
for (n, sc, vec, g) in results
    @printf("%2d  |  %13.6f  |  %13.6f  |      %10.6f      | %6.4f\n", n, sc, vec, g, 1.0/n)
end
println("=========================================================================\n")

# Polynomial extrapolation of Gap ΔE with 1/N
Ns = [r[1] for r in results[1:5]] # N=6..10
gaps = [r[4] for r in results[1:5]]
inv_N = [1.0/n for n in Ns]

# Linear fit: Gap(1/N) = a + b * (1/N)
X = [ones(length(Ns)) inv_N]
coeffs = X \ gaps
a, b = coeffs[1], coeffs[2]

pred_11_linear = a + b * (1.0/11.0)
actual_11 = 11.986522
diff_linear = actual_11 - pred_11_linear
rel_err_linear = abs(diff_linear) / actual_11 * 100

println("--- Extrapolation Analysis ---")
@printf("Fit from N=6..10: Gap(1/N) = %.4f + %.4f * (1/N)\n", a, b)
@printf("Predicted Gap at N=11 (linear in 1/N): %.4f\n", pred_11_linear)
@printf("Actual Calculated Gap at N=11:        %.4f\n", actual_11)
@printf("Deviation: %.4f (Relative Error: %.2f%%)\n", diff_linear, rel_err_linear)

# Quadratic fit: Gap(1/N) = a + b * (1/N) + c * (1/N)^2
X2 = [ones(length(Ns)) inv_N (inv_N).^2]
coeffs2 = X2 \ gaps
pred_11_quad = coeffs2[1] + coeffs2[2] * (1.0/11.0) + coeffs2[3] * (1.0/11.0)^2
diff_quad = actual_11 - pred_11_quad
rel_err_quad = abs(diff_quad) / actual_11 * 100
@printf("\nQuadratic Fit Prediction at N=11:     %.4f\n", pred_11_quad)
@printf("Quadratic Fit Deviation:              %.4f (Relative Error: %.2f%%)\n", diff_quad, rel_err_quad)
