# Interface probe ONLY. This is not an SO5 Hamiltonian or gamma physics backend.
using FuzzifiED, LinearAlgebra, TOML, SHA, Random
FuzzifiED.SilentStd = true
FuzzifiED.NumThreads = 1
BLAS.set_num_threads(1)
n = 16
# Analytic tridiagonal Laplacian, stored once as lower-triangle CSC.
colptr = Int64[1]
rowid = Int64[]
elval = Float64[]
for j in 1:n
    push!(rowid, j); push!(elval, 2.0)
    if j < n
        push!(rowid, j+1); push!(elval, -1.0)
    end
    push!(colptr, length(elval)+1)
end
mat = OpMat{Float64}(Int64(n), Int64(n), Int64(1), Int64(length(elval)), colptr, rowid, elval)
e, v = GetEigensystem(mat, 2; tol=1e-12, ncv=8, initvec=randn(MersenneTwister(20260922),n), num_th=1, disp_std=false)
order = sortperm(e); e = e[order]; v = v[:,order]
expected = [2-2cos(k*pi/(n+1)) for k in 1:2]
residuals = [norm(mat * v[:,i] - e[i] * v[:,i]) for i in 1:2]
eigenvalue_error = maximum(abs.(e-expected))
pass = eigenvalue_error < 1e-10 && maximum(residuals) < 1e-10
report = Dict("status"=>pass ? "PASS_INTERFACE_ONLY" : "FAIL_INTERFACE",
    "scope"=>"Analytic Laplacian. No SO5 target coordinates or physical matrix were constructed.",
    "dimension"=>n, "stored_lower_nnz"=>length(elval), "eigenvalues"=>e,
    "analytic_eigenvalues"=>expected, "max_eigenvalue_error"=>eigenvalue_error,
    "solver_residuals"=>residuals, "FuzzifiED_version"=>string(pkgversion(FuzzifiED)),
    "library_path"=>FuzzifiED.Libpath,
    "opmat_source_sha256"=>bytes2hex(open(sha256, joinpath(dirname(pathof(FuzzifiED)),"core","opmat.jl"))))
open(joinpath(@__DIR__,"opmat_interface_probe.toml"),"w") do io
    TOML.print(io, report)
end
println(report)
pass || error("Interface probe failed")
