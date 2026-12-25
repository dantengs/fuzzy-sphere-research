include(joinpath(@__DIR__, "O5Phase1bFullN6.jl"))
using .O5Phase1bFullN6
using CUDA
using KrylovKit
using LinearAlgebra
using SparseArrays

CUDA.allowscalar(false)
CUDA.functional() || error("CUDA.functional() returned false")
Int(CUDA.deviceid(CUDA.device())) == 0 || error("full-N6 CUDA smoke requires device ordinal zero")
string(CUDA.name(CUDA.device())) == "NVIDIA GeForce RTX 4070" ||
    error("full-N6 CUDA smoke requires NVIDIA GeForce RTX 4070")

process, output = CUDA.run_and_collect(`cmd /d /c echo fulln6-stdio`)
success(process) || error("full-N6 CUDA external-tool smoke process failed")
strip(output) == "fulln6-stdio" || error("full-N6 CUDA external-tool smoke output mismatch")

full_n6_unique_affine(x) = x * 1.0000000000000002 + 3.141592653589793
x = CUDA.fill(2.0, 257)
y = full_n6_unique_affine.(x)
CUDA.synchronize()
all(isfinite, Array(y)) || error("full-N6 CUDA FP64 compilation smoke result mismatch")

host = spdiagm(0 => collect(1.0:64.0))
gpu = CUDA.CUSPARSE.CuSparseMatrixCSC(host)
sum(Array(gpu * CUDA.fill(1.0, 64))) == sum(1.0:64.0) ||
    error("full-N6 cuSPARSE smoke result mismatch")
host_initial = Matrix{Float64}(I, 64, 4)
initial = KrylovKit.Block([CUDA.CuArray(Vector(view(host_initial, :, j))) for j in 1:4])
algorithm = KrylovKit.BlockLanczos(krylovdim=16, maxiter=10, tol=1e-8, qr_tol=1e-12,
    orth=KrylovKit.ModifiedGramSchmidt2(), eager=false, verbosity=0)
values, _, info = KrylovKit.eigsolve(v -> gpu * v, initial, 4, :SR, algorithm)
CUDA.synchronize()
isapprox(sort(Float64.(real.(values))), collect(1.0:4.0); atol=1e-12, rtol=1e-12) ||
    error("full-N6 GPU BlockLanczos smoke values mismatch")
Int(info.converged) == 4 || error("full-N6 GPU BlockLanczos smoke convergence mismatch")

provenance = O5Phase1bFullN6._aggregate_provenance(repeat("a", 64))
provenance["git_head"] == ENV["FULLN6_GIT_HEAD"] || error("full-N6 injected Git HEAD mismatch")
provenance["git_branch"] == ENV["FULLN6_GIT_BRANCH"] || error("full-N6 injected Git branch mismatch")
isempty(provenance["git_status"]) || error("full-N6 injected Git status must be clean")
O5Phase1bFullN6.FULL_N6_CUDA_STDIO_MODE == "file_redirect_stdin_devnull_no_pipe_v2" ||
    error("full-N6 CUDA stdio mode mismatch")

println("FULLN6_CUDA_STDIO_SMOKE_PASS")
