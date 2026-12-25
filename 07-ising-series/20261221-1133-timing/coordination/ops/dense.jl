# One fresh fixed-number eigensystem. Verify the sealed binary externally.
using SHA

length(ARGS) == 2 || error("model path and fresh directory required")
const MODEL_PATH = ARGS[1]
const OUTPUT_DIR = ARGS[2]
isabspath(MODEL_PATH) && basename(MODEL_PATH) == "model.jl" || error("model path")
isabspath(OUTPUT_DIR) && !ispath(OUTPUT_DIR) && !islink(OUTPUT_DIR) || error("fresh output")
bytes2hex(sha256(read(MODEL_PATH))) ==
    "e60fbd7b0a03abf4ee46237aa3a5f67f6183e3a2f07aba112f86421751f993f3" ||
    error("scalar model digest")
VERSION == v"1.11.7" && Threads.nthreads() == 1 || error("Julia runtime")
include(MODEL_PATH)
Base.pkgversion(FuzzifiED) == v"2.0.1" || error("FuzzifiED version")
FuzzifiED.SilentStd = true
BLAS.set_num_threads(1)
BLAS.get_num_threads() == 1 || error("BLAS threads")

function global_spectrum(path)
    bs = Basis(Confs(10, [5], [GetNeQNDiag(10)]))
    op = Operator(bs, bs, hamiltonian(5, 3.160, 2.0); red_q=0, sym_q=0)
    H = Matrix(OpMat(op; type=Float64))
    e, V = eigen(Symmetric(H))
    open(path, "w") do io
        write(io, e) == sizeof(e) && write(io, V) == sizeof(V) || error("short write")
    end
end

mkdir(OUTPUT_DIR; mode=0o700)
global_spectrum(joinpath(OUTPUT_DIR, "global.f64"))
