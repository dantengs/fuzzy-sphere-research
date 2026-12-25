# Run each sector in a fresh, externally sealed Julia process.
# --check SCRIPT NEW_ROOT or SCRIPT COLD_DIR NEW_ROOT. All paths absolute.
using SHA

length(ARGS) == 3 || error("ED timing arguments")
const ED_CHECK = ARGS[1] == "--check"
const ED_SCRIPT = ARGS[ED_CHECK ? 2 : 1]
const ED_COLD = ED_CHECK ? nothing : ARGS[2]
const ED_ROOT = ARGS[3]
const ED_VECTOR = basename(ED_SCRIPT) == "vector.jl"
const ED_PIN = ED_VECTOR ? "d138b4d0245e42770053b0930b866b59e44241ef" :
                           "4b38d211788554bb598158ecfc089fcd439865bc"

function check_source()
    VERSION == v"1.11.7" && Threads.nthreads() == 1 || error("Julia runtime")
    isabspath(ED_SCRIPT) && basename(ED_SCRIPT) in ("onegap.jl", "vector.jl") ||
        error("ED entrypoint")
    # The original scalar snapshot used CRLF, the vector snapshot LF.
    entry = ED_VECTOR ? "3951512205e3eb037baf5a8087ce3be839ec9b16b2577a26829dd08d61894f88" :
                        "995025d9c9337717d4f0e0b8c49c1785cc67556d5cf33c74868ec6886a6e303d"
    model = ED_VECTOR ? "90c7fc353480a27a677518f0db986ed4650579c3929b6bfde42cdea673f06f4b" :
                        "e60fbd7b0a03abf4ee46237aa3a5f67f6183e3a2f07aba112f86421751f993f3"
    bytes2hex(sha256(read(ED_SCRIPT))) == entry || error("ED source digest")
    bytes2hex(sha256(read(joinpath(dirname(ED_SCRIPT), "model.jl")))) == model ||
        error("ED model digest")
    ED_CHECK || (isabspath(ED_COLD) && isdir(ED_COLD)) || error("cold directory")
    isabspath(ED_ROOT) && !ispath(ED_ROOT) && !islink(ED_ROOT) || error("fresh root")
    mkdir(ED_ROOT; mode=0o700)
end

check_source()
const ED_INITIAL = joinpath(ED_ROOT, ED_CHECK ? "check" : "warmup")
empty!(ARGS)
append!(ARGS, [ED_INITIAL, ED_PIN, ED_CHECK ? "check" : "2"])
# onegap.jl calls main(ARGS...) at include time. vector.jl has a guard.
include(ED_SCRIPT)
ED_VECTOR && vector_main(ARGS)
BLAS.get_num_threads() == 1 || error("BLAS threads")

function reference_text(folder)
    file = joinpath(folder, ED_CHECK && ED_VECTOR ? "check.csv" : "reference.csv")
    isfile(file) && !islink(file) || error("missing reference")
    text = read(file, String)
    rows = split(chomp(text), '\n')
    meta = split(first(rows), ',')
    meta[2] == ED_PIN && meta[4:6] == ["1.11.7", "2.0.1", ED_CHECK ? "check" : "2"] ||
        error("reference identity")
    names = ED_VECTOR ? ["meta", "assembly", "trial", "restriction"] : ["meta", "assembly"]
    append!(names, ED_CHECK ? ["check"] : ED_VECTOR ? ["vector", "finite", "complete"] :
                                                       ["global", "odd", "gap", "finite", "complete"])
    [first(split(row, ','; limit=2)) for row in rows] == names || error("reference rows")
    endswith(text, ED_CHECK ? "check,pass\n" : "complete\n") || error("incomplete reference")
    text
end

function timed_reference(folder)
    args = [folder, ED_PIN, "2"]
    start = time_ns()
    if ED_VECTOR
        vector_main(args)
    else
        main(folder, ED_PIN, "2")
    end
    (time_ns() - start,)
end

function timing_table(filename, names, samples)
    length(samples) == 4 || error("repeat count")
    open(joinpath(ED_ROOT, filename), "w") do io
        println(io, "workload,repeat,elapsed_ns")
        for (i, sample) in enumerate(samples)
            length(sample) == length(names) || error("timer count")
            for (name, t) in zip(names, sample)
                t > 0 || error("timer")
                println(io, name, ',', i, ',', Int(t))
            end
        end
    end
end

function full_references()
    paths = [joinpath(ED_ROOT, "run$i") for i in 1:4]
    elapsed = map(timed_reference, paths)
    BLAS.get_num_threads() == 1 || error("BLAS threads")
    cold = reference_text(ED_COLD)
    for folder in [ED_INITIAL; paths]
        reference_text(folder) == cold || error("reference replay mismatch")
    end
    timing_table("timing.csv", ("reference",), elapsed)
end

# Separate full fixed-number spectrum, without symmetry labels or projection.
# Binary file contains Float64 levels followed by column-major eigenvectors.
function global_spectrum(path)
    start = time_ns()
    bs = Basis(Confs(10, [5], [GetNeQNDiag(10)]))
    op = Operator(bs, bs, hamiltonian(5, 3.160, 2.0); red_q=0, sym_q=0)
    H = Matrix(OpMat(op; type=Float64))
    built = time_ns()
    e, V = eigen(Symmetric(H))
    solved = time_ns()
    open(path, "w") do io
        write(io, e) == sizeof(e) && write(io, V) == sizeof(V) || error("short write")
    end
    saved = time_ns()

    n = binomial(10, 5)
    size(H) == size(V) == (n, n) && length(e) == n && issorted(e) ||
        error("spectrum dimension or order")
    all(isfinite, H) && all(isfinite, e) && all(isfinite, V) || error("nonfinite spectrum")
    norm(H-H') < 1e-10 && norm(H*V-V*Diagonal(e)) < 1e-9 &&
        norm(V'*V-I) < 1e-10 || error("eigenpair self-check")
    read(path) == reinterpret(UInt8, vcat(e, vec(V))) || error("spectrum readback")
    checked = time_ns()
    (levels=e, times=(built-start, solved-built, saved-solved, checked-saved))
end

function global_repeats()
    warm = global_spectrum(joinpath(ED_ROOT, "global_warmup.f64"))
    times = Vector{typeof(warm.times)}(undef, 4)
    for i in 1:4
        run = global_spectrum(joinpath(ED_ROOT, "global_run$i.f64"))
        isequal(run.levels, warm.levels) || error("global spectrum mismatch")
        times[i] = run.times
    end
    BLAS.get_num_threads() == 1 || error("BLAS threads")
    timing_table("spectrum_timing.csv",
                 ("global_assembly", "global_diagonalize", "global_write", "global_validate"),
                 times)
end

function optional_spectrum()
    status = try
        global_repeats()
        "PASS"
    catch err
        err isa InterruptException && rethrow()
        bt = catch_backtrace()
        open(joinpath(ED_ROOT, "spectrum_error.txt"), "w") do io
            showerror(io, err, bt)
            println(io)
        end
        "FAILED"
    end
    open(joinpath(ED_ROOT, "spectrum.status"), "w") do io
        println(io, status)
    end
end

if ED_CHECK
    reference_text(ED_INITIAL)
else
    full_references()
    ED_VECTOR || optional_spectrum()
end
