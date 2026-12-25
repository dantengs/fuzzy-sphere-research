#!/usr/bin/env julia

# One unchanged SO(5) DQCP segment sector, with the loaded package selecting
# the pinned or in-place full eigensolve. No nst_max truncation is used.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using TOML

length(ARGS) in (3, 5) || error("usage: benchmark_so5_segment_sector.jl output.toml N pinned|inplace [reference-basis.bin reference.toml]")
output = abspath(ARGS[1])
nm = parse(Int, ARGS[2])
variant = ARGS[3]
variant in ("pinned", "inplace") || error("variant must be pinned or inplace")
nm >= 4 || error("N must be at least 4")
reference_basis = length(ARGS) == 5 ? ARGS[4] : ""
reference_toml = length(ARGS) == 5 ? TOML.parsefile(ARGS[5]) : nothing
variant == "pinned" || !isempty(reference_basis) || error("in-place run requires pinned reference")
Sys.islinux() || error("RSS readings require /proc/self/status")

FuzzifiED.ElementType = Float64
FuzzifiED.NumThreads = Threads.nthreads()
BLAS.set_num_threads(parse(Int, get(ENV, "SO3LVER_BLAS_THREADS", "1")))

root = normpath(get(ENV, "SO3LVER_ROOT", joinpath(@__DIR__, "..")))
archive_sha = "f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8"
archive = joinpath(root, "upstream", "FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz")
bytes2hex(open(sha256, archive)) == archive_sha || error("pinned archive SHA-256 differs")
source = realpath(get(ENV, "SO3LVER_SOURCE", joinpath(root, "upstream", "FuzzifiED.jl", "src", "FuzzifiED.jl")))
realpath(pathof(FuzzifiED)) == source || error("FuzzifiED loaded from another source")
seg_sources = unique(realpath(String(m.file)) for m in methods(BuildSegSpaces)
    if basename(String(m.file)) == "seg_space.jl")
length(seg_sources) == 1 || error("cannot locate a unique loaded seg_space.jl")
seg_source = only(seg_sources)
seg_source == realpath(joinpath(dirname(source), "so3lver", "core", "seg_space.jl")) ||
    error("loaded BuildSegSpaces method uses another source")

function rss_kib(field)
    for line in eachline("/proc/self/status")
        startswith(line, field * ":") || continue
        return parse(Int, split(line)[2])
    end
    error("/proc/self/status lacks $field")
end

ne = iseven(nm) ? nm : nm - 1
sec = reshape(Int64[ne, 0, 0], 3, 1)
qnd = [GetNeQNDiag(2nm), GetLz2QNDiag(nm, 2), GetFlavQNDiag(nm, 2, [1, -1])]
tms_lzlp = GetLzLpTerms(nm, 2)
tms_c2 = GetC2Terms(nm, 2, :SU)
c2_values = Float64[0, 2, 6]
c2_rng = [[v] for v in c2_values]
model_desc = "SO5DQCP;N=$nm;Ne=$ne;2Lz=0;flavour=0;C2=0,2,6;ratio=sqrt2;full-spectrum"

result = Dict{String,Any}(
    "status" => "running", "variant" => variant, "N" => nm,
    "sector" => vec(sec), "c2_values" => c2_values,
    "julia_version" => string(VERSION), "julia_threads" => Threads.nthreads(),
    "blas_threads" => BLAS.get_num_threads(), "host" => gethostname(),
    "upstream_archive_sha256" => archive_sha, "upstream_commit" => "877d1403f97a7044645af48df5caa8cd0e211a8a",
    "fuzzified_source" => source, "seg_space_method_source" => seg_source,
    "seg_space_method_source_sha256" => bytes2hex(open(sha256, seg_source)),
    "model_description_sha256" => bytes2hex(sha256(model_desc)),
    "reference_basis_sha256" => isempty(reference_basis) ? "" : bytes2hex(open(sha256, reference_basis)),
    "stages" => Dict{String,Any}(),
)

function save_result!()
    mkpath(dirname(output))
    open(output, "w") do io
        TOML.print(io, result)
    end
end

function stage!(f, name)
    GC.gc()
    live_before = 1024 * rss_kib("VmRSS")
    peak_before = 1024 * rss_kib("VmHWM")
    value, seconds, allocated, gc_seconds, _ = @timed f()
    result["stages"][name] = Dict(
        "seconds" => seconds, "allocated_bytes" => allocated,
        "gc_seconds" => gc_seconds, "live_before_bytes" => live_before,
        "live_after_bytes" => 1024 * rss_kib("VmRSS"),
        "peak_before_bytes" => peak_before,
        "peak_after_bytes" => 1024 * rss_kib("VmHWM"),
    )
    save_result!()
    println("END ", name, " seconds=", round(seconds; digits=3),
            " peak_gib=", round(result["stages"][name]["peak_after_bytes"] / 2.0^30; digits=3))
    flush(stdout)
    return value
end

function inventory(bs)
    terms = sqrt(2.0) * GetL2Terms(tms_lzlp) + tms_c2
    mat = OpMat(Operator(bs, terms); num_th=Threads.nthreads(), disp_std=false)
    return (mat.nel, length(mat.colptr), length(mat.rowid), length(mat.elval))
end

function physics_checks(spaces)
    bs = spaces[1].bs[1]
    l2 = OpMat(Operator(bs, GetL2Terms(tms_lzlp)); num_th=Threads.nthreads(), disp_std=false)
    c2 = OpMat(Operator(bs, tms_c2); num_th=Threads.nthreads(), disp_std=false)
    lp = OpMat(Operator(bs, spaces[1].bs1[1], tms_lzlp[2]); num_th=Threads.nthreads(), disp_std=false)
    l2_errors = Float64[]
    c2_errors = Float64[]
    lp_errors = Float64[]
    orth_errors = Float64[]
    for (ic2, space) in enumerate(spaces)
        U = space.sts[1]
        r = size(U, 2)
        if r > 0
            push!(orth_errors, norm(U' * U - I) / sqrt(r))
            push!(lp_errors, norm(lp * U - space.sts1[1]) / max(1.0, norm(space.sts1[1])))
        end
        for (il, l) in enumerate(space.l_rng[1])
            lo = space.ptr_st[1][il]
            hi = space.ptr_st[1][il + 1] - 1
            block = U[:, lo:hi]
            push!(l2_errors, norm(l2 * block - (l * (l + 2) / 4) * block) / max(1.0, norm(block)))
            push!(c2_errors, norm(c2 * block - c2_values[ic2] * block) / max(1.0, norm(block)))
        end
    end
    return Dict("max_orthogonality_error" => maximum(orth_errors; init=0.0),
                "max_l2_residual" => maximum(l2_errors; init=0.0),
                "max_c2_residual" => maximum(c2_errors; init=0.0),
                "max_lplus_image_residual" => maximum(lp_errors; init=0.0))
end

function spectrum(bs)
    terms = sqrt(2.0) * GetL2Terms(tms_lzlp) + tms_c2
    mat = OpMat(Operator(bs, terms); num_th=Threads.nthreads(), disp_std=false)
    dense = Matrix(mat; num_th=Threads.nthreads())
    values = variant == "pinned" ? eigen(Hermitian(dense)).values : eigen!(Hermitian(dense)).values
    return collect(values)
end

function projector_checks(reference, spaces)
    errors = Float64[]
    for ic2 in eachindex(spaces)
        U = reference[ic2].sts[1]
        V = spaces[ic2].sts[1]
        size(U) == size(V) || error("retained C2 rank differs")
        reference[ic2].l_rng[1] == spaces[ic2].l_rng[1] || error("L labels differ")
        reference[ic2].ptr_st[1] == spaces[ic2].ptr_st[1] || error("L multiplicities differ")
        for il in eachindex(spaces[ic2].l_rng[1])
            lo = spaces[ic2].ptr_st[1][il]
            hi = spaces[ic2].ptr_st[1][il + 1] - 1
            A = U[:, lo:hi]
            B = V[:, lo:hi]
            overlap = A' * B
            push!(errors, norm(B - A * overlap) / max(1.0, norm(B)))
        end
    end
    return maximum(errors; init=0.0)
end

save_result!()
try
    spaces = stage!("segment_basis") do
        BuildSegSpaces(2nm, sec, qnd, tms_lzlp, tms_c2, c2_rng)
    end
    bs = spaces[1].bs[1]
    d = bs.dim
    result["basis_dimension"] = d
    result["dense_float64_payload_bytes"] = 8d * d
    result["retained_ranks"] = [size(space.sts[1], 2) for space in spaces]
    result["m1_basis_dimension"] = spaces[1].bs1[1].dim
    result["l_labels"] = [space.l_rng[1] for space in spaces]
    result["multiplicities_by_l"] = [[space.ptr_st[1][i+1] - space.ptr_st[1][i]
                                      for i in eachindex(space.l_rng[1])] for space in spaces]
    save_result!()

    nnz, ncolptr, nrowid, nelval = stage!("sparse_operator_inventory") do
        inventory(bs)
    end
    result["l2c2_nnz"] = nnz
    result["l2c2_colptr_length"] = ncolptr
    result["l2c2_rowid_length"] = nrowid
    result["l2c2_value_length"] = nelval
    result["physics"] = stage!("physics_checks") do
        physics_checks(spaces)
    end
    maximum(values(result["physics"])) <= 1e-7 || error("segment symmetry residual exceeds 1e-7")

    if !isempty(reference_basis)
        reference_spaces = deserialize(reference_basis)
        result["max_projector_distance"] = stage!("projector_checks") do
            projector_checks(reference_spaces, spaces)
        end
        result["max_projector_distance"] <= 1e-7 || error("retained multiplet projectors differ")
        reference_toml["basis_dimension"] == d || error("basis dimension differs")
        reference_toml["retained_ranks"] == result["retained_ranks"] || error("C2 ranks differ")
        reference_toml["l_labels"] == result["l_labels"] || error("L labels differ")
        reference_toml["multiplicities_by_l"] == result["multiplicities_by_l"] || error("L multiplicities differ")
        reference_toml["l2c2_nnz"] == nnz || error("operator nnz differs")
    end

    if get(ENV, "SO3LVER_FULL_SPECTRUM", "1") == "1"
        eigvals = stage!("full_spectrum_check") do
            spectrum(bs)
        end
        result["spectrum_eigenvalues"] = eigvals
        if reference_toml !== nothing
            refvals = reference_toml["spectrum_eigenvalues"]
            length(eigvals) == length(refvals) || error("full spectrum length differs")
            result["max_eigenvalue_difference"] = maximum(abs.(eigvals .- refvals))
            result["max_eigenvalue_difference"] <= 1e-8 || error("full eigenvalue multiset differs")
        end
    end

    if variant == "pinned"
        basis_output = get(ENV, "SO3LVER_BASIS_OUTPUT", "")
        isempty(basis_output) && error("pinned run requires SO3LVER_BASIS_OUTPUT")
        serialize(basis_output, spaces)
        result["basis_output_sha256"] = bytes2hex(open(sha256, basis_output))
    else
        result["basis_output_sha256"] = ""
    end
    result["status"] = "complete"
    save_result!()
catch err
    result["status"] = "failed"
    result["error"] = sprint(showerror, err)
    save_result!()
    rethrow()
end
