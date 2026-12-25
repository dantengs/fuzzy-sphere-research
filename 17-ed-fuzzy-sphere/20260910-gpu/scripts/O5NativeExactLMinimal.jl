module O5NativeExactLMinimal

"""Minimal six-flavour O(5) implementation of the paper's native J-scheme.

This module constructs the coordinate count of a fixed total-L block directly
from six single-flavour angular-momentum towers.  It never constructs an
M-scheme state vector.  The first physical operator implemented in this basis
is the diagonal n6 field component of the ordinary-O(5) Hamiltonian.

The density and gradient interactions are intentionally not claimed here:
they require new six-tower reduced matrix elements and recoupling tasks beyond
the two- and three-flavour solvers shipped by FuzzySphereLDiag.jl.
"""

using Dates
using FuzzifiED
using FuzzySphereLDiag
using Printf

include(joinpath(@__DIR__, "ExactLProjectionPilot.jl"))
using .ExactLProjectionPilot: exact_l_dimension_census
include(joinpath(@__DIR__, "O5Phase1Common.jl"))
using .O5Phase1Common: COARSE_SECTORS, write_json, utc_now

export native_exact_l_field_report, write_native_exact_l_report

const J = FuzzySphereLDiag.JScheme
const PAPER_ARXIV = "2609.11675v1"
const PAPER_CODE_COMMIT = "b40b0a8491f1a19e6ded91039a8630893356727b"
const NFLAVOURS = 6

function _sector_spec(tag::AbstractString)
    selected = filter(spec -> spec.tag == tag, COARSE_SECTORS)
    length(selected) == 1 || error("unknown O(5) sector $tag")
    return only(selected)
end

"""All six-flavour occupation partitions at total filling N."""
function _occupations(N::Int)
    Channel{NTuple{NFLAVOURS,Int}}() do channel
        for n1 in 0:N, n2 in 0:N-n1, n3 in 0:N-n1-n2,
            n4 in 0:N-n1-n2-n3, n5 in 0:N-n1-n2-n3-n4
            n6 = N - n1 - n2 - n3 - n4 - n5
            put!(channel, (n1, n2, n3, n4, n5, n6))
        end
    end
end

"""Match the Cartan/modular labels used by `build_o5_sector`."""
function _allowed_occupation(n::NTuple{NFLAVOURS,Int}, spec)
    n1, n2, n3, n4, n5, _ = n
    return n1 - n2 == spec.q1 && n3 - n4 == spec.q2 &&
           mod(n1 + n2 + n3 + n4 + n5, 2) == spec.parity
end

"""Multiplicity of total `two_L` in a product of six tower irreps.

Each dictionary maps doubled angular momentum to the number of independent
highest-weight tower states (`alpha` multiplicity).  The dynamic program also
counts every allowed intermediate coupling path, so its final multiplicity is
the actual number of J-scheme vector coordinates.
"""
function _product_multiplicity(towers, two_L::Int)
    coupled = Dict{Int,Int}(0 => 1)
    for tower in towers
        next = Dict{Int,Int}()
        for (two_Ja, ma) in coupled, (two_Jb, mb) in tower
            for two_J in abs(two_Ja - two_Jb):2:(two_Ja + two_Jb)
                next[two_J] = get(next, two_J, 0) + ma * mb
            end
        end
        coupled = next
    end
    return get(coupled, two_L, 0)
end

"""Construct and independently certify one native exact-L O(5) field block."""
function native_exact_l_field_report(; N::Integer, sector::AbstractString="00p",
    ell::Integer=0, field_coefficient::Real=-0.0985)

    N = Int(N)
    ell = Int(ell)
    N >= 3 || error("N must be at least 3")
    ell >= 0 || error("L must be nonnegative")
    spec = _sector_spec(sector)
    target_ry = iseven(ell) ? 1 : -1
    spec.ry == target_ry || error(
        "L=$ell has Ry=$target_ry and is incompatible with sector $sector")

    started = time_ns()
    orbit = J.orbit(N)
    tower_multiplets = [J.multiplets(orbit, n) for n in 0:N]
    field_histogram = Dict{Int,Int}()
    accepted_occupations = 0
    nonempty_channels = 0

    for occ in _occupations(N)
        _allowed_occupation(occ, spec) || continue
        accepted_occupations += 1
        multiplicity = _product_multiplicity(
            ntuple(f -> tower_multiplets[occ[f] + 1], NFLAVOURS), 2ell)
        multiplicity == 0 && continue
        nonempty_channels += 1
        n6 = occ[6]
        field_histogram[n6] = get(field_histogram, n6, 0) + multiplicity
    end

    native_dim = sum(values(field_histogram); init=0)
    native_dim > 0 || error("native exact-L block is empty")
    native_construction_seconds = (time_ns() - started) / 1e9
    oracle_started = time_ns()
    census = exact_l_dimension_census(; N=N, sector=sector, ell=ell)
    oracle_validation_seconds = (time_ns() - oracle_started) / 1e9
    oracle_dim = Int(census["target_exact_l_dimension"])
    native_dim == oracle_dim || error(
        "native J-scheme dimension $native_dim disagrees with the independent " *
        "m-scheme multiplicity oracle $oracle_dim")

    field_levels = [Dict{String,Any}(
        "n6" => n6,
        "energy" => Float64(field_coefficient) * n6,
        "multiplicity" => multiplicity,
    ) for (n6, multiplicity) in sort!(collect(field_histogram); by=first)]

    elapsed = (time_ns() - started) / 1e9
    full_dim = Int(census["full_mscheme_dimension"])
    return Dict{String,Any}(
        "schema_version" => "o5-native-exact-l-minimal-v1",
        "status" => "validated-native-exact-l-field-component",
        "generated_utc" => utc_now(),
        "paper_arxiv" => PAPER_ARXIV,
        "paper_code_commit" => PAPER_CODE_COMMIT,
        "method" => "six single-flavour highest-weight towers coupled recursively to exact total L",
        "model" => "six-flavour ordinary O(5) fuzzy sphere",
        "implemented_operator" => "field component coefficient*n6",
        "unimplemented_operators" => ["density interaction", "gradient interaction"],
        "claim_scope" => "native exact-L coordinates and diagonal field component only; not a full O(5) Hamiltonian solve",
        "N" => N,
        "sector" => String(sector),
        "target_ell" => ell,
        "field_coefficient" => Float64(field_coefficient),
        "accepted_occupation_partitions" => accepted_occupations,
        "nonempty_native_channels" => nonempty_channels,
        "native_exact_l_dimension" => native_dim,
        "independent_oracle_dimension" => oracle_dim,
        "dimension_match" => true,
        "full_mscheme_dimension" => full_dim,
        "vector_dimension_reduction_factor" => full_dim / native_dim,
        "full_fp64_vector_bytes" => 8 * full_dim,
        "native_fp64_vector_bytes" => 8 * native_dim,
        "field_spectrum" => field_levels,
        "native_construction_seconds" => native_construction_seconds,
        "oracle_validation_seconds" => oracle_validation_seconds,
        "construction_seconds" => elapsed,
        "native_exact_l_basis" => true,
        "full_hamiltonian_implemented" => false,
        "gpu_backend" => false,
    )
end

function write_native_exact_l_report(report::AbstractDict, output_dir::AbstractString)
    output = abspath(output_dir)
    if ispath(output)
        isdir(output) || error("output exists and is not a directory: $output")
        isempty(readdir(output)) || error("output directory must be empty: $output")
    else
        mkpath(output)
    end
    summary = joinpath(output, "summary.json")
    spectrum = joinpath(output, "field_spectrum.csv")
    write_json(summary, report)
    open(spectrum, "w") do io
        println(io, "N,sector,L,n6,energy,multiplicity")
        for row in report["field_spectrum"]
            @printf(io, "%d,%s,%d,%d,%.17g,%d\n", report["N"],
                report["sector"], report["target_ell"], row["n6"],
                row["energy"], row["multiplicity"])
        end
    end
    return (summary=summary, spectrum=spectrum)
end

end # module
