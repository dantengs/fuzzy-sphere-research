include(joinpath(@__DIR__, "O5NativeExactLMinimal.jl"))
using .O5NativeExactLMinimal

function argument(name, default)
    prefix = "--$name="
    match = findfirst(value -> startswith(value, prefix), ARGS)
    return match === nothing ? default : split(ARGS[match], "="; limit=2)[2]
end

Ns = parse.(Int, split(argument("N", "6,7,8"), ','))
sector = argument("sector", "00p")
ell = parse(Int, argument("ell", "0"))
output_root = abspath(argument("output", joinpath(@__DIR__, "..", "results",
    "paper-native-exact-l")))

for N in Ns
    report = native_exact_l_field_report(; N=N, sector=sector, ell=ell)
    output = joinpath(output_root, "n$(N)-$(sector)-l$(ell)")
    paths = write_native_exact_l_report(report, output)
    println("N=$N full=$(report[\"full_mscheme_dimension\"]) " *
            "native=$(report[\"native_exact_l_dimension\"]) " *
            "reduction=$(report[\"vector_dimension_reduction_factor\"])x " *
            "seconds=$(report[\"construction_seconds\"]) summary=$(paths.summary)")
end
