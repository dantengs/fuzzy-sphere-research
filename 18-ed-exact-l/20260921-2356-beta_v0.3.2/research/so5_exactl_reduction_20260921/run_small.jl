include("basis.jl")
using .ExactLReduction, LinearAlgebra
BLAS.set_num_threads(parse(Int,get(ENV,"PROBE_BLAS_THREADS","1")))
for N in (isempty(ARGS) ? [4,6] : parse.(Int,ARGS))
    N in (4,6) || error("This regression launcher only accepts N4/N6")
    result=build_reduced(N)
    t=time();result.report["adapter_validation"]=validate_adapter(result)
    result.report["adapter_validation_seconds"]=time()-t
    result.report["status"]="PASS_SMALL_N_REDUCED_OPERATOR_AND_ADAPTER_SPECTRUM"
    save_reduced(joinpath(@__DIR__,"local_N$(N)"),result)
    println("N=$N reduced_dimension=",size(result.Hd,1)," spectrum_error=",result.report["adapter_validation"]["ordered_spectrum_max_error"])
end
