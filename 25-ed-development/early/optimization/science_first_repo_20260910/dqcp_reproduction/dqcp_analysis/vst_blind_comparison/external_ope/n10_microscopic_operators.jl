"""Frozen microscopic SO(5) tensor definitions used by the N=10 adapter.

This is the small production subset copied from the prior diagnostic source:
it contains definitions only, no state selection, result reader, bootstrap
input, or numerical OPE value.  It must be hash-bound by the task manifest.
"""
function sum_observables(coefficients, observables)
    length(coefficients) == length(observables) || error("coefficient/observable count mismatch")
    result=coefficients[1]*observables[1]
    for i in 2:length(observables); result += coefficients[i]*observables[i]; end
    StoreComps(result)
end

function vector_and_tensor_observables(nm)
    vector_density=[GetDensityObs(nm,NF_DQCP,matrix) for matrix in SO5_GAMMAS]
    gamma_plus=real.((SO5_GAMMAS[4]-im*SO5_GAMMAS[3])/sqrt(2))
    density_plus=GetDensityObs(nm,NF_DQCP,gamma_plus)
    density_zero=vector_density[2]
    q23=(density_zero'*vector_density[3]+vector_density[3]'*density_zero)/2
    q24=(density_zero'*vector_density[4]+vector_density[4]'*density_zero)/2
    tensor_f=StoreComps(q24-im*q23)
    tensor_g=sum_observables(collect((-1.0,4.0,-1.0,-1.0,-1.0))./sqrt(20),
        Any[observable'*observable for observable in vector_density])
    (density_zero=density_zero,density_plus=density_plus,tensor_f=tensor_f,tensor_g=tensor_g)
end
