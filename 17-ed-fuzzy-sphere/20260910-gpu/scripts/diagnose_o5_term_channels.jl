using FuzzifiED
using LinearAlgebra

function matrix_unit(n, i, j)
    result = zeros(Float64, n, n)
    result[i, j] = 1.0
    return result
end

function o5_terms(N)
    nf = 6
    FuzzifiED.ElementType = Float64
    FuzzifiED.ObsNormRadSq = N
    matu = Matrix{ComplexF64}(I, nf, nf)
    for i in (1, 3)
        matu[i:i+1, i:i+1] = [1 / sqrt(2) 1 / sqrt(2); im / sqrt(2) -im / sqrt(2)]
    end
    matv = [matu' * (matrix_unit(nf, i, nf) + matrix_unit(nf, nf, i)) * matu
            for i in 1:5]
    density = SimplifyTerms(GetIntegral(GetDensityObs(N, nf)' * GetDensityObs(N, nf)))
    gradient = SimplifyTerms(GetIntegral(
        GetDensityObs.(N, nf, matv)' * Laplacian.(GetDensityObs.(N, nf, matv))))
    field = SimplifyTerms(GetPolTerms(N, nf, matrix_unit(nf, nf, nf)))
    return (; density, gradient, field)
end

flavour(orb, nf=6) = mod(orb - 1, nf) + 1

function channel_key(term)
    ops = collect(zip(term.cstr[1:2:end], term.cstr[2:2:end]))
    creates = [flavour(o) for (p, o) in ops if p == 1]
    annihilates = [flavour(o) for (p, o) in ops if p == 0]
    delta = ntuple(f -> count(==(f), creates) - count(==(f), annihilates), 6)
    active = Tuple(findall(!=(0), delta))
    involved = Tuple(sort!(unique(vcat(creates, annihilates))))
    return (body=length(creates), creates=Tuple(creates), annihilates=Tuple(annihilates),
            delta=delta, active=active, involved=involved)
end

function summarize(label, terms)
    by_body = Dict{Int,Int}()
    by_delta = Dict{Tuple{Int,NTuple{6,Int}},Tuple{Int,Float64}}()
    by_involved = Dict{Tuple{Int,Tuple{Vararg{Int}}},Tuple{Int,Float64}}()
    patterns = Dict{Tuple{Int,Tuple{Vararg{Int}},Tuple{Vararg{Int}}},Tuple{Int,Float64}}()
    for term in terms
        key = channel_key(term)
        by_body[key.body] = get(by_body, key.body, 0) + 1
        dk = (key.body, key.delta)
        n, w = get(by_delta, dk, (0, 0.0)); by_delta[dk] = (n + 1, w + abs(term.coeff))
        ik = (key.body, key.involved)
        n, w = get(by_involved, ik, (0, 0.0)); by_involved[ik] = (n + 1, w + abs(term.coeff))
        pk = (key.body, key.creates, key.annihilates)
        n, w = get(patterns, pk, (0, 0.0)); patterns[pk] = (n + 1, w + abs(term.coeff))
    end
    println("[$label] terms=$(length(terms)) body_counts=$(sort!(collect(by_body)))")
    println("[$label] occupation-transfer channels")
    for (key, value) in sort!(collect(by_delta); by=x -> (x.first[1], x.first[2]))
        println("  body=$(key[1]) delta=$(key[2]) count=$(value[1]) abscoeff=$(value[2])")
    end
    println("[$label] involved-flavour sets")
    for (key, value) in sort!(collect(by_involved); by=x -> (x.first[1], x.first[2]))
        println("  body=$(key[1]) flavours=$(key[2]) count=$(value[1]) abscoeff=$(value[2])")
    end
    println("[$label] ordered flavour strings")
    for (key, value) in sort!(collect(patterns); by=x -> (x.first[1], x.first[2], x.first[3]))
        println("  body=$(key[1]) create=$(key[2]) annihilate=$(key[3]) count=$(value[1]) abscoeff=$(value[2])")
    end
end

N = length(ARGS) == 0 ? 4 : parse(Int, only(ARGS))
terms = o5_terms(N)
summarize("density", terms.density)
summarize("gradient", terms.gradient)
summarize("field", terms.field)
