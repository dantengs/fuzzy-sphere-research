module ZhouTensorLocalTerms

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using WignerSymbols

export tensor_couplings, tensor_f_fierz_couplings,
       tensor_fdag_fierz_couplings, tensor_g_fierz_couplings, direct_tensor_terms,
       expanded_coupling_terms, term_error

const τx = ComplexF64[0 1; 1 0]
const τy = ComplexF64[0 -im; im 0]
const τz = ComplexF64[1 0; 0 -1]
const id2 = Matrix{ComplexF64}(I, 2, 2)
const Γ = (kron(id2, τx), kron(id2, τz), kron(τx, τy),
           kron(τy, τy), kron(τz, τy))
const SEG = (1, 2, 1, 2)
const FL = (1, 1, 2, 2)

function products(which)
    raw = Tuple{ComplexF64,Int,Int}[]
    if which in (:F, :Fdag)
        for (j, z) in ((4, 1 + 0im), (3, which == :F ? -1im : 1im))
            push!(raw, (z/2, 2, j), (z/2, j, 2))
        end
    elseif which == :G || occursin(r"^G[1-5]$", String(which))
        chosen = if which == :G
            1:5
        else
            k = parse(Int, String(which)[2:end])
            k:k
        end
        weights = (-1, 4, -1, -1, -1) ./ sqrt(20)
        for j in chosen
            z = weights[j]
            push!(raw, (ComplexF64(z), j, j))
        end
    else
        error("tensor must be :F, :Fdag or :G")
    end
    raw
end

# A local four-flavour word is split into A=(old 1,3), B=(old 2,4).
# Moving all B fields to the right produces the fermionic inversion sign.
function split_words(which)
    words = Dict{Tuple{Tuple,Tuple},ComplexF64}()
    for (weight, i, j) in products(which)
        for a in 1:4, b in 1:4, c in 1:4, d in 1:4
            z = weight * Γ[i][a,b] * Γ[j][c,d]
            abs(z) < 1e-13 && continue
            fs = ((1,a), (0,b), (1,c), (0,d))
            segs = map(x -> SEG[x[2]], fs)
            inversions = sum(segs[p] == 2 && segs[q] == 1
                             for p in 1:3 for q in p+1:4)
            key = (Tuple((x[1], FL[x[2]]) for x in fs if SEG[x[2]] == 1),
                   Tuple((x[1], FL[x[2]]) for x in fs if SEG[x[2]] == 2))
            words[key] = get(words, key, 0im) + (isodd(inversions) ? -z : z)
        end
    end
    filter!(kv -> abs(last(kv)) > 1e-13, words)
    words
end

function shift(word)
    ne = sum(op[1] == 1 ? 1 : -1 for op in word; init=0)
    flav = sum((op[1] == 1 ? 1 : -1) * (op[2] == 1 ? 1 : -1)
               for op in word; init=0)
    (ne, 0, flav)
end

function local_obs(nm, word, electron)
    isempty(word) && return one(SphereObs)
    obs = one(SphereObs)
    for (dag, flav) in word
        obs *= dag == 1 ? electron[flav]' : electron[flav]
    end
    obs
end

"""SO3lver decomposition of the exact local l=0 Q_F/Q_G component at R²=radius2."""
function tensor_couplings(nm, which; radius2=1.0, required_flav=nothing)
    electron = [GetElectronObs(nm, 2, f; norm_r2=1.0) for f in 1:2]
    cpds = CoupleDecomp[]
    for ((wa, wb), z) in split_words(which)
        sa, sb = shift(wa), shift(wb)
        required_flav === nothing || (sa[3], sb[3]) == required_flav || continue
        if isempty(wb)
            obs = local_obs(nm, wa, electron)
            terms = SimplifyTerms(GetComponent(obs, 0, 0))
            isempty(terms) && continue
            append!(cpds, z * SingleSegCouple(2, 1, terms, collect(sa)))
        elseif isempty(wa)
            obs = local_obs(nm, wb, electron)
            terms = SimplifyTerms(GetComponent(obs, 0, 0))
            isempty(terms) && continue
            append!(cpds, z * SingleSegCouple(2, 2, terms, collect(sb)))
        else
            sec = hcat(collect(sa), collect(sb))
            obs = [StoreComps(local_obs(nm, wa, electron)),
                   StoreComps(local_obs(nm, wb, electron))]
            any(x -> all(isempty, values(x.comps)), obs) && continue
            obs = [SphereObs(x.s2, x.l2m,
                Dict(k => v for (k,v) in x.comps if !isempty(v))) for x in obs]
            # ContactCouple(l=0) is ∫√(4π)Y₀₀ O_A O_B = √(4π) Q₀₀.
            append!(cpds, (z / sqrt(4π)) * ContactCouple(obs, sec, 0))
        end
    end
    (1/radius2^2) * cpds
end

"""Q_G via the exact SO(5) Fierz identity in segment density and pairing fields."""
function tensor_g_fierz_couplings(nm; radius2=1.0)
    n = GetDensityObs(nm,2,Matrix{Float64}(I,2,2);norm_r2=1.0)
    Ω = Float64[0 1;0 0]
    pair = StoreComps(GetPairingObs(nm,2,Ω;norm_r2=1.0,mom_incr=false))
    # The pinned pairing field lowers orbital Lz by its labelled m. SO3lver
    # extracts reduced elements from increasing-m components, including m≠0.
    Δ = StoreComps(SphereObs(pair.s2,pair.l2m,
        (l2,m2) -> (isodd(m2÷2) ? -1 : 1) * pair.get_comp(l2,-m2)))
    zero_shift = [0,0,0]
    aa = SingleSegCouple(2,1,SimplifyTerms(GetComponent(n*n,0,0)),zero_shift)
    bb = SingleSegCouple(2,2,SimplifyTerms(GetComponent(n*n,0,0)),zero_shift)
    ab = ContactCouple([n,n],zeros(Int,3,2),0)/sqrt(4π)
    na = SingleSegCouple(2,1,SimplifyTerms(GetComponent(n,0,0)),zero_shift)
    nb = SingleSegCouple(2,2,SimplifyTerms(GetComponent(n,0,0)),zero_shift)
    pair_ab = ContactCouple([Δ',Δ],[2 -2;0 0;0 0],0)/sqrt(4π)
    pair_ba = ContactCouple([Δ,Δ'],[-2 2;0 0;0 0],0)/sqrt(4π)
    k = nm/(4π)
    (4/(sqrt(20)*radius2^2)) *
        (aa+bb-ab-k*(na+nb)-2*(pair_ab+pair_ba))
end

"""Q_F={ρ₂,ρ₄−iρ₃}/2 grouped into four segment-field contacts."""
function tensor_f_fierz_couplings(nm; radius2=1.0)
    n = GetDensityObs(nm,2,Matrix{Float64}(I,2,2);norm_r2=1.0)
    e1 = GetElectronObs(nm,2,1;norm_r2=1.0)
    e2 = GetElectronObs(nm,2,2;norm_r2=1.0)
    s1 = [-1 1;0 0;1 1]
    s2 = [1 -1;0 0;1 1]
    a = ContactCouple([n*e2+e2*n,e1'],s1,0)
    b = ContactCouple([e2,n*e1'+e1'*n],s1,0)
    c = ContactCouple([n*e1'+e1'*n,e2],s2,0)
    d = ContactCouple([e1',n*e2+e2*n],s2,0)
    (-a+b-c+d)/(sqrt(4π)*radius2^2)
end

"""Hermitian-conjugate Q_F† in the same factorized local convention."""
function tensor_fdag_fierz_couplings(nm; radius2=1.0)
    n = GetDensityObs(nm,2,Matrix{Float64}(I,2,2);norm_r2=1.0)
    e1 = GetElectronObs(nm,2,1;norm_r2=1.0)
    e2 = GetElectronObs(nm,2,2;norm_r2=1.0)
    s1 = [1 -1;0 0;-1 -1]
    s2 = [-1 1;0 0;-1 -1]
    a = ContactCouple([n*e2'+e2'*n,e1],s1,0)
    b = ContactCouple([e2',n*e1+e1*n],s1,0)
    c = ContactCouple([n*e1+e1*n,e2'],s2,0)
    d = ContactCouple([e1,n*e2'+e2'*n],s2,0)
    (a-b+c-d)/(sqrt(4π)*radius2^2)
end

function direct_tensor_terms(nm, which; radius2=1.0)
    rho = [GetDensityObs(nm, 4, Γ[i]; norm_r2=radius2) for i in 1:5]
    obs = zero(SphereObs)
    for (z, i, j) in products(which)
        obs += z * rho[i] * rho[j]
    end
    SimplifyTerms(GetComponent(obs, 0, 0))
end

function expanded_coupling_terms(nm, cpds)
    maps = (Dict(2o+f => 4o+(f == 1 ? 1 : 3)
                 for o in 0:nm-1 for f in 1:2),
            Dict(2o+f => 4o+(f == 1 ? 2 : 4)
                 for o in 0:nm-1 for f in 1:2))
    out = Term[]
    for cpd in cpds
        j1, j2 = cpd.ch[1,1], cpd.ch[1,2]
        j1 == j2 || error("non-scalar channel")
        for m in -j1:2:j1
            t1 = cpd.amd[1] === :Identity ? one(Terms) :
                 RelabelOrbs(GetComponent(cpd.amd[1], j1/2, m/2), maps[1])
            t2 = cpd.amd[2] === :Identity ? one(Terms) :
                 RelabelOrbs(GetComponent(cpd.amd[2], j2/2, -m/2), maps[2])
            z = cpd.coeff * float(clebschgordan(j1/2,m/2,j2/2,-m/2,0,0))
            append!(out, z * (t1 * t2))
        end
    end
    SimplifyTerms(out)
end

function term_error(a, b)
    da = Dict(Tuple(t.cstr) => t.coeff for t in SimplifyTerms(a))
    db = Dict(Tuple(t.cstr) => t.coeff for t in SimplifyTerms(b))
    keys_all = union(keys(da), keys(db))
    maximum((abs(get(da,k,0im)-get(db,k,0im)) for k in keys_all); init=0.0),
        length(da), length(db)
end

end
