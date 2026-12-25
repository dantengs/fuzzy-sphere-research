# Direct four-flavour Fock operators. The including module imports FuzzifiED
# and ITensors; this file deliberately has no dependency on Tcc or SO3lver.
# Site order: o = 4(m-1)+f, m=1:N, f=1:4, 2m_z=2(m-1)-(N-1).

"""Four exact U(1) charges, including BOTH SO(5) Cartans (no Z2 reduction)."""
function model_quantum_numbers(N::Integer)
    N >= 1 || throw(ArgumentError("N must be positive"))
    n = Int(N)
    charges = (
        Ne=ones(Int, 4n),
        Lz=[2m - (n - 1) for m in 0:n-1 for f in 1:4],
        Q13=[(1, 0, -1, 0)[f] for m in 1:n for f in 1:4],
        Q24=[(0, 1, 0, -1)[f] for m in 1:n for f in 1:4],
    )
    qnd = [FuzzifiED.QNDiag(String(name), collect(q), 1)
           for (name, q) in pairs(charges)]
    (; qnd, charges)
end

"""
    build_model_terms(N, g)

Standalone Zhou/TCC contact Hamiltonian `H = Hden - g*Hpair`, using
pseudopotentials `[1.0]` in FuzzifiED's native energy convention. `Hpair`
uses the *one-sided* pair matrix Ω[1,3]=Ω[2,4]=1, the direct image of the
TCC two-flavour matrix [0 1; 0 0] on segments A=(1,3), B=(2,4).
Do not antisymmetrize Ω: that would multiply this contact pairing by four.

`C2` has the same Sp(2) normalization as TCC (spinor 5/4, vector 2,
symmetric traceless tensor 5). The TCC even-N density phase corrects its
angular-mode representation and is already absent in this direct Fock form.
"""
function build_model_terms(N::Integer, g::Real)
    N >= 1 || throw(ArgumentError("N must be positive"))
    isfinite(g) || throw(ArgumentError("g must be finite"))
    n = Int(N)
    pair_matrix = zeros(Float64, 4, 4)
    pair_matrix[1, 3] = pair_matrix[2, 4] = 1.0
    Hden = FuzzifiED.SimplifyTerms(FuzzifiED.GetDenIntTerms(n, 4, [1.0]))
    Hpair = FuzzifiED.SimplifyTerms(FuzzifiED.GetPairIntTerms(n, 4, [1.0], pair_matrix))
    H = FuzzifiED.SimplifyTerms(Hden - Float64(g) * Hpair)
    L2 = FuzzifiED.SimplifyTerms(FuzzifiED.GetL2Terms(n, 4))
    C2 = FuzzifiED.SimplifyTerms(FuzzifiED.GetC2Terms(n, 4, :Sp))
    q = model_quantum_numbers(n)
    (; N=n, g=Float64(g), nf=4, no=4n, ne=2n,
       H, Hden, Hpair, L2, C2, qnd=q.qnd, charges=q.charges, pair_matrix)
end

"""
    terms_to_opsum(terms; identity_site=1)

Convert FuzzifiED Terms to ITensors OpSum, retaining constant terms as
`coefficient * I(identity_site)`. FuzzifiED 1.3's OpSum(Terms) wrapper
mistakes the identity sentinel [-1,-1] for Cdag at site -1. Operator order
is preserved; ITensors supplies the fermion strings when constructing MPOs.
"""
function terms_to_opsum(terms::FuzzifiED.Terms; identity_site::Integer=1)
    identity_site >= 1 || throw(ArgumentError("identity_site must be positive"))
    os = ITensors.OpSum()
    for term in FuzzifiED.SimplifyTerms(terms)
        isfinite(real(term.coeff)) && isfinite(imag(term.coeff)) ||
            throw(ArgumentError("nonfinite term coefficient"))
        # Keep a real MPO real when the exact stored coefficient has no
        # imaginary part; do not silently discard small genuine phases.
        coeff = iszero(imag(term.coeff)) ? real(term.coeff) : term.coeff
        spec = Any[coeff]
        iseven(length(term.cstr)) || throw(ArgumentError("invalid operator string"))
        for i in 1:2:length(term.cstr)
            kind, site = term.cstr[i], term.cstr[i+1]
            kind == -1 && continue
            kind in (0, 1) || throw(ArgumentError("unknown operator kind $kind"))
            site >= 1 || throw(ArgumentError("invalid operator site $site"))
            push!(spec, kind == 0 ? "C" : "Cdag", site)
        end
        length(spec) == 1 && push!(spec, "I", Int(identity_site))
        os += Tuple(spec)
    end
    os
end

"""Normal-ordered coefficients keyed by operator strings, including identity."""
function canonical_terms(terms::FuzzifiED.Terms; cutoff::Float64=1e-14)
    Dict(Tuple(t.cstr) => t.coeff
         for t in FuzzifiED.SimplifyTerms(terms; cutoff))
end

"""Coefficient comparison independent of input ordering and term duplication."""
function terms_coefficient_error(a::FuzzifiED.Terms, b::FuzzifiED.Terms;
                                 cutoff::Float64=1e-14)
    da = canonical_terms(a; cutoff)
    db = canonical_terms(b; cutoff)
    err = maximum((abs(get(da, k, 0im) - get(db, k, 0im))
                   for k in union(keys(da), keys(db))); init=0.0)
    scale = max(maximum(abs, values(da); init=0.0),
                maximum(abs, values(db); init=0.0))
    (; error=err, max_abs=err, relative=err / max(scale, eps(Float64)),
       n_a=length(da), n_b=length(db))
end

# The upstream Term adjoint assumes kind=0/1 and changes identity kind -1
# into 2. Strip identity sentinels before reversing and conjugating.
function _bridge_adjoint(terms::FuzzifiED.Terms)
    out = FuzzifiED.Term[]
    for t in terms
        ops = [(t.cstr[i], t.cstr[i+1]) for i in 1:2:length(t.cstr)
               if t.cstr[i] != -1]
        cstr = Int[]
        for (kind, site) in reverse(ops)
            append!(cstr, (1-kind, site))
        end
        isempty(cstr) && append!(cstr, (-1, -1))
        push!(out, FuzzifiED.Term(conj(t.coeff), cstr))
    end
    out
end

"""Cheap source-term checks: Hermiticity and exact charge conservation."""
function operator_term_checks(terms::FuzzifiED.Terms, qnd;
                              atol::Real=1e-11)
    hermitian_error = terms_coefficient_error(terms, _bridge_adjoint(terms)).error
    charge_shifts = Dict{String,Int}()
    finite = all(t -> isfinite(real(t.coeff)) && isfinite(imag(t.coeff)), terms)
    for q in qnd
        shift_max = 0
        for t in FuzzifiED.SimplifyTerms(terms)
            shift = 0
            for i in 1:2:length(t.cstr)
                p, o = t.cstr[i], t.cstr[i+1]
                p == -1 && continue
                p in (0, 1) || throw(ArgumentError("invalid operator kind $p"))
                shift += (2p-1) * q.charge[o]
            end
            shift_max = max(shift_max, abs(shift))
        end
        charge_shifts[q.name] = shift_max
    end
    (; passed=finite && hermitian_error <= atol && all(iszero, values(charge_shifts)),
       finite, hermitian_error, charge_shifts)
end

"""Check all five model operators and return a compact TOML-safe report.
Throws on a failed check so an invalid model cannot enter DMRG silently.
"""
function operator_term_checks(model::NamedTuple; atol::Real=1e-11)
    checks = Dict{String,Any}()
    failed = String[]
    for name in (:H, :Hden, :Hpair, :L2, :C2)
        terms = getproperty(model, name)
        check = operator_term_checks(terms, model.qnd; atol)
        checks[String(name)] = Dict{String,Any}(
            "passed" => check.passed,
            "finite" => check.finite,
            "hermitian_error" => check.hermitian_error,
            "charge_shifts" => check.charge_shifts,
            "n_terms" => length(terms),
        )
        check.passed || push!(failed, String(name))
    end
    isempty(failed) || error("model operator checks failed: $(join(failed, ", "))")
    Dict{String,Any}("passed" => true, "atol" => Float64(atol), "operators" => checks)
end

# RelabelOrbs in older FuzzifiED filters the identity sentinel as an unmapped
# orbital. Preserve it explicitly while embedding a segment in four flavours.
function _bridge_relabel(terms::FuzzifiED.Terms, mapping)
    out = FuzzifiED.Term[]
    for t in terms
        cstr = copy(t.cstr)
        for i in 1:2:length(cstr)
            cstr[i] == -1 && continue
            cstr[i+1] = mapping[cstr[i+1]]
        end
        push!(out, FuzzifiED.Term(t.coeff, cstr))
    end
    out
end

"""
Expand scalar two-segment CoupleDecomps into four-flavour Terms, using
the exact TCC ope3 scalar CG convention. Called only by the optional gate;
the direct model itself does not require SO3lver.
"""
function expanded_scalar_coupling_terms(N::Integer, couplings;
                                        component=FuzzifiED.GetComponent)
    maps = (Dict(2o+f => 4o+(f == 1 ? 1 : 3) for o in 0:N-1 for f in 1:2),
            Dict(2o+f => 4o+(f == 1 ? 2 : 4) for o in 0:N-1 for f in 1:2))
    out = FuzzifiED.Term[]
    for cpd in couplings
        j1, j2 = cpd.ch[1,1], cpd.ch[1,2]
        j1 == j2 || throw(ArgumentError("non-scalar coupling channel"))
        j = Int(j1)
        j == j1 && j >= 0 || throw(ArgumentError("invalid doubled angular momentum"))
        for m in -j:2:j
            t1 = cpd.amd[1] === :Identity ? one(FuzzifiED.Terms) :
                 _bridge_relabel(component(cpd.amd[1], j/2, m/2), maps[1])
            t2 = cpd.amd[2] === :Identity ? one(FuzzifiED.Terms) :
                 _bridge_relabel(component(cpd.amd[2], j/2, -m/2), maps[2])
            cg = (isodd((j-m)÷2) ? -1.0 : 1.0) / sqrt(j+1)
            append!(out, (cpd.coeff * cg) * (t1 * t2))
        end
    end
    FuzzifiED.SimplifyTerms(out)
end

"""
    tcc_terms_gate(N; build_couplings, component=FuzzifiED.GetComponent, atol=1e-11)

Optional exact coefficient gate. The caller supplies `Tcc.build_terms` from
an environment containing SO3lver. This bridge never imports Tcc. Compares
the separate density, pairing and C2 terms before any matrix truncation.
"""
function tcc_terms_gate(N::Integer; build_couplings,
                        component=FuzzifiED.GetComponent, atol::Real=1e-11)
    direct = build_model_terms(N, 0.0)
    nn, dd, cc = build_couplings(Int(N))
    expand(c) = expanded_scalar_coupling_terms(N, c; component)
    den = terms_coefficient_error(direct.Hden, expand(nn))
    pair = terms_coefficient_error(direct.Hpair, expand(dd))
    c2 = terms_coefficient_error(direct.C2, expand(cc))
    (; passed=max(den.error, pair.error, c2.error) <= atol, N=Int(N),
       density=den, pairing=pair, casimir=c2, atol=Float64(atol))
end
