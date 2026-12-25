module O5Model222

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra

export build_model, expand_couplings, coefficient_map, coefficient_error

# All segment quantum-number rows: [Ne,2Lz,Q1,Q2,Nvector(mod 2)].
# Segment A=(+e1,-e1), B=(+e2,-e2), C=(zero-vector,scalar).
const ZERO_SHIFT = zeros(Int64, 5)

function coefficient_map(terms::Terms)
    out = Dict{Tuple,ComplexF64}()
    for term in terms, normal in NormalOrder(term)
        key = Tuple(normal.cstr)
        out[key] = get(out,key,0.0im) + normal.coeff
    end
    return out
end

function coefficient_error(a::Terms,b::Terms)
    da,db=coefficient_map(a),coefficient_map(b)
    keys_all=union(keys(da),keys(db))
    return maximum((abs(get(da,k,0im)-get(db,k,0im)) for k in keys_all);init=0.0)
end

function embed_terms(terms::Terms,part::Int)
    result=Term[]
    for term in terms
        string=copy(term.cstr)
        for i in 1:2:length(string)
            string[i]==-1 && continue
            local_o=string[i+1]
            string[i+1]=6*((local_o-1)÷2)+2*(part-1)+(local_o-1)%2+1
        end
        push!(result,Term(term.coeff,string))
    end
    return result
end

"""Expand scalar one-/two-active-segment couplings into six-flavour Terms.

Only small operator strings are generated, never many-body configurations.
This is also the independent CAR/phase validation interface for the model.
"""
function expand_couplings(couplings::CoupleDecomps)
    out=Term[]
    for cpd in couplings
        active=findall(x->x!==:Identity,cpd.amd)
        if length(active)==1
            p=only(active)
            cpd.ch[1,p]==0 || error("single-segment model term is not scalar")
            append!(out,cpd.coeff*embed_terms(cpd.amd[p].get_comp(0,0),p))
        elseif length(active)==2
            p,q=active
            l2=cpd.ch[1,p]
            l2==cpd.ch[1,q] || error("scalar model coupling has unequal ranks")
            for m2 in -l2:2:l2
                cg=(-1.0)^((l2-m2)÷2)/sqrt(l2+1)
                left=embed_terms(cpd.amd[p].get_comp(l2,m2),p)
                right=embed_terms(cpd.amd[q].get_comp(l2,-m2),q)
                append!(out,(cpd.coeff*cg)*(left*right))
            end
        else
            error("model validation supports one or two active segments")
        end
    end
    return out
end

function split_support(terms::Terms)
    intra=[Term[] for _ in 1:3]
    cross=Dict((p,q)=>Term[] for p in 1:3 for q in p+1:3)
    for term in terms
        parts=sort!(unique([((term.cstr[i+1]-1)%6)÷2+1
                           for i in 1:2:length(term.cstr) if term.cstr[i]!=-1]))
        if isempty(parts)
            push!(intra[1],term)
        elseif length(parts)==1
            p=only(parts);string=copy(term.cstr)
            for i in 1:2:length(string)
                string[i]==-1 && continue
                global_o=string[i+1]
                string[i+1]=2*((global_o-1)÷6)+(global_o-1)%2+1
            end
            push!(intra[p],Term(term.coeff,string))
        elseif length(parts)==2
            push!(cross[(parts[1],parts[2])],term)
        else
            error("unexpected genuine three-segment term in the O5 model")
        end
    end
    return intra,cross
end

function vector_matrices()
    mats=Matrix{ComplexF64}[]
    for (plus,minus) in ((1,2),(3,4))
        gp=zeros(ComplexF64,6,6);gm=zeros(ComplexF64,6,6)
        gp[plus,6]=1;gp[6,minus]=1
        gm[minus,6]=1;gm[6,plus]=1
        push!(mats,(gp+gm)/sqrt(2))
        push!(mats,(gp-gm)/(sqrt(2)*im))
    end
    g0=zeros(ComplexF64,6,6);g0[5,6]=g0[6,5]=1
    push!(mats,g0)
    return mats
end

function cross_channels(n,p,q,component)
    identity=Matrix{Float64}(I,2,2)
    scalar=[0.0 0.0;0.0 1.0]
    neutral=GetDensityMod(n,2,identity;mom_incr=true)
    zero_shift=zeros(Int64,5,2)
    if component==:density
        modes=[(neutral,neutral,zero_shift)]
    elseif component==:gradient
        q==3 || return CoupleDecomp[]
        scalar_density=GetDensityMod(n,2,scalar;mom_incr=true)
        pair_vector=GetPairingMod(n,2,[0.0 1.0;1.0 0.0];mom_incr=true)
        pair_scalar=GetPairingMod(n,2,scalar;mom_incr=true)
        forward=zeros(Int64,5,2)
        forward[1,:]=[2,-2];forward[5,:]=[2,0]
        modes=[(neutral,scalar_density,zero_shift),
               (pair_vector',pair_scalar,forward),
               (pair_vector,pair_scalar',-forward)]
    else
        error("unknown component")
    end
    channels=CoupleDecomp[]
    for (a,b,shift) in modes, rank in 0:n-1
        l2=2*rank
        # The upstream constructor consistently absorbs imaginary local-mode
        # phases into cpd.coeff when Float64 segment operators are requested.
        two=CoupleDecomps([a,b],[[l2 l2;l2 0]],[1.0],shift)
        append!(channels,InsertSegment(3,[p,q],two))
    end
    return channels
end

function decompose_component(n,full::Terms,component)
    intra,cross=split_support(full)
    result=CoupleDecomp[]
    for p in 1:3
        isempty(intra[p]) || append!(result,SingleSegCouple(3,p,intra[p],ZERO_SHIFT))
    end
    fits=NamedTuple[]
    for p in 1:3,q in p+1:3
        target=coefficient_map(cross[(p,q)])
        isempty(target) && continue
        residual=copy(target)
        for base in cross_channels(n,p,q,component)
            expansion=coefficient_map(expand_couplings([base]))
            norm2=sum(abs2,values(expansion))
            norm2<1e-25 && continue # identically Pauli-forbidden angular mode
            # Distinct tensor ranks and the three particle-transfer patterns
            # have orthogonal normal-ordered monomial supports/coefficients.
            coefficient=sum(conj(value)*get(target,key,0im) for (key,value) in expansion)/norm2
            abs(coefficient)<1e-14 && continue
            base.coeff*=coefficient
            push!(result,base)
            for (key,value) in expansion
                residual[key]=get(residual,key,0im)-coefficient*value
            end
            push!(fits,(parts=(p,q),rank=base.ch[1,p]÷2,
                        particle_shift=Tuple(base.sec[1,:]),coefficient=coefficient))
        end
        residual_error=maximum(abs,values(residual);init=0.0)
        residual_error<2e-11 || error("incomplete $(component) decomposition for $((p,q)): $residual_error")
    end
    reconstruction_error=coefficient_error(expand_couplings(result),full)
    reconstruction_error<2e-11 || error("full $component reconstruction failed: $reconstruction_error")
    return result,(reconstruction_error=reconstruction_error,channels=length(result),cross_fits=fits)
end

"""Construct exact ordinary O5-vector model components on three doublets.

Local rows are [Ne,2Lz,Q1,Q2,Nv], with last row compared modulo 2.
No local SU(2) Casimir restriction is used. The normal-order contractions are
included as one-body operators on the full Fock space, not replaced by constants.

Cross-rank coefficients are obtained by projecting the authoritative two-body
operator coefficients into the small SO(3) tensor basis. Every component is
reconstructed and checked at build time; this is not a many-body Fock fit.
"""
function build_model(n::Int;U1=0.197,h1=-0.0985)
    n>=3 || throw(ArgumentError("Norb must be at least three"))
    u0=n/(2*pi*(2*n-1))
    v0=-(n-1)/(4*pi*(2*n-1));v1=(n-1)/(4*pi*(2*n-3))
    q=(n-1)/(4*pi*n)
    scalar=zeros(Float64,6,6);scalar[6,6]=1
    contraction=Matrix(Diagonal([1.0,1.0,1.0,1.0,1.0,5.0]))
    full_density=SimplifyTerms(GetDenIntTerms(n,6,[u0/2])+GetPolTerms(n,6)/(4*pi))
    full_gradient=SimplifyTerms(sum(GetDenIntTerms(n,6,[v0/2,v1/2],m) for m in vector_matrices())
                                -q*GetPolTerms(n,6,contraction))
    full_field=GetPolTerms(n,6,scalar)
    density,dd=decompose_component(n,full_density,:density)
    gradient,dg=decompose_component(n,full_gradient,:gradient)
    field,df=decompose_component(n,full_field,:field)
    hamiltonian=density-U1*gradient+h1*field
    full_hamiltonian=SimplifyTerms(full_density-U1*full_gradient+h1*full_field)
    return (density=density,gradient=gradient,field=field,hamiltonian=hamiltonian,
            full_density=full_density,full_gradient=full_gradient,full_field=full_field,
            full_hamiltonian=full_hamiltonian,
            diagnostics=(density=dd,gradient=dg,field=df,pseudopotentials=(u0=u0,v0=v0,v1=v1,q=q)))
end

end # module
