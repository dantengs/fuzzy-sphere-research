# Independent full-Fock test of the flavor Sp(2) Casimir in the same N=4 model.
using FuzzifiED
using LinearAlgebra
using Random
FuzzifiED.ElementType = Float64

nm = 4
nf = 4
ne = 2nm
g = 0.9437
pair_mat = [0 1 0 0; 0 0 0 0; 0 0 0 1; 0 0 0 0]
ham_terms = GetDenIntTerms(nm, nf) - g * GetPairIntTerms(nm, nf, pair_mat)
# FuzzifiED's :Sp uses Ω pairs (1,3),(2,4). Swap flavors 2 and 3 so Ω
# pairs become (1,2),(3,4), matching the two segment pairing matrices.
perm = [1, 3, 2, 4]
orbmap = Dict((m-1)*nf+f => (m-1)*nf+perm[f] for m=1:nm for f=1:nf)
c2_terms = RelabelOrbs(GetC2Terms(nm, nf, :Sp), orbmap)
qnd = [GetNeQNDiag(nm*nf), GetLz2QNDiag(nm,nf)]
cfs = Confs(nm*nf, [ne,0], qnd; disp_std=false)
bs = Basis(cfs)
ham = Operator(bs, ham_terms)
c2 = Operator(bs, c2_terms)
println("FOCK_LZ0_DIM=", bs.dim, " H_TERMS=", length(ham_terms),
        " C2_TERMS=", length(c2_terms))
Random.seed!(42)
for trial=1:3
    x = randn(bs.dim); x ./= norm(x)
    hx = ham*x; cx = c2*x
    hcx = ham*cx; chx = c2*hx
    println("TRIAL=",trial," COMM_ACTION_REL=",norm(hcx-chx)/max(1,norm(hcx),norm(chx)),
            " C2_QUADRATIC=",dot(x,cx), " H_QUADRATIC=",dot(x,hx))
end
energies, states = GetEigensystemKrylov(ham, 3, Float64;
                                        tol=1e-10, ncv=30, disp_std=false)
for j in eachindex(energies)
    psi = states[:,j]
    w = c2*psi
    label = dot(psi,w)
    println("FOCK_E=",energies[j]," C2=",label,
            " C2_RES=",norm(w-label*psi)/max(1,norm(w)),
            " H_RES=",norm(ham*psi-energies[j]*psi)/max(1,norm(ham*psi)))
end
