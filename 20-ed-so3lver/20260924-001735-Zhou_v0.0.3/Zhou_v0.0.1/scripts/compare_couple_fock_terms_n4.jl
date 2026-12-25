# Expand Zhou's two-segment scalar CoupleDecomps into the common four-flavor
# Fock convention and compare their action with independent four-flavor terms.
include(joinpath(@__DIR__, "diagnose_original_so5_n4.jl"))
using Random

function expand_scalar_couples(cpds, nm)
    nf = 4
    maps = [Dict((m-1)*2+f => (m-1)*nf+f+2*(p-1)
                 for m=1:nm for f=1:2) for p=1:2]
    allterms = Term[]
    for cpd in cpds
        cpd.ch[2,2] == 0 || error("Only total scalar channels supported")
        cpd.ch[1,1] == cpd.ch[1,2] || error("Unequal segment ranks")
        l2 = cpd.ch[1,1]
        for m2=-l2:2:l2
            l = l2/2; m = m2/2
            cg = (-1)^Int(round(l-m)) / sqrt(l2+1)
            local1 = cpd.amd[1] === :Identity ? one(Terms) : GetComponent(cpd.amd[1],l,m)
            local2 = cpd.amd[2] === :Identity ? one(Terms) : GetComponent(cpd.amd[2],l,-m)
            global1 = RelabelOrbs(local1, maps[1])
            global2 = RelabelOrbs(local2, maps[2])
            append!(allterms, (cpd.coeff*cg) * (global1*global2))
        end
    end
    return allterms
end

pair_mat = [0 1 0 0; 0 0 0 0; 0 0 0 1; 0 0 0 0]
fock_h = GetDenIntTerms(nm, 4) - 0.9437 * GetPairIntTerms(nm,4,pair_mat)
perm = [1,3,2,4]
orbmap = Dict((m-1)*4+f => (m-1)*4+perm[f] for m=1:nm for f=1:4)
fock_c2 = RelabelOrbs(GetC2Terms(nm,4,:Sp), orbmap)
correction = CoupleDecomps([den,den], ConvPsPot(Dict([2s-l=>1.0 for l=0:2s]))...,
                             [0 0;0 0;0 0])
split_h = expand_scalar_couples(cpd_hmt,nm)
split_c2 = expand_scalar_couples(cpd_c2,nm)
split_c2_fixed = expand_scalar_couples(cpd_c2+correction,nm)
qnd = [GetNeQNDiag(nm*4),GetLz2QNDiag(nm,4)]
bs = Basis(Confs(nm*4,[2nm,0],qnd;disp_std=false))
ops = Dict("fock_h"=>Operator(bs,fock_h),
           "split_h"=>Operator(bs,split_h),
           "fock_c2"=>Operator(bs,fock_c2),
           "split_c2"=>Operator(bs,split_c2),
           "split_c2_fixed"=>Operator(bs,split_c2_fixed))
println("COMMON_FOCK_DIM=",bs.dim," TERM_COUNTS=",
        Dict(k=>v.ntm for (k,v) in ops))
Random.seed!(122)
for trial=1:3
    x = randn(ComplexF64,bs.dim); x ./= norm(x)
    yh = ops["fock_h"]*x
    yc = ops["fock_c2"]*x
    println("TRIAL=",trial,
            " H_REL=",norm(ops["split_h"]*x-yh)/max(1,norm(yh)),
            " C2_ORIGINAL_REL=",norm(ops["split_c2"]*x-yc)/max(1,norm(yc)),
            " C2_FIXED_REL=",norm(ops["split_c2_fixed"]*x-yc)/max(1,norm(yc)))
end
