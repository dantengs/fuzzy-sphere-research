# Independent N=4 transcription of the pinned, unmodified Zhou example.
# No affine scan, cache, modified package, or prepared operator is used.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
FuzzifiED.ElementType = Float64

nm = 4
ne = nm * 2
nf = 4
s = (nm - 1) / 2
qnd_pt = [GetNeQNDiag(nm * 2), GetLz2QNDiag(nm, 2),
          GetFlavQNDiag(nm, 2, [1, -1])]
tms_lzlp_pt = GetLzLpTerms(nm, 2)
tms_c2 = GetC2Terms(nm, 2, :SU)
sec_pt = stack([[ne1, ((nm + 1) * ne1) % 2, 0] for ne1 = 0:ne])
sec_tot = [ne, 0, 0]

Delta = GetPairingMod(nm, 2, [0 1; 0 0])
den = GetDensityMod(nm, 2, [1 0; 0 1])
cpd_nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
         SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
         2 * CoupleDecomps([den, den], ConvPsPot(RecoupleAngMom(s, [1]))..., [0 0; 0 0; 0 0])
cpd_DD = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
         SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
         CoupleDecomps([Delta', Delta], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
         CoupleDecomps([Delta, Delta'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
cpd_hmt = cpd_nn - 0.9437 * cpd_DD

tms_c2_sg = GetC2Terms(nm, 2, :SU) + (nf - 2) / 4 * GetPolTerms(nm, 2)
cpd_c2 = SingleSegCouple(2, 1, tms_c2_sg, [0, 0, 0]) +
         SingleSegCouple(2, 2, tms_c2_sg, [0, 0, 0]) +
         CoupleDecomps([den, den], ConvPsPot(Dict([2s-l => -0.5 for l = 0:2s]))..., [0 0; 0 0; 0 0]) +
         CoupleDecomps([Delta', Delta], ConvPsPot(Dict([2s-l => -1 for l = 0:2:2s]))..., [2 -2; 0 0; 0 0]) +
         CoupleDecomps([Delta, Delta'], ConvPsPot(Dict([2s-l => -1 for l = 0:2:2s]))..., [-2 2; 0 0; 0 0])

c2_rng = [Float64[x*(x+1)] for x=0:2]
sgsp = BuildSegSpaces(nm*2, sec_pt, qnd_pt, tms_lzlp_pt, tms_c2, c2_rng)
for (sa,sb,l) in ((0,0,0), (0,1,1), (0,0,2))
    spaces = [sgsp[sa+1], sgsp[sb+1]]
    sgop_hmt = BuildSegOperators(spaces, cpd_hmt)
    sgop_c2 = BuildSegOperators(spaces, cpd_c2)
    cpsp = BuildCompSpace(spaces, sec_tot, 2*l)
    h = Matrix(BuildCompOperator(cpsp, cpd_hmt, sgop_hmt); disp_std=false)
    c = Matrix(BuildCompOperator(cpsp, cpd_c2, sgop_c2); disp_std=false)
    println("BLOCK=", (sa,sb,l), " DIM=", size(h,1))
    println("H_ASYM=",norm(h-h')/max(1,norm(h)),
            " C2_ASYM=",norm(c-c')/max(1,norm(c)),
            " COMM_REL=",norm(h*c-c*h)/max(1,norm(h)*norm(c)))
    println("C2_EIG=",eigen(Symmetric(c)).values)
    vals, vecs = eigen(Symmetric(h))
    println("H_EIG=",vals)
    for j=1:min(6,length(vals))
        v=vecs[:,j]
        cv=c*v
        label=dot(v,cv)
        println("E=",vals[j]," C2=",label,
                " C2_RES=",norm(cv-label*v)/max(1,norm(cv)))
    end
end
