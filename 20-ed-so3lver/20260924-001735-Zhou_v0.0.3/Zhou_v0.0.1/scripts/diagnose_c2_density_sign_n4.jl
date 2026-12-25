# One-coefficient diagnostic applied to the exact original model construction.
include(joinpath(@__DIR__, "diagnose_original_so5_n4.jl"))

# Original cross-density coefficient is -1/2. Add +1 to make it +1/2.
correction = CoupleDecomps([den, den],
    ConvPsPot(Dict([2s-l => 1.0 for l=0:2s]))...,
    [0 0; 0 0; 0 0])
cpd_corrected = cpd_c2 + correction
for (sa,sb,l) in ((0,0,0), (0,1,1), (0,0,2))
    spaces = [sgsp[sa+1], sgsp[sb+1]]
    cpsp = BuildCompSpace(spaces, sec_tot, 2*l)
    h = Matrix(BuildCompOperator(cpsp, cpd_hmt,
        BuildSegOperators(spaces, cpd_hmt)); disp_std=false)
    c = Matrix(BuildCompOperator(cpsp, cpd_corrected,
        BuildSegOperators(spaces, cpd_corrected)); disp_std=false)
    println("CORRECTED_BLOCK=",(sa,sb,l)," DIM=",size(h,1))
    println("CORRECTED_C2_ASYM=",norm(c-c')/max(1,norm(c)),
            " COMM_REL=",norm(h*c-c*h)/max(1,norm(h)*norm(c)))
    println("CORRECTED_C2_EIG=",eigen(Symmetric(c)).values)
    vals, vecs = eigen(Symmetric(h))
    for j=1:min(6,length(vals))
        v=vecs[:,j]; cv=c*v; label=dot(v,cv)
        println("CORRECTED_E=",vals[j]," C2=",label,
                " C2_RES=",norm(cv-label*v)/max(1,norm(cv)))
    end
end
