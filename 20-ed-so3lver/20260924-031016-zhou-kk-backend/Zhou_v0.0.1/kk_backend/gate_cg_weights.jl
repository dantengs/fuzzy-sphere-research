#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver

# SO3lver stores R=⟨L' M'|T_q|L M⟩/CG(L M,1 q|L' M').
# For a fixed source M=0, the norm summed over q has weight (2L'+1)/(2L+1).
for source_L in (0,1,2)
    for target_L in abs(source_L-1):source_L+1
        weight=0.0
        for q in -1:1
            abs(q)<=target_L || continue
            weight+=abs2(Float64(FuzzifiED.SO3lver.clebschgordan(
                source_L,0,1,q,target_L,q)))
        end
        expected=(2target_L+1)/(2source_L+1)
        isapprox(weight,expected;atol=1e-14,rtol=0) ||
            error("Wrong CG weight L=$source_L→$target_L: $weight versus $expected")
        println("PASS CG source_L=$source_L target_L=$target_L weight=$weight")
    end
end
