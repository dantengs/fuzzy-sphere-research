using SparseArrays, Serialization, Printf
a=deserialize(ARGS[1]); b=deserialize(ARGS[2])
@assert keys(a)==keys(b)
worst=0.0; worstkey=""
global exact=0
for k in sort(collect(keys(a)))
    A=a[k]; B=b[k]
    structural = (A.colptr==B.colptr) && (A.rowval==B.rowval)
    d = maximum(abs.(A.nzval .- B.nzval); init=0.0)
    if structural && d==0.0; global exact+=1; end
    rel = d / max(1e-30,maximum(abs.(A.nzval);init=0.0))
    if rel>worst; global worst=rel; global worstkey=k; end
    if d>0
        @printf("%s struct=%s maxabsdiff=%.3e rel=%.3e\n", k, structural, d, rel)
    end
end
@printf("exact_bitwise=%d/%d  worst_rel=%.3e (%s)\n", exact, length(a), worst, worstkey)

