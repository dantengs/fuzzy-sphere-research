using LinearAlgebra, Serialization, TOML, SHA
BLAS.set_num_threads(4)
out=@__DIR__
source=joinpath(out,"operators.jls")
op=deserialize(source)
A=Matrix(op.hd); B=Matrix(op.hp)
@assert size(A)==size(B)==(991,991)
function components(mats,tol)
    n=size(first(mats),1); seen=falses(n); sizes=Int[]
    scales=map(m->maximum(abs,m),mats)
    for seed in 1:n
        seen[seed] && continue
        seen[seed]=true; stack=[seed]; count=0
        while !isempty(stack)
            i=pop!(stack); count+=1
            for j in 1:n
                if !seen[j] && any(abs(m[i,j])>tol*s for (m,s) in zip(mats,scales))
                    seen[j]=true; push!(stack,j)
                end
            end
        end
        push!(sizes,count)
    end
    sort(sizes;rev=true)
end
elapsed=@elapsed begin
    g=-0.8904
    H=A+g*B
    e=eigen(Symmetric(H))
    reference=TOML.parsefile(joinpath(out,"..","so5_standalone_20260921","cluster_N8","new","standalone_N8.toml"))["energies"]
    transformed=e.vectors'*A*e.vectors
    rows=[Dict("relative_threshold"=>t,"original_basis_blocks"=>components((A,B),t),
        "H_eigenbasis_density_blocks"=>components((transformed,),t)) for t in (1e-12,1e-10,1e-8,1e-6)]
    result=Dict("N"=>8,"L"=>2,"SO5"=>"singlet","C"=>1,"dimension"=>991,
      "source_sha256"=>bytes2hex(sha256(read(source))),
      "source_remote"=>"ResearchCluster:/nfs/work/researcher/alpha_0.1.0_memory/so5_standalone_20260921_a398d23/results/N8/new/operators.jls",
      "density_symmetry_relative"=>norm(A-A')/norm(A),"pair_symmetry_relative"=>norm(B-B')/norm(B),
      "commutator_frobenius"=>norm(A*B-B*A),
      "commutator_relative"=>norm(A*B-B*A)/(norm(A)*norm(B)),
      "minimum_H_eigenvalue_gap"=>minimum(diff(e.values)),
      "H_eigen_residual"=>norm(H*e.vectors-e.vectors*Diagonal(e.values)),
      "reference_spectrum_max_difference"=>maximum(abs.(e.values-reference)),
      "operator_payload_bytes"=>sizeof(A)+sizeof(B),"threshold_tests"=>rows,
      "scope"=>"Cached N8 991-state operators; numerical common-block diagnostic, not fresh direct basis construction or resolution of 991/987 baseline discrepancy")
end
result["analysis_seconds"]=elapsed
open(joinpath(out,"results.toml"),"w") do io
    TOML.print(io,result)
end
println("N8 mixing analysis complete: ",result)
