using LinearAlgebra, TOML
const ROOT=normpath(joinpath(@__DIR__,"../../alpha_0.2.0_forecast_fresh"))
pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"))
using FuzzySphereCore, SO5DQCP
# DQCP-only mirror of raw_prepare, avoiding the unrelated O5Vector/FuzzifiED dependency.
function raw_prepare(config,sector,seed)
    L=sector=="stress" ? 2 : sector=="descendant" ? 1 : 0
    vector=sector=="vector"
    s=SO5DQCP.build_sector(config.N;two_L=2L,q1=vector ? 1 : 0,q2=vector ? 1 : 0,tower=seed)
    U=SO5DQCP.compact_isometry(s;C=(vector ? -1 : 1)*(-1)^L,
        X1=vector ? nothing : 1,X2=vector ? nothing : 1,X=vector ? -1 : 1)
    family=SO5DQCP.affine_family(s;compact=true,isometry=U,parallel=true)
    C2=IsometryAction(SO5DQCP.so5_casimir(s;parallel=true),U)
    (;U,family,observables=(;C2))
end
BLAS.set_num_threads(2)
records=Dict[]
for N in (4,6)
    config=(model="dqcp",N=N)
    seed=SO5DQCP.Tower(N)
    SO5DQCP.prepare_highest_weights!(seed)
    for sector in ("scalar","stress","descendant","vector")
        elapsed=@elapsed begin
            p=raw_prepare(config,sector,seed)
            d=size(p.U,2)
            eye=Matrix{Float64}(I,d,d)
            H=apply(at(p.family,-0.9437),eye)
            C=apply(p.observables.C2,eye)
            f=eigen(Hermitian(C))
            labels=round.(Int,f.values.*1000000)
            groups=[findall(==(label),labels) for label in sort(unique(labels))]
            spectrum=Float64[]
            leakage=0.0
            for ids in groups
                W=f.vectors[:,ids]
                reduced=W'*H*W
                append!(spectrum,eigvals(Hermitian(reduced)))
                leakage=max(leakage,norm(H*W-W*reduced)/max(norm(H*W),1.0))
            end
            row=Dict("N"=>N,"sector"=>sector,"dimension"=>d,
                "casimirs"=>[f.values[first(ids)] for ids in groups],
                "block_dimensions"=>length.(groups),
                "singlet_dimension"=>count(x->abs(x)<1e-8,f.values),
                "commutator_relative"=>norm(H*C-C*H)/max(norm(H)*norm(C),1.0),
                "max_block_leakage_relative"=>leakage,
                "spectrum_max_abs_difference"=>maximum(abs.(sort(spectrum)-eigvals(Hermitian(H)))))
        end
        row["probe_seconds"]=elapsed
        push!(records,row)
        println(row); flush(stdout)
        open(joinpath(@__DIR__,"probe_results.toml"),"w") do io
            TOML.print(io,Dict("scope"=>"Small-N dense Casimir feasibility only; no production speedup claim", "records"=>records))
        end
    end
end
