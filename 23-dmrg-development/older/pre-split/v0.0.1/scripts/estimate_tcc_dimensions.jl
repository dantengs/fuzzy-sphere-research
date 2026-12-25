#!/usr/bin/env julia
# Pure combinatorial state counting; no basis matrices or eigensolves.
using TOML, Dates, SHA
const ROOT = normpath(joinpath(@__DIR__, ".."))

function count_dimensions(N)
    weights=Dict((0,0,0)=>1)
    for m in 0:N-1, flavor_weight in (-1,1)
        m2=2m-(N-1)
        next=copy(weights)
        for ((ne,z,q),d) in weights
            key=(ne+1,z+m2,q+flavor_weight)
            next[key]=get(next,key,0)+d
        end
        weights=next
    end
    sum(values(weights))==2^(2N)||error("Fock count failed")
    mult=Dict{Tuple{Int,Int,Int},Int}()
    for ne in 0:2:2N, s in 0:N, l in 0:N*N
        d=get(weights,(ne,2l,2s),0)-get(weights,(ne,2l+2,2s),0)-
          get(weights,(ne,2l,2s+2),0)+get(weights,(ne,2l+2,2s+2),0)
        d>=0||error("Negative joint SU2 multiplicity")
        d>0&&(mult[(ne,s,l)]=d)
    end
    for ne in 0:2:2N
        sum(v*(2l+1)*(2s+1) for ((n,s,l),v) in mult if n==ne)==binomial(2N,ne)||
            error("Joint irrep decomposition failed at N=$N ne=$ne")
    end
    blocks=Dict{String,Any}()
    for (a,b,L) in ((0,0,0),(0,0,2),(0,1,1))
        D=0
        for ((na,sa,la),da) in mult, ((nb,sb,lb),db) in mult
            sa==a&&sb==b&&na+nb==2N&&abs(la-lb)<=L<=la+lb || continue
            D+=da*db
        end
        row=Dict{String,Any}("dimension"=>D,"one_expanded_vector_bytes"=>8D)
        if a==b
            trace=(-1)^L*sum(v for ((ne,s,l),v) in mult if ne==N&&s==a&&2l>=L)
            iseven(D+trace)||error("Exchange parity dimension failed")
            row["exchange_plus_dimension"]=(D+trace)÷2
            row["exchange_minus_dimension"]=(D-trace)÷2
        end
        blocks["s$(a)_s$(b)_L$L"]=row
    end
    native=joinpath(ROOT,"results","N$(N)_tcc_ed","results.toml")
    if isfile(native)
        actual=TOML.parsefile(native)
        for (key,row) in blocks
            row["matches_completed_native_run"]=row["dimension"]==actual["blocks"][key]["dimension"]
            row["matches_completed_native_run"]||error("Dimension mismatch with native result")
        end
    end
    rows=[Dict("Ne"=>ne,"spin"=>s,"L"=>l,"multiplicity"=>v)
          for ((ne,s,l),v) in sort!(collect(mult);by=first)]
    (; blocks, multiplicities=rows, full_fock_states=2^(2N))
end

output=isempty(ARGS) ? joinpath(ROOT,"results","N8_tcc_ed","dimension_estimate.toml") : ARGS[1]
cases=Dict("N$n"=>Dict("blocks"=>r.blocks,"joint_irrep_multiplicities"=>r.multiplicities,
                      "segment_full_fock_states"=>r.full_fock_states)
           for n in (4,6,8) for r in (count_dimensions(n),))
report=Dict{String,Any}("created_utc"=>string(Dates.now(Dates.UTC)),"cases"=>cases,
    "method"=>"Exact integer Fock-weight dynamic program and SU2_L x SU2_flavor double difference",
    "multiplicity_formula"=>"d(Ne,L,s)=w(Ne,2L,2s)-w(Ne,2L+2,2s)-w(Ne,2L,2s+2)+w(Ne,2L+2,2s+2)",
    "composite_dimension_formula"=>"Sum d(NeA,LA,sA)*d(NeB,LB,sB) with NeA+NeB=2N and abs(LA-LB)<=L<=LA+LB",
    "checks"=>"Total Fock weights=2^(2N); full irrep dimension sum=binomial(2N,Ne) for each even Ne; completed native dimensions checked when available",
    "not_a_process_memory_bound"=>true,
    "memory_scope"=>"Vector payload estimates exclude segment operators, basis construction, Krylov work arrays beyond a nominal 24-vector basis, Julia runtime/JIT, allocator, and native-library storage",
    "N8_nominal_24_vector_largest_Krylov_payload_bytes"=>8*12762*24,
    "N8_nominal_60_expanded_retained_vectors_payload_bytes"=>8*(3298*24+14700*24+12762*12),
    "script_sha256"=>bytes2hex(sha256(read(@__FILE__))))
mkpath(dirname(abspath(output)))
open(output,"w") do io;TOML.print(io,report;sorted=true);end
println("DIMENSION_ESTIMATE_WRITTEN $output")
