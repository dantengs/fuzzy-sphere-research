using TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock
const D=SO5HighestFock.D

function root_raw(v,N,terms)
    out=D.VectorF()
    for (s,x) in v,m in 0:N-1,(f,g,z) in terms
        t,sign=D.car(s,((true,4m+f),(false,4m+g)))
        sign==0 || (out[t]=get(out,t,0.0)+sign*z*x)
    end
    out
end

function main()
build=build_highest_target(6;max_seconds=120.0,max_rss_bytes=4*1024^3,
                           max_live_entries=8_000_000,max_stage_entries=400_000,
                           max_candidate_entries=120_000,max_candidates_per_layer=5_000,
                           retain_partial_layer=true)
@assert !build.complete && build.layers[end].layer==5
prerequisite_layers_verified=length(build.layers)>=5 &&
    all(z->z.status=="complete" && z.character_verified && z.ladder_verified,
        build.layers[1:4])
layer=build.partial_layer
expected_all=D.character_singlet_multiplicities(6,10)
allowed=[1,3,5]
reachable=SO5HighestFock.P.reachable_angular_momenta(6,2,allowed)
expected=Dict(J=>d for (J,d) in expected_all if J in reachable[5])
actual=Dict(J=>length(block) for (J,block) in layer if !isempty(block))
count_match=actual==expected

validation_start=time();deadline=validation_start+60.0
max_orthogonality=0.0;max_highest_raising=0.0;max_ladder=0.0
max_root1=0.0;max_root2=0.0
worst_root1=(J=0,index=0);worst_root2=(J=0,index=0)
worst_ladder=(J=0,index=0,M=0,kind="none")
checked_columns=0;physical_labels_ok=true;validation_reason=""
root1=((0,1,1.0),(3,2,-1.0));root2=((1,3,1.0),)
try
    for J in sort!(collect(keys(layer)))
        block=layer[J]
        for i in eachindex(block)
            SO5HighestFock.resource_check(deadline,4*1024^3,"during p5 certificate")
            v=block[i];checked_columns+=1
            max_orthogonality=max(max_orthogonality,abs(D.norm_sparse(v)-1))
            max_highest_raising=max(max_highest_raising,D.norm_sparse(D.raising(v,6)))
            root1_error=D.norm_sparse(root_raw(v,6,root1))
            root2_error=D.norm_sparse(root_raw(v,6,root2))
            if root1_error>max_root1
                max_root1=root1_error;worst_root1=(J=J,index=i)
            end
            if root2_error>max_root2
                max_root2=root2_error;worst_root2=(J=J,index=i)
            end
            for j in 1:i-1
                max_orthogonality=max(max_orthogonality,abs(D.dot_sparse(v,block[j])))
            end
            for s in keys(v)
                local_counts=[sum(Int((s>>(4m+f))&UInt64(1)) for m in 0:5)
                              for f in 0:3]
                if count_ones(s)!=10 ||
                   sum((2m-5)*count_ones((s>>(4m))&UInt64(15)) for m in 0:5)!=2J ||
                   local_counts[1]!=local_counts[3] ||
                   local_counts[2]!=local_counts[4]
                    physical_labels_ok=false;break
                end
            end
            min_M=SO5HighestFock.minimum_needed_M(J,5,6,allowed,reachable)
            stage,_=materialize_multiplet(v,6,J,deadline,4*1024^3,400_000;min_M)
            err,where=SO5HighestFock.stage_covariance_error(stage,J,6)
            if err>max_ladder
                max_ladder=err
                worst_ladder=(J=J,index=i,M=where.M,kind=where.kind)
            end
        end
    end
catch err
    if err isa SO5HighestFock.P.BudgetStop
        validation_reason=err.detail
    else
        rethrow()
    end
end
validation_seconds=time()-validation_start
span_certified=count_match && checked_columns==sum(values(actual)) &&
               prerequisite_layers_verified && isempty(validation_reason) &&
               physical_labels_ok &&
               max_orthogonality<2e-8 && max_highest_raising<2e-8 &&
               max_ladder<2e-8 && max_root1<2e-8 && max_root2<2e-8
report=Dict("build_complete"=>build.complete,"build_reason"=>build.reason,
            "build_wall_seconds"=>build.wall_seconds,
            "build_rss_high_water_bytes"=>Int(build.rss_bytes),
            "candidate_count_at_stop"=>build.layers[end].candidates,
            "accepted_count_at_stop"=>build.layers[end].accepted,
            "expected_ranks_by_L"=>Dict(string(k)=>v for (k,v) in expected),
            "accepted_ranks_by_L"=>Dict(string(k)=>v for (k,v) in actual),
            "per_L_character_match"=>count_match,
            "prerequisite_layers_verified"=>prerequisite_layers_verified,
            "checked_columns"=>checked_columns,
            "physical_labels_ok"=>physical_labels_ok,
            "maximum_highest_raising"=>max_highest_raising,
            "maximum_SO5_simple_root_1"=>max_root1,
            "maximum_SO5_simple_root_2"=>max_root2,
            "worst_SO5_simple_root_1"=>Dict(string(k)=>v for (k,v) in pairs(worst_root1)),
            "worst_SO5_simple_root_2"=>Dict(string(k)=>v for (k,v) in pairs(worst_root2)),
            "SO5_root_1_gate_ratio"=>2e-8/max_root1,
            "maximum_orthogonality_error"=>max_orthogonality,
            "maximum_ladder_error"=>max_ladder,
            "worst_ladder"=>Dict(string(k)=>v for (k,v) in pairs(worst_ladder)),
            "validation_reason"=>validation_reason,
            "validation_seconds"=>validation_seconds,
            "span_certified"=>span_certified,
            "scope"=>"p5 span check after a 120s budget stop: p1-p4 gates, exact per-L counts, q00, both SO5 simple roots, L+, orthogonality and ladder on all 477; p6 and final C+/H spectrum are not assessed")
open(joinpath(@__DIR__,"p5_certificate.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println((span_certified,validation_reason,actual,expected,max_orthogonality,
         max_highest_raising,max_root1,max_root2,max_ladder,validation_seconds))
span_certified || error("p5 SO5 singlet span certification failed; see p5_certificate.toml")
end
main()
