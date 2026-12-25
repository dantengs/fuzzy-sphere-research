# Export existing SMALL KK primitive matrices only. No Tcc source, eigenvectors,
# spectrum stages, operator actions, submissions, or source-cache writes.
using Serialization, SHA, TOML, LinearAlgebra, Test

function read_checked(path)
    payload=joinpath(path,"payload.jls")
    digest=strip(read(joinpath(path,"sha256.txt"),String))
    bytes2hex(sha256(read(payload))) == digest || error("payload SHA mismatch: $path")
    return open(deserialize,payload),digest
end
function matrix_record(io, A)
    B=Float64.(A)
    offset=position(io)
    write(io,vec(B))
    Dict("offset"=>offset,"shape"=>collect(size(B)),"order"=>"F","dtype"=>"little_endian_float64")
end
field_or(x,k,default)=hasproperty(x,k) ? getproperty(x,k) : default
function channel_header(ch,threshold)
    Dict{String,Any}("threshold"=>threshold,"C2"=>ch.C2,"source_ids"=>collect(ch.source_ids),
        "excluded_ids"=>collect(ch.excluded_ids),"missing_L"=>ch.missing_L,"status"=>ch.status,
        "globally_guarded_empty_target_L"=>field_or(ch,:globally_guarded_empty_target_L,Int[]),
        "CFT_primary_certified"=>field_or(ch,:CFT_primary_certified,false))
end
function synthetic_tests()
    count=0
    @testset "small primitive exporter synthetic fixtures" begin
        io=IOBuffer(); A=[1.0 3.0;2.0 4.0]; r=matrix_record(io,A)
        @test r["offset"]==0; count+=1
        @test r["shape"]==[2,2]; count+=1
        seekstart(io); @test read(io,4*sizeof(Float64))==reinterpret(UInt8,[1.0,2.0,3.0,4.0]); count+=1
        r2=matrix_record(io,zeros(0,0)); @test r2["shape"]==[0,0]; count+=1
        @test r2["offset"]==32; count+=1
        @test_throws InexactError matrix_record(IOBuffer(),fill(1+im,1,1)); count+=1
        empty_ch=(C2=2,source_ids=Int[],excluded_ids=[1],missing_L=[1],status="missing",K2=nothing,Q=nothing,energies=nothing)
        @test channel_header(empty_ch,.25)["CFT_primary_certified"]==false; count+=1
        @test channel_header(empty_ch,.25)["globally_guarded_empty_target_L"]==Int[]; count+=1
        mktempdir() do d
            p=(x=[1.,2.],); open(io->serialize(io,p),joinpath(d,"payload.jls"),"w")
            digest=bytes2hex(sha256(read(joinpath(d,"payload.jls")))); write(joinpath(d,"sha256.txt"),digest)
            q,s=read_checked(d); @test q==p && s==digest; count+=1
            write(joinpath(d,"sha256.txt"),"wrong"); @test_throws ErrorException read_checked(d); count+=1
        end
    end
    println("EXPORTER_SYNTHETIC_TESTS_PASSED ",count)
end
if ARGS==["--test"]
    synthetic_tests()
    exit()
end
length(ARGS)==2 || error("production root and NEW /tmp output directory required, or --test")
B,OUT=ARGS
startswith(OUT,"/tmp/") || error("remote output must be /tmp")
ispath(OUT) && error("refuse existing remote audit destination")
mkdir(OUT)
for N in 5:10
    run=joinpath(B,"results/supp_v027_20261016/N$N/kk")
    cal,calsha=read_checked(joinpath(run,"calibration.ckpt"))
    met=Dict{String,Any}("N"=>N,"run"=>run,"calibration_sha"=>calsha,
        "coefficients"=>cal.coefficients,"alpha"=>cal.alpha,"E0"=>cal.E0,
        "descendant_gap_error"=>cal.descendant_gap_error,"calibration_leakage"=>cal.leakage,
        "calibration_error"=>cal.calibration_error,"edges"=>Any[],"projections"=>Any[],
        "source_read_only"=>true,"new_generator_actions"=>false,"eigenvectors_loaded"=>false)
    bin=joinpath(OUT,"N$N.bin")
    open(bin,"w") do io
        for name in sort(readdir(joinpath(run,"edges")))
            endswith(name,".ckpt") || continue
            e,esha=read_checked(joinpath(run,"edges",name))
            ed=Dict{String,Any}("name"=>name,"sha256"=>esha,"a"=>e.a,"b"=>e.b,"li"=>e.li,"lf"=>e.lf,
                "source_E"=>e.source_E,"source_C2"=>e.source_C2,"target_E"=>e.target_E,"target_C2"=>e.target_C2,
                "source_dim"=>e.source_dim,"target_dim"=>e.target_dim,"energy_atol"=>e.energy_atol,
                "target_full"=>e.target_full,"target_frontier"=>e.target_frontier,"target_status"=>e.target_status,
                "source_sha"=>String(e.identity.source_sha),"target_sha"=>String(e.identity.target_sha),
                "generator_sha"=>e.identity.generator,"tcc_version"=>e.identity.tcc,
                "overlaps"=>[matrix_record(io,M) for M in e.overlaps],"image_gram"=>matrix_record(io,e.image_gram))
            push!(met["edges"],ed)
        end
        for name in sort(readdir(joinpath(run,"projections")))
            endswith(name,".ckpt") || continue
            p,psha=read_checked(joinpath(run,"projections",name))
            pd=Dict{String,Any}("name"=>name,"sha256"=>psha,"a"=>p.a,"b"=>p.b,"L"=>p.L,
                "source_E"=>p.source_E,"source_C2"=>p.source_C2,"source_sha"=>String(p.source_sha),"channels"=>Any[])
            for (threshold,channels) in p.threshold_channels, ch in channels
                cd=channel_header(ch,threshold)
                if ch.K2!==nothing
                    cd["K2"]=matrix_record(io,ch.K2)
                    cd["k2_values"]=ch.k2_values
                end
                if ch.Q!==nothing
                    cd["Q"]=matrix_record(io,ch.Q)
                    cd["energies"]=ch.energies
                    cd["sigmaE"]=ch.energy_mixing_residual
                end
                push!(pd["channels"],cd)
            end
            push!(met["projections"],pd)
        end
    end
    met["binary_sha256"]=bytes2hex(sha256(read(bin)))
    open(joinpath(OUT,"N$N.toml"),"w") do io
        TOML.print(io,met)
    end
    println("EXPORTED N=$N edges=$(length(met["edges"])) projections=$(length(met["projections"])) binary_bytes=$(filesize(bin))")
end
println("SMALL_PRIMITIVE_EXPORT_COMPLETE ",OUT)
