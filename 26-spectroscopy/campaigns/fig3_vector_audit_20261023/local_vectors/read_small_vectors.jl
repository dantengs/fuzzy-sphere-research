# Read-only bounded validation; no eigensolve, package changes, or checkpoint writes.
using Serialization, SHA, TOML
out=Dict{String,Any}()
for n in (6,8)
    root=joinpath(raw"E:\CodeXFiles\fuzzy sphere计算优化\dqcp_dmrg\v0.0.1\results", "N$(n)_tcc_ed")
    path=joinpath(root,"native","blocks","s0_s0_L0","eig.ckpt","payload.jls")
    filesize(path)<2_000_000 || error("bounded read exceeded")
    meta=TOML.parsefile(joinpath(root,"physical_parity.toml"))
    x=deserialize(path)
    V=getproperty(x,:vectors)
    a=Dict{String,Any}("path"=>path,"fields"=>collect(string.(propertynames(x))),"rows"=>size(V,1),"columns"=>size(V,2),"basis_sha_in_eig"=>string(x.basis_sha),"g"=>x.g)
    for (target,column) in (("vacuum",1),("V",2))
        v=V[:,column];h=bytes2hex(sha256(reinterpret(UInt8,v)))
        expected=meta["targets"][target]["column_sha256"]
        a[target]=Dict("column"=>column,"norm"=>sqrt(sum(abs2,v)),"sha256"=>h,"matches_prior_identity_and_parity_column"=>h==expected)
        h==expected || error("column SHA mismatch N=$n target=$target")
    end
    a["ground_phi_dot"]=sum(V[:,1].*V[:,2])
    out["N$n"]=a
end
TOML.print(stdout,out)
open(joinpath(@__DIR__,"small_vectors_load_validation.toml"),"w") do io
    TOML.print(io,out)
end

# Independent Fock-basis aliases: retain their actual g and basis, do not mix
# their coefficients with a TCC CompSpace vector. All fields are Base arrays.
aliases=Dict{String,Any}()
t4=raw"E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\Tcc_t4_operator\Tcc_v0.0.1\review\t4_operator_20261015\local_results"
for n in (5,6,7)
    root=joinpath(t4,"N$n");path=joinpath(root,"states.jls")
    filesize(path)<20_000_000 || error("bounded alias read exceeded")
    x=deserialize(path);V=x.V;confs=x.confs
    report=TOML.parsefile(joinpath(root,"stage1_report.toml"));audit=TOML.parsefile(joinpath(root,"stage1_audit.toml"))
    bytes2hex(sha256(read(joinpath(root,"stage1_report.toml"))))==audit["report_sha256"] || error("prior report changed")
    iv=findfirst(==("vacuum"),x.names);ip=findfirst(==("phi"),x.names)
    @assert iv!==nothing && ip!==nothing && length(confs)==size(V,1)
    lookup=Dict(c=>i for (i,c) in enumerate(confs));full=(1<<(4n))-1
    PV=zeros(size(V,1),2);pair=[iv,ip];partner=[3,4,1,2]
    for (j,conf) in enumerate(confs)
        c=full;sg=1
        for p in (4n):-1:1
            iszero(conf&(1<<(p-1))) && continue
            m=div(p-1,4)+1;f=mod1(p,4);q=4*(n-m)+partner[f]
            sg*=(-1)^(n-m)*(f<=2 ? 1 : -1)*(-1)^count_ones(c&((1<<(q-1))-1))
            c &= ~(1<<(q-1))
        end
        for (k,col) in enumerate(pair);PV[lookup[c],k]=sg*V[j,col];end
    end
    a=Dict{String,Any}("path"=>path,"g"=>x.g,"N"=>n,"rows"=>size(V,1),"columns"=>size(V,2),"names"=>collect(x.names),"basis"=>"embedded ordered occupation bitstrings confs; not TCC CompSpace", "confs_sha256"=>bytes2hex(sha256(reinterpret(UInt8,confs))),"prior_report_hash_matches"=>true)
    vals=Float64[]
    for (k,col) in enumerate(pair)
        v=V[:,col];p=sum(v.*PV[:,k]);push!(vals,p)
        resid=sqrt(sum(abs2,PV[:,k]-p*v));@assert resid<1e-7
        a[k==1 ? "vacuum" : "phi"]=Dict("column"=>col,"norm"=>sqrt(sum(abs2,v)),"energy"=>x.energies[col],"sha256"=>bytes2hex(sha256(reinterpret(UInt8,v))),"PH_raw"=>p,"PH_residual"=>resid)
    end
    @assert vals[1]*vals[2]<-0.999999
    aliases["N$n"]=a
end
open(joinpath(@__DIR__,"fock_aliases_load_validation.toml"),"w") do io;TOML.print(io,aliases);end
println("Fock aliases N5/N6/N7 loaded; ordered bases, vacuum/phi columns and PH purity rechecked.")
