# Actual low-N all-seven-direction comparison, including ordered unequal pair (0,1).
module Candidate
include(joinpath(@__DIR__,"../code/pair_runner.jl"))
end
module FrozenBaseline
include(joinpath(@__DIR__,"../../reference/production/code/run_kk.jl"))
end
using Test,LinearAlgebra,Serialization,SHA,TOML
const P=Candidate
2<=length(ARGS)<=3||error("usage: kk_sharing_correctness.jl EXISTING_LOWN_PROFILE NEW_TEST_OUTPUT [0:0,0:1]")
inputprofile,out=abspath.(ARGS[1:2]);ispath(out)&&error("Refusing overwrite sharing test")
requested_pairs=[Tuple(parse.(Int,split(x,':'))) for x in split(length(ARGS)==3 ? ARGS[3] : "0:0,0:1",',')]
all(length(pair)==2&&0<=pair[1]<=pair[2]<=2 for pair in requested_pairs)&&length(unique(requested_pairs))==length(requested_pairs)||error("Invalid explicit ordered pair list")
isempty(requested_pairs)&&error("No requested pairs")
p=P.load_profile(inputprofile);p["N"] in (4,6)||error("Small actual physics tests only")
oldtargets=p["output_root"];p=copy(p);p["output_root"]=joinpath(out,"candidate");mkpath(out)
p["projection_blas"]=get(p,"projection_blas",min(8,Threads.nthreads()));p["orthog_blas"]=get(p,"orthog_blas",2)
profile=joinpath(out,"profile.toml");P.write_toml(profile,p)
digest(A)=bytes2hex(sha256(reinterpret(UInt8,vec(A))))
function sgdigest(sg)
    h=SHA.SHA2_256_CTX()
    for k in eachindex(sg)
        SHA.update!(h,codeunits(string(k)));isassigned(sg,k)||error("Undefined SG")
        op=sg[k];SHA.update!(h,reinterpret(UInt8,op.colptr));SHA.update!(h,reinterpret(UInt8,op.rowid))
        for (e,grid) in enumerate(op.elmat)
            SHA.update!(h,codeunits(string(e,size(grid))))
            for j in eachindex(grid)
                SHA.update!(h,codeunits(string(j,isassigned(grid,j))))
                if isassigned(grid,j)
                    A=grid[j];SHA.update!(h,codeunits(string(size(A))));SHA.update!(h,reinterpret(UInt8,vec(A)))
                end
            end
        end
    end
    bytes2hex(SHA.digest!(h))
end
function baseline_arrays(p,ctx,li,lf,S,T)
    # Frozen 3264 algorithm: rebuild both SGs separately for every direction.
    P.threads(p,:build);c=FrozenBaseline.generator_candidates(p["N"]);terms=[c.density_squared,c.symplectic_pair_squared]
    ss=P.context_space(ctx,li);ts=P.context_space(ctx,lf)
    ops=[P.BuildCompOperator(ss,ts,t,P.BuildSegOperators(ctx.sp,t;num_th=p["build_native"]),2;disp_std=false,num_th=p["build_native"]) for t in terms]
    M=[zeros(length(T.E),length(S.E)) for _ in 1:2];G=zeros(2,2,length(S.E));Y=[zeros(T.dim,length(S.E)) for _ in 1:2];P.threads(p,:action)
    for j in eachindex(S.E)
        images=[op*S.V[:,j] for op in ops]
        for x in 1:2
            Y[x][:,j]=images[x]
            M[x][:,j]=T.V'*images[x]
            for y in 1:2;G[x,y,j]=dot(images[x],images[y]);end
        end
    end
    (;overlaps=M,image_gram=G,images=Y)
end
reports=Any[];coeff=Ref{Any}(nothing)
for (a,b) in requested_pairs
    all(isdir(joinpath(p["source_root"],"blocks",P.key(a,b,L),"eig.ckpt")) for L in 0:2)||error("Required real unequal-pair source fixture missing; cannot claim this gate")
    ctx=P.PairContext(p,a,b;profile_path=profile)
    try
        targetsroot=all(isdir(joinpath(oldtargets,"targets",P.key(a,b,L)*".ckpt")) for L in 0:3) ? oldtargets : p["output_root"]
        if targetsroot==p["output_root"]
            P.extend_pair(profile,a,b;context=ctx)
            P.context_drop_operators!(ctx)
        end
        if coeff[]===nothing
            if isdir(joinpath(oldtargets,"kk/calibration.ckpt"))
                coeff[]=P.checked_checkpoint_cached(joinpath(oldtargets,"kk/calibration.ckpt")).coefficients
            else
                P.extend_pair(profile,0,0;context=ctx);P.context_drop_operators!(ctx)
                coeff[]=P.calibration(p,profile;context=ctx).coefficients
            end
        end
        shared=P.shared_kk_segments(ctx);before=sgdigest.(shared.sg);holdops=Any[]
        candidate_edges=Dict{Int,Vector{Any}}();baseline_edges=Dict{Int,Vector{Any}}();maxM=0.;maxG=0.;maxY=0.;comparisons=0
        for li in 0:2
            S=P.frozen_window(p,a,b,li;context=ctx);source_before=digest(S.V)
            candidate_edges[li]=Any[];baseline_edges[li]=Any[]
            for lf in (li==0 ? [1] : [li-1,li,li+1])
                path=joinpath(targetsroot,"targets",P.key(a,b,lf)*".ckpt");T=P.checked_checkpoint_cached(path)
                T.source_run_sha==p["source_run_sha256"]&&T.basis_sha==p["basis_sha256"]||error("Target physical source differs")
                maximum(T.d.rh)<=1e-6&&maximum(T.d.rc)<=1e-6||error("Target H/C2 diagnostics")
                target_before=digest(T.V)
                reference=baseline_arrays(p,ctx,li,lf,S,T)
                ops=P.kk_operators(ctx,li,lf);append!(holdops,ops)
                actual=P.kk_overlaps(p,ops,S.V,T.V;label="test_$(a)_$(b)_$(li)_$(lf)",capture_images=true)
                @test all(ops[i].sgop===shared.sg[i] for i in 1:2)
                @test shared===P.shared_kk_segments(ctx)
                @test digest(S.V)==source_before&&digest(T.V)==target_before
                @test sgdigest.(shared.sg)==before
                for i in 1:2
                    yerr=norm(actual.images[i]-reference.images[i]);maxY=max(maxY,yerr)
                    @test yerr<=1e-10*max(1,norm(reference.images[i]))
                    err=maximum(abs.(actual.overlaps[i]-reference.overlaps[i]);init=0.);maxM=max(maxM,err)
                    @test err<=1e-9*max(1,maximum(abs.(reference.overlaps[i]);init=0.))
                end
                err=maximum(abs.(actual.image_gram-reference.image_gram);init=0.);maxG=max(maxG,err)
                @test err<=1e-10*max(1,maximum(abs.(reference.image_gram);init=0.))
                common=(lf=lf,target_C2=T.d.C2,target_E=T.E,target_frontier=length(T.E)==T.dim ? Inf : maximum(T.E),energy_atol=max(1e-8,10(S.max_h+maximum(T.d.rh))))
                push!(candidate_edges[li],merge(common,actual));push!(baseline_edges[li],merge(common,reference));comparisons+=1
                input=copy(S.V[:,1]);held=*(ops[1],input;num_th=p["action_threads"]);heldsha=digest(held)
                another=*(ops[1],S.V[:,end];num_th=p["action_threads"])
                @test held!==another&&digest(held)==heldsha&&input==S.V[:,1]
            end
            for threshold in (.05,.1,.25,.5)
                P.threads(p,:orthog)
                candidate=P.classify_edges(candidate_edges[li],S,li,coeff[];threshold)
                reference=FrozenBaseline.classify_edges(baseline_edges[li],S,li,coeff[];threshold)
                @test length(candidate)==length(reference)
                for (c,r) in zip(candidate,reference)
                    @test c.C2==r.C2&&c.source_ids==r.source_ids&&c.excluded_ids==r.excluded_ids&&c.status==r.status
                    @test c.K2!==nothing&&isempty(c.excluded_ids)&&isempty(c.missing_L)
                    @test size(c.Q)==size(r.Q)
                    @test length(c.energies)==length(c.energy_mixing_residual)==size(c.Q,2)
                    @test length(r.energies)==length(r.energy_mixing_residual)==size(r.Q,2)
                    # Empty low-K channels are valid. The frozen producer's empty
                    # residual comprehension has eltype Any, so materialize the
                    # same numeric arrays before taking norms (including 0×0 Q).
                    ck,rk=Matrix{Float64}(c.K2),Matrix{Float64}(r.K2)
                    cq,rq=Matrix{Float64}(c.Q),Matrix{Float64}(r.Q)
                    ce,re=Vector{Float64}(c.energies),Vector{Float64}(r.energies)
                    ch,rh=Vector{Float64}(c.energy_mixing_residual),Vector{Float64}(r.energy_mixing_residual)
                    @test norm(ck-rk)<=1e-7*max(1,norm(rk))
                    @test norm(cq*cq'-rq*rq')<=1e-7
                    @test norm(ce-re)<=1e-7
                    @test norm(ch-rh)<=1e-7
                end
            end
        end
        @test length(holdops)==14&&all(holdops[i]!==holdops[j] for i in 1:14 for j in i+1:14)
        @test sgdigest.(shared.sg)==before
        push!(reports,Dict("pair"=>[a,b],"angular_edges"=>comparisons,"shared_SG_builds"=>2,"baseline_SG_builds"=>14,"max_overlap_error"=>maxM,"max_Gram_error"=>maxG,"max_full_image_difference_norm"=>maxY,"SG_readonly"=>true,"all_original_sources_used"=>true,"all_four_threshold_projectors_match"=>true))
    finally
        P.context_release!(ctx)
    end
end
P.write_toml(joinpath(out,"acceptance.toml"),Dict("status"=>"actual_lowN_ordered_pair_SG_sharing_pass","N"=>p["N"],"g"=>p["g"],"requested_pairs"=>[collect(x) for x in requested_pairs],"pairs"=>reports,
    "code_sha"=>P.code_sha(),"test_sha"=>P.hashfile(@__FILE__),"baseline_code_sha"=>FrozenBaseline.code_sha(),
    "source_profile_sha"=>P.hashfile(inputprofile),"execution_profile_sha"=>P.hashfile(profile),
    "source_run_sha"=>p["source_run_sha256"],"basis_sha"=>p["basis_sha256"],"package_sha"=>P.PACKAGE_SHA,
    "script_sha"=>P.hashfile(@__FILE__),"candidate_code_sha"=>P.code_sha(),"frozen_reference_run_kk_sha"=>P.hashfile(joinpath(@__DIR__,"../../reference/production/code/run_kk.jl"))))
