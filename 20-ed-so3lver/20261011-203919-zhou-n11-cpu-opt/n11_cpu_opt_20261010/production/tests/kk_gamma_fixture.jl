# Fresh complete saved-source Gamma2 matrix fixture. No first-10 prefix or new-target gauge.
module GammaFixture
include(joinpath(@__DIR__,"../code/run_kk.jl"))
end
using .GammaFixture,LinearAlgebra,SHA,TOML
length(ARGS)==2||error("usage: kk_gamma_fixture.jl SOURCE_PROFILE NEW_OUTPUT")
const P=GammaFixture
profile,out=abspath.(ARGS);ispath(out)&&error("Refuse overwrite gamma fixture")
p=P.load_profile(profile);p["N"] in (4,6)||error("Fresh low-N fixture only")
mkpath(out);p=copy(p);p["output_root"]=joinpath(out,"runtime")
ctx=P.PairContext(p,0,0;profile_path=profile)
digest(A)=bytes2hex(sha256(reinterpret(UInt8,vec(A))))
try
    S=P.frozen_window(p,0,0,0;context=ctx);inputsha=digest(S.V)
    norm(S.V'*S.V-I)<=1e-6||error("Full original source orthogonality")
    sp=ctx.sp;ss=P.context_space(ctx,0)
    for rank in (0,2)
        T=rank==0 ? S : P.frozen_window(p,0,0,2;context=ctx)
        targetsha=digest(T.V);ts=P.context_space(ctx,rank);P.threads(p,:build)
        obs=P.AngModes(P.GetDensityObs(p["N"],2,Matrix{Int}(I,2,2);norm_r2=Float64(p["N"])))
        part=P.FilterL2(obs,rank);term=P.SingleSegCouple(2,1,part,2rank,[0,0,0])-P.SingleSegCouple(2,2,part,2rank,[0,0,0])
        sg=P.BuildSegOperators(sp,term;num_th=p["build_native"])
        op=P.BuildCompOperator(ss,ts,term,sg,2rank;num_th=p["build_native"],disp_std=false)
        M=zeros(length(T.E),length(S.E));image_norm2=zeros(length(S.E))
        for j in eachindex(S.E)
            P.threads(p,:action);image=*(op,S.V[:,j];num_th=p["action_threads"])
            P.threads(p,:projection);mul!(view(M,:,j),adjoint(T.V),image);image_norm2[j]=dot(image,image)
            sum(abs2,view(M,:,j))<=image_norm2[j]+1e-8*max(1,image_norm2[j])||error("Gamma captured norm")
        end
        digest(S.V)==inputsha&&digest(T.V)==targetsha||error("Gamma action mutated original vectors")
        rank==0&&norm(M-M')>1e-8&&error("Gamma0 Hermiticity")
        dir=joinpath(out,"gamma_r$(rank)_L0_L$(rank)");mkpath(dir)
        P.export_csv(joinpath(dir,"matrix.csv"),["row","column","real","imag"],((i,j,M[i,j],0.) for j in axes(M,2) for i in axes(M,1)))
        for (side,w) in (("source",S),("target",T))
            P.export_csv(joinpath(dir,side*"_states.csv"),["index","original_index","energy","C2","payload_sha"],((i,i,w.E[i],w.C2[i],w.sha) for i in eachindex(w.E)))
        end
        P.export_csv(joinpath(dir,"image_norms.csv"),["source_original_index","full_image_norm2","captured_norm2"],((j,image_norm2[j],sum(abs2,view(M,:,j))) for j in eachindex(S.E)))
        P.write_toml(joinpath(dir,"identity.toml"),Dict("N"=>p["N"],"g"=>p["g"],"radius_squared"=>p["N"],"rank"=>rank,"source_L"=>0,"target_L"=>rank,
            "source_eig_sha"=>S.sha,"target_eig_sha"=>T.sha,"source_original_indices"=>collect(eachindex(S.E)),"target_original_indices"=>collect(eachindex(T.E)),
            "source_run_sha"=>p["source_run_sha256"],"basis_sha"=>p["basis_sha256"],"package_sha"=>P.PACKAGE_SHA,"script_sha"=>P.hashfile(@__FILE__),
            "source_count"=>length(S.E),"target_count"=>length(T.E),"source_dim"=>S.dim,"target_dim"=>T.dim,"scope"=>"all original saved eigenvectors; exact original gauges; fresh physical Gamma2 actions",
            "matrix_sha"=>P.hashfile(joinpath(dir,"matrix.csv")),"source_states_sha"=>P.hashfile(joinpath(dir,"source_states.csv")),"target_states_sha"=>P.hashfile(joinpath(dir,"target_states.csv"))))
    end
    P.write_toml(joinpath(out,"acceptance.toml"),Dict("status"=>"fresh_full_original_gamma_fixture_pass","N"=>p["N"],"g"=>p["g"],"source_original_count"=>length(S.E),
        "code_sha"=>P.code_sha(),"test_sha"=>P.hashfile(@__FILE__),"source_profile_sha"=>P.hashfile(profile),
        "source_run_sha"=>p["source_run_sha256"],"basis_sha"=>p["basis_sha256"],"package_sha"=>P.PACKAGE_SHA,
        "script_sha"=>P.hashfile(@__FILE__)))
finally
    P.context_release!(ctx)
end
