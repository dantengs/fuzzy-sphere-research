# N8 cost gate for direct coupled candidates. Not a full-spectrum acceptance.
include(joinpath(@__DIR__,"proof.jl"))
function pilot(out,target)
    mkpath(out);start=time();N=8;allowed=[1,3,5,7]
    pairs=Dict(l=>pairmultiplet(N,l) for l in allowed)
    setup=@elapsed states=sort!(reduce(vcat,[fockstates(w) for w in occupations(N,2)]))
    index=Dict(s=>i for (i,s) in enumerate(states));B=zeros(length(states),target)
    rng=MersenneTwister(52021);rank=0;attempts=0;generation=0.;reduction=0.;maxraise=0.;maxc=0.
    println("N8 coordinate_rows=$(length(states)) pilot_rank=$target coupling=-0.8904 H_not_measured");flush(stdout)
    while rank<target && attempts<20target
        attempts+=1;l=rand(rng,allowed);A=pairs[l];path=[l];t=time()
        for k in 2:N
            choices=[(p,L) for p in allowed for L in abs(l-p):l+p if (k<N || L==2) && L<=2+(N-k)*(N-1)]
            isempty(choices) && break
            p,L=rand(rng,choices);A=couple(A,l,pairs[p],p,L);l=L;append!(path,[p,L])
        end
        length(path)==2N-1 && l==2 || continue
        x=zeros(length(states))
        for (s,v) in A[2]
            x[index[s]]+=v;cs,sgn=transform_C(s,N);x[index[cs]]+=sgn*v
        end
        generation+=time()-t;t=time();z=norm(x)
        if z>1e-10
            x/=z
            for _ in 1:2
                rank>0 && (x-=view(B,:,1:rank)*(view(B,:,1:rank)'*x))
            end
            z=norm(x)
            if z>1e-9
                rank+=1;B[:,rank]=x/z
                raised=Dict{Int,Float64}();cr=0.
                for (row,s) in enumerate(states)
                    value=B[row,rank];cs,sgn=transform_C(s,N);cr+=(B[index[cs],rank]-sgn*value)^2
                    for m in 0:N-2,f in 0:3
                        ns,sgn=fermions(s,((true,4(m+1)+f),(false,4m+f)));sgn==0 && continue
                        raised[ns]=get(raised,ns,0.)+sgn*sqrt((N-1-m)*(m+1))*value
                    end
                end
                maxraise=max(maxraise,sqrt(sum(abs2,values(raised))));maxc=max(maxc,sqrt(cr))
            end
        end
        reduction+=time()-t
        record=Dict("N"=>8,"coupling"=>-.8904,"scope"=>"candidate cost pilot, no H or full spectrum acceptance","rank"=>rank,"requested_pilot_rank"=>target,"attempts"=>attempts,"coordinate_rows"=>length(states),"coordinate_setup_seconds"=>setup,"generation_seconds"=>generation,"reduction_and_checks_seconds"=>reduction,"max_raising_residual"=>maxraise,"max_C_residual"=>maxc,"wall_seconds"=>time()-start,"maxrss_bytes"=>Int(Sys.maxrss()),"last_path"=>path)
        open(joinpath(out,"candidate_$(attempts).toml"),"w") do io;TOML.print(io,record);end
        println("attempt=$attempts rank=$rank generation=$generation reduction_checks=$reduction Lplus=$maxraise C=$maxc");flush(stdout)
        @assert maxraise<2e-8 && maxc<2e-8
    end
    @assert rank==target
    @assert norm(B'*B-I)<2e-8
    write(joinpath(out,"PILOT_COMPLETE"),"N8 candidate cost gate only; full spectrum and H not measured\n")
end
pilot(ARGS[1],parse(Int,get(ENV,"PILOT_RANK","32")))
