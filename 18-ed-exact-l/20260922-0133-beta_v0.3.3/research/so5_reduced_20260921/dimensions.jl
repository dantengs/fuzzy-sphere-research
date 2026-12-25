using TOML

# Exact exterior-power character: each (orbital,flavour) mode is occupied 0 or 1 times.
# Coordinates: 2M and Spin(5)=C2 weights +/-e1,+/-e2 (spinor fundamental).
function weights(N)
    lim=N*N; width=2N+1; ne=2N
    A=zeros(Int64,2lim+1,width,width,ne+1)
    A[lim+1,N+1,N+1,1]=1
    mode=0
    for magnetic in -(N-1):2:N-1, (x,y) in ((1,0),(0,1),(-1,0),(0,-1))
        mode+=1
        for n in min(mode,ne):-1:1
            Threads.@threads :static for qy in max(-N,-N-y):min(N,N-y)
                for qx in max(-N,-N-x):min(N,N-x)
                    # The n-1 layer is untouched until this complete n layer finishes.
                    for m in max(-lim,-lim-magnetic):min(lim,lim-magnetic)
                        v=A[m+lim+1,qx+N+1,qy+N+1,n]
                        iszero(v) && continue
                        A[m+magnetic+lim+1,qx+x+N+1,qy+y+N+1,n+1]+=v
                    end
                end
            end
        end
    end
    W=copy(A[:,:,:,ne+1])
    @assert sum(W)==binomial(big(4N),2N)
    W
end

const ROOTS=((1,-1),(0,2),(1,1),(2,0))
const DENOMINATOR=[(sum(ROOTS[i][1] for i in 1:4 if (mask>>(i-1))&1==1;init=0),
    sum(ROOTS[i][2] for i in 1:4 if (mask>>(i-1))&1==1;init=0),
    iseven(count_ones(mask)) ? 1 : -1) for mask in 0:15]
function weight(W,N,m,a,b)
    abs(m)<=N*N && abs(a)<=N && abs(b)<=N || return Int64(0)
    W[m+N*N+1,a+N+1,b+N+1]
end
orbital(W,N,L,a,b)=weight(W,N,2L,a,b)-weight(W,N,2L+2,a,b)
function multiplicity(W,N,L,a,b)
    sum(sign*orbital(W,N,L,a+x,b+y) for (x,y,sign) in DENOMINATOR)
end
irrepdim(a,b)=div((a-b+1)*(b+1)*(a+2)*(a+b+3),6)

function calculate(N,out)
    start=time(); W=weights(N); character_seconds=time()-start
    rows=Dict[]; total=big(0)
    for L in 0:div(N*N,2)
        reconstructed=Int64(0)
        for a in 0:N,b in 0:a
            m=multiplicity(W,N,L,a,b)
            @assert m>=0
            m==0 && continue
            d=irrepdim(a,b); reconstructed+=m*d
            push!(rows,Dict("N"=>N,"L"=>L,"highest_weight"=>[a,b],
                "C2"=>(a*(a+4)+b*(b+2))/4,"irrep_dimension"=>d,"multiplicity"=>m))
        end
        observed=sum(orbital(W,N,L,a,b) for a in -N:N,b in -N:N)
        @assert reconstructed==observed
        total+=(2L+1)*big(reconstructed)
    end
    @assert total==binomial(big(4N),2N)
    targets=Dict[]
    for L in 0:2,(label,a,b) in (("singlet",0,0),("vector",1,1),("adjoint",2,0),("symmetric_traceless",2,2))
        m=multiplicity(W,N,L,a,b)
        push!(targets,Dict("N"=>N,"L"=>L,"irrep"=>label,"multiplicity"=>m,
            "fixed_weight_exact_L_dimension"=>orbital(W,N,L,a,b),
            "12_real_vectors_GB"=>8.0*12m/1e9,"dense_real_block_GB"=>8.0*m*m/1e9))
    end
    record=Dict("N"=>N,"character_seconds"=>character_seconds,"total_seconds"=>time()-start,
        "fock_dimension"=>string(total),"status"=>"PASS_EXACT_CHARACTER_CLOSURE",
        "scope"=>"Exact SU(2)xSpin(5) multiplicities before additional particle-hole/discrete projection; no N10-12 Hamiltonian or speed claim",
        "targets"=>targets,"all_irreps"=>rows)
    open(joinpath(out,"dimensions_N$(N).toml"),"w") do io; TOML.print(io,record); end
    println("N=$N PASS closure=$total seconds=$(time()-start)"); flush(stdout)
    record
end
if abspath(PROGRAM_FILE)==@__FILE__
    out=ARGS[1]; mkpath(out)
    ns=length(ARGS)>1 ? parse.(Int,ARGS[2:end]) : collect(8:12)
    for N in ns; calculate(N,out); GC.gc(); end
    write(joinpath(out,"DIMENSIONS_COMPLETE"),"exact character and dimension closure passed\n")
end
