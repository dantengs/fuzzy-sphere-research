# Included after basis.jl. Uses only compact pair creation RMEs, including
# the hole-dual layers above half filling. This is deliberately not claimed
# to solve the large-N basis problem: those upper layers must be constructed.
function full_shell_phase(ctx)
    N=ctx.N;v=Dict(0=>[1.0]);M=0;p=0
    for m=0:N-1, repetition=1:2
        p+=1;mu=2m-N+1;Mnew=M+mu;layer=ctx.layers[p+1]
        out=Dict(L=>zeros(d) for (L,d) in layer.dims if abs(Mnew)<=L)
        for (J,x) in v,(L,y) in out,ell in ctx.allowed
            abs(mu)<=ell || continue
            D=get(layer.D,(L,J,ell),nothing);D===nothing && continue
            s=ctx.S[(ell,mu)][m+1,m+1]
            y .+= (s*JointDirect.cg0(J,M,ell,mu,L,Mnew)).*(D*x)
        end
        v=out;M=Mnew
    end
    length(v)==1 && haskey(v,0) && length(v[0])==1 || error("full shell not unique")
    phase=(-1)^N*only(v[0]);abs(abs(phase)-1)<2e-8 || error("invalid full-shell phase $phase")
    phase
end

function charge_conjugations(ctx)
    N=ctx.N;last(ctx.layers).p==2N || error("charge conjugation needs all hole-dual layers through full filling")
    Cs=[Dict(0=>reshape([full_shell_phase(ctx)],1,1))]
    for p=1:N
        current=ctx.layers[p+1];upper=ctx.layers[2N-p+2]
        out=Dict{Int,Matrix{Float64}}()
        for (L,channels) in current.channels
            d=ctx.layers[2N-p+1].dims[L];A=zeros(d,length(channels))
            for (col,(J,alpha,ell)) in enumerate(channels)
                D=get(upper.D,(J,L,ell),nothing);D===nothing && continue
                scalar=0.0
                for mu=-ell:ell
                    m=L-mu;abs(m)<=J || continue
                    scalar+=JointDirect.cg0(J,m,ell,mu,L,L)*(-1)^(N+mu)*JointDirect.cg0(L,L,ell,-mu,J,m)
                end
                @views A[:,col]=scalar.*(D'*Cs[p][J][:,alpha])
            end
            out[L]=A*current.W[L]
        end
        push!(Cs,out)
    end
    Cs
end
