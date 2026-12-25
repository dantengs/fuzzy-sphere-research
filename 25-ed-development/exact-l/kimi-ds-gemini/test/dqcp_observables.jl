using SO5DQCP, LinearAlgebra, Test
const DO=SO5DQCP

# Independent, deliberately small Fock oracle. Production operators never call this.
function dqcp_oracle_isometry(s;M=s.two_L)
    t=s.transition_sector.tower
    rows=Dict{Int,Vector{Float64}}()
    for c in s.channels
        ns=(c.n1,c.n3,c.n2,c.n4); js=(c.two_J1,c.two_J3,c.two_J2,c.two_J4)
        for m1 in -js[1]:2:js[1],m3 in -js[2]:2:js[2],m2 in -js[3]:2:js[3]
            m4=M-m1-m3-m2; abs(m4)<=js[4] && iseven(js[4]-m4) || continue
            ms=(m1,m3,m2,m4)
            coef=DO.cg(js[1],m1,js[2],m3,c.two_J13,m1+m3)*DO.cg(js[3],m2,js[4],m4,c.two_J24,m2+m4)*DO.cg(c.two_J13,m1+m3,c.two_J24,m2+m4,s.two_L,M)
            abs(coef)>1e-14 || continue
            states=ntuple(a->DO.blocks(t,ns[a])[ms[a]],4)
            us=ntuple(a->DO.leaf_states(t,ns[a],js[a],ms[a]),4)
            for inds in Iterators.product((eachindex(v) for v in states)...)
                st,sgn=DO.leaf_product_global(s.N,(states[a][inds[a]] for a in 1:4)...)
                row=get!(() -> zeros(s.dim),rows,st)
                # channel vector index is m4-fastest, then m2,m3,m1.
                row[c.offset+1:c.offset+DO.channel_size(c)] .+= coef*sgn*kron((us[a][inds[a],:] for a in 1:4)...)
            end
        end
    end
    states=sort(collect(keys(rows)))
    states,reduce(vcat,(permutedims(rows[s]) for s in states))
end

function dqcp_oracle_bilinear(si,so,F,k,Mi=si.two_L,Mo=so.two_L)
    sti,Ui=dqcp_oracle_isometry(si;M=Mi); sto,Uo=dqcp_oracle_isometry(so;M=Mo)
    index=Dict(v=>i for (i,v) in enumerate(sto)); B=zeros(ComplexF64,length(sto),length(sti))
    for (coef,ops) in DO.t_terms(si.N,k,Mo-Mi),f in 1:4,g in 1:4
        iszero(F[f,g]) && continue
        a=4ops[1][2]+f-1; b=4ops[2][2]+g-1
        for (col,state) in enumerate(sti)
            output,sgn=DO.apply_ops(state,[(true,a),(false,b)])
            row=get(index,output,0)
            sgn==0 || row==0 || (B[row,col]+=coef*F[f,g]*sgn)
        end
    end
    Uo'*B*Ui
end

function dqcp_observable_tests()
    @testset "native complex charged SO5 tensors" begin
        for N in (2,3),Li in (0,2)
            si=DO.build_sector(N;two_L=Li)
            sti,Ui=dqcp_oracle_isometry(si)
            @test norm(Ui'*Ui-I)<1e-11
            for k in (0,2), Lo in (0,2), (q1,q2,F) in ((0,0,DO.SO5_GAMMAS[2]),(1,1,DO.GAMMA_PLUS),(2,0,ComplexF64[0 0 im 0;0 0 0 0;0 0 0 0;0 0 0 0]))
                DO.triangle(Li,k,Lo) || continue
                so=DO.observable_sector(si;two_L=Lo,q1,q2); so.dim==0 && continue
                A=DO.bilinear_tensor(si,so,F;two_rank=k)
                expected=dqcp_oracle_bilinear(si,so,F,k)
                actual=hcat((A*Matrix{Float64}(I,si.dim,si.dim)[:,a] for a in 1:si.dim)...)
                @test norm(actual-expected)<2e-10
            end
            C=DO.so5_casimir(si); H=DO.hamiltonian(si,-0.8)
            dense=hcat((C*Matrix{Float64}(I,si.dim,si.dim)[:,a] for a in 1:si.dim)...)
            hd=hcat((H*Matrix{Float64}(I,si.dim,si.dim)[:,a] for a in 1:si.dim)...)
            @test norm(dense-dense')<2e-10
            @test minimum(eigvals(Hermitian(dense))) > -1e-10
            @test norm(dense*hd-hd*dense)<2e-9
            @test all(v->minimum(abs(v-x) for x in (0,2,3,5,6,8,9,10,12,14,15,18))<1e-8,eigvals(Hermitian(dense)))
        end
    end
end

dqcp_observable_tests()

@testset "W10 target-tiled Casimir Gram contracts" begin
    source = DO.build_sector(2; two_L=0, q1=0, q2=0)
    group = first(source.groups)
    rhs_count = 17 # Crosses the 16-column RHS batch boundary.
    rhs_batch_size = DO.SO5_CASIMIR_RHS_BATCH_SIZE
    tile_rows = DO._casimir_projection_tile_rows(group, source, rhs_count,
        rhs_batch_size, true)
    max_source_cols = maximum(g.dim13 for g in source.groups)
    bytes_per_row = 2 * sizeof(Float64) * group.dim13 * rhs_count +
        2 * sizeof(Float64) * max_source_cols * rhs_batch_size
    @test tile_rows >= 1
    @test tile_rows * bytes_per_row <= DO.SO5_CASIMIR_GRAM_TILE_BUDGET_BYTES
    @test_throws ArgumentError DO._casimir_projection_tile_rows(group, source,
        1_000_000_000, rhs_batch_size, true)

    # Compare a complex 17-RHS call with the bilinear form from the full small-sector
    # Casimir matrix. This checks adjoint semantics and cross-batch Gram entries.
    n = source.dim
    casimir = Matrix(DO.so5_casimir(source))
    V = ComplexF64[sin(0.2 * i + 0.1 * j) + im * cos(0.13 * i - 0.17 * j)
        for i in 1:n, j in 1:rhs_count]
    projected = DO.project_so5_casimir_subspace(source, V;
        parallel=false, cleanup_mode=:deferred)
    @test isapprox(projected, V' * casimir * V; atol=1e-9, rtol=1e-10)
    @test norm(projected - projected') < 1e-10
end

function dqcp_oracle_contact(si,so,kind;Mi=si.two_L,Mo=so.two_L)
    sti,Ui=dqcp_oracle_isometry(si;M=Mi); sto,Uo=dqcp_oracle_isometry(so;M=Mo)
    index=Dict(v=>i for (i,v) in enumerate(sto)); B=zeros(length(sto),length(sti))
    N=si.N; j=N-1; K=2j; q=Mo-Mi
    pairs=kind==:density ? [(a,b,a,b,2.0) for a in 1:4 for b in a+1:4] :
          [(a,b,c,d,1.0) for (a,b) in ((1,3),(2,4)) for (c,d) in ((1,3),(2,4))]
    for k1 in 0:N-1,k2 in 0:N-1,k3 in 0:N-1,k4 in 0:N-1
        m1=2k1-j; m2=2k2-j; m3=2k3-j; m4=2k4-j
        m1+m2-m3-m4==q || continue
        # Direct spin-J matrix elements, independently of reduced pair tensors.
        J=K/2; m=(m3+m4)/2
        w=q==0 ? m/(J+1) : q==2 ? -sqrt((J-m)*(J+m+1)/2)/(J+1) : q== -2 ? sqrt((J+m)*(J-m+1)/2)/(J+1) : 0.0
        v=DO.cg(j,m1,j,m2,K,m1+m2)*DO.cg(j,m3,j,m4,K,m3+m4)*w
        abs(v)>1e-14 || continue
        for (a,b,c,d,coef) in pairs,(col,state) in enumerate(sti)
            out,sgn=DO.apply_ops(state,[(true,4k1+a-1),(true,4k2+b-1),(false,4k4+d-1),(false,4k3+c-1)])
            row=get(index,out,0)
            sgn==0 || row==0 || (B[row,col]+=coef*sgn*v)
        end
    end
    Uo'*B*Ui
end

@testset "genuine local contact rank one" begin
    for N in (2,3),Li in (0,2),Lo in (0,2,4)
        DO.triangle(Li,2,Lo) || continue
        si=DO.build_sector(N;two_L=Li); so=DO.observable_sector(si;two_L=Lo)
        so.dim==0 && continue
        for (Mi,Mo) in ((Li,Lo),(0,0)),kind in (:density,:pair)
            A=DO._contact_moment(si,so,kind;two_M_source=Mi,two_M_target=Mo)
            actual=hcat((A*Matrix{Float64}(I,si.dim,si.dim)[:,a] for a in 1:si.dim)...)
            expected=dqcp_oracle_contact(si,so,kind;Mi,Mo)
            @test norm(actual-expected)<2e-10
        end
    end
end

function dqcp_oracle_terms(si,so,terms;Mi=si.two_L,Mo=so.two_L)
    sti,Ui=dqcp_oracle_isometry(si;M=Mi); sto,Uo=dqcp_oracle_isometry(so;M=Mo)
    index=Dict(v=>i for (i,v) in enumerate(sto)); B=zeros(ComplexF64,length(sto),length(sti))
    for term in terms
        ops=[(term.cstr[a]==1,term.cstr[a+1]-1) for a in 1:2:length(term.cstr) if term.cstr[a]>=0]
        for (col,state) in enumerate(sti)
            out,sgn=DO.apply_ops(state,ops); row=get(index,out,0)
            sgn==0 || row==0 || (B[row,col]+=term.coeff*sgn)
        end
    end
    Uo'*B*Ui
end

begin # Independent FuzzifiED normalization checks run in the default suite.
    using O5Vector.FuzzifiED
    @testset "FuzzifiED local density physical normalization" begin
        for N in (2,3),Li in (0,2)
            FuzzifiED.ObsNormRadSq=Float64(N)
            rho=GetDensityObs(N,4)
            omega=[a-b==2 ? 1.0 : 0.0 for a in 1:4,b in 1:4]
            pair=GetPairingObs(N,4,omega;mom_incr=false)
            localobs=(StoreComps(rho'*rho),StoreComps(pair'*pair))
            si=DO.build_sector(N;two_L=Li); so=DO.observable_sector(si;two_L=2)
            for (a,kind) in enumerate((:density,:pair)),q in (0,1)
                sourceM=q==0 ? Li : 0; targetM=sourceM+2q
                cand=DO.generator_candidates(si,so;two_M_source=sourceM,two_M_target=targetM)
                A=a==1 ? cand.density_squared : cand.pair_squared
                actual=hcat((A*Matrix{Float64}(I,si.dim,si.dim)[:,b] for b in 1:si.dim)...)
                terms=SimplifyTerms(GetComponent(localobs[a],1.0,Float64(a==2 ? -q : q)))
                expected=dqcp_oracle_terms(si,so,terms;Mi=sourceM,Mo=targetM)
                factor=4π*(2N-1)*sqrt(4π/3)*(a==2 ? (-1)^q : 1)
                @test norm(actual-factor*expected)<2e-10
            end
            # Absolute zeroth moment anchors both coupling normalization and the
            # projected-field rho² contraction; a rank-one fit alone cannot do so.
            for a in 1:2
                scalar=dqcp_oracle_terms(si,si,SimplifyTerms(GetIntegral(localobs[a])))
                H=DO.BlockAction(si,a==1 ? 1.0 : 0.0,a==2 ? 1.0 : 0.0)
                hd=hcat((H*Matrix{Float64}(I,si.dim,si.dim)[:,b] for b in 1:si.dim)...)
                a==1 && (hd+=((2N-1)/N*2N)*I)
                @test norm(4π*(2N-1)/N*scalar-hd)<2e-10
            end
            C=DO.so5_casimir(si)
            cd=hcat((C*Matrix{Float64}(I,si.dim,si.dim)[:,b] for b in 1:si.dim)...)
            @test norm(cd-dqcp_oracle_terms(si,si,GetC2Terms(N,4,:Sp)))<2e-10
        end
    end
end




