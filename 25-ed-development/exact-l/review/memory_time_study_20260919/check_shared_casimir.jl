using LinearAlgebra, SO5DQCP, FuzzySphereCore, Test, Random
include("shared_observable.jl")
using .SharedObservablePrototype
BLAS.set_num_threads(1)
@testset "Complete physical Casimir with shared layout" begin
    for (N,L,q1,q2) in ((3,0,0,0),(4,0,0,0),(4,2,0,0),(3,0,1,1))
        s=SO5DQCP.build_sector(N;two_L=L,q1,q2)
        V=randn(MersenneTwister(71),s.dim,5)
        M=zeros(ComplexF64,5,5)
        gens=[-im*(SO5DQCP.SO5_GAMMAS[a]*SO5DQCP.SO5_GAMMAS[b]-SO5DQCP.SO5_GAMMAS[b]*SO5DQCP.SO5_GAMMAS[a])/(4sqrt(2)) for a in 1:5 for b in a+1:5]
        shifts=unique([SO5DQCP.SO5_CHARGES[f].-SO5DQCP.SO5_CHARGES[g] for f in 1:4 for g in 1:4])
        for dq in shifts
            P=hcat([vec([SO5DQCP.SO5_CHARGES[f].-SO5DQCP.SO5_CHARGES[g]==dq ? T[f,g] : 0im for f in 1:4,g in 1:4]) for T in gens]...)
            ev=eigen(Hermitian(Matrix{ComplexF64}(P*P')))
            maximum(ev.values)>1e-13 || continue
            t=SO5DQCP.observable_sector(s;q1=q1+dq[1],q2=q2+dq[2])
            t.dim>0 || continue
            for j in eachindex(ev.values)
                ev.values[j]>1e-13 || continue
                F=reshape(sqrt(ev.values[j])*ev.vectors[:,j],4,4)
                A=SharedObservable(SO5DQCP.flavour_charge(s,t,F))
                U=zeros(ComplexF64,t.dim,5)
                for col in 1:5
                    mul!(view(U,:,col),A,view(V,:,col))
                end
                M .+= U'*U
            end
        end
        C=SO5DQCP.so5_casimir(s)
        CV=hcat((C*V[:,j] for j in 1:5)...)
        expected=V'*CV
        err=norm(M-expected)/max(norm(expected),1)
        println((N=N,L=L,q1=q1,q2=q2,relative_gram_error=err));flush(stdout)
        @test err<1e-12
        @test norm(M-M')<1e-10
    end
end
@testset "Prototype interface boundaries" begin
    s=SO5DQCP.build_sector(3;two_L=0)
    A=SharedObservable(SO5DQCP.flavour_charge(s,s,Matrix{ComplexF64}(I,4,4)))
    y=zeros(ComplexF64,s.dim)
    @test size(A,1)==s.dim
    @test size(A,2)==s.dim
    @test_throws ArgumentError mul!(y,A,Number[im for _ in 1:s.dim])
    @test_throws ArgumentError mul!(y,A,y)
    @test_throws ArgumentError action_workspace(A)
end
