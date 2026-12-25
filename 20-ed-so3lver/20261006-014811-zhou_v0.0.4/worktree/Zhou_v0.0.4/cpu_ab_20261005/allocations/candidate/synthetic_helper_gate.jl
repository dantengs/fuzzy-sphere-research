using FuzzifiED,FuzzifiED.SO3lver,LinearAlgebra,Random,TOML
results=Dict{String,Any}[]
for T in (Float64,ComplexF64)
    rng=MersenneTwister(20261005)
    A=randn(rng,T,3,2);B=randn(rng,T,2,4)
    x=randn(rng,T,8);input=vcat(T[7],x,T[9]);copyinput=copy(input)
    factor=T==Float64 ? T(.37) : T(.37-.23im)
    output=fill(T(11),10);before=copy(output);scratch=zeros(T,6);scratch2=T[]
    FuzzifiED.SO3lver._CompKronAccumulate!(output,3:8,scratch,[A,B],input,2:9,scratch2,factor)
    expected=copy(before);expected[3:8].+=factor.*(kron(A,B)*x)
    err=norm(output-expected)
    @assert err<1e-12*max(norm(expected),1) && input==copyinput
    @assert output[1:2]==before[1:2] && output[9:10]==before[9:10]
    push!(results,Dict("type"=>string(T),"absolute_error"=>err,"input_preserved"=>true,"outside_owned_range_preserved"=>true))
end
open(io->TOML.print(io,Dict("cases"=>results);sorted=true),joinpath(@__DIR__,"synthetic_helper_gate.toml"),"w")
println("PASS real/complex helper full-array and owned-range checks")
