using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Test
using SHA
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
include(joinpath(@__DIR__,"model_222.jl"))
using .O5Model222

# Independent CAR action on selected bitstrings, exclusively a small test.
function act_map(terms,state::UInt64)
    result=Dict{UInt64,ComplexF64}()
    for term in terms
        mask=state;amplitude=term.coeff
        for i in (length(term.cstr)-1):-2:1
            kind=term.cstr[i];kind==-1 && continue
            bit=UInt64(1)<<(term.cstr[i+1]-1)
            occupied=(mask&bit)!=0
            if (kind==1 && occupied)||(kind==0 && !occupied)
                amplitude=0;break
            end
            isodd(count_ones(mask&(bit-1))) && (amplitude=-amplitude)
            mask=xor(mask,bit)
        end
        amplitude==0 && continue
        result[mask]=get(result,mask,0im)+amplitude
    end
    return result
end

function test_json(x)
    if x isa NamedTuple || x isa AbstractDict
        return "{"*join((repr(string(k))*":"*test_json(v) for (k,v) in pairs(x)),",")*"}"
    elseif x isa AbstractMatrix
        return "["*join((test_json(collect(x[i,:])) for i in axes(x,1)),",")*"]"
    elseif x isa Tuple || x isa AbstractVector
        return "["*join(test_json.(collect(x)),",")*"]"
    elseif x isa Complex
        return test_json((real=real(x),imag=imag(x)))
    elseif x isa Real
        return string(x)
    elseif x isa Symbol || x isa AbstractString || x isa VersionNumber
        return repr(string(x))
    elseif x===nothing
        return "null"
    end
    error("unsupported test metadata type $(typeof(x))")
end

function test_model(n::Int)
@time model=build_model(n)
component_errors=Dict{String,Float64}()
coefficient_rows=Dict{String,Any}()
for component in (:density,:gradient,:field,:hamiltonian)
    decomposed=getproperty(model,component)
    full=getproperty(model,Symbol("full_",component))
    error=coefficient_error(expand_couplings(decomposed),full)
    @test error<2e-11
    @test coefficient_error(full,full')<2e-11
    component_errors[string(component)]=error
    coefficient_rows[string(component)]=[
        (coefficient=channel.coeff,parts=findall(x->x!==:Identity,channel.amd),
         local_ranks2=collect(channel.ch[1,:]),cumulative_ranks2=collect(channel.ch[2,:]),
         quantum_shifts=channel.sec) for channel in decomposed]
    println("COMPONENT ",component," CHANNELS ",length(decomposed)," COEFFICIENT_ERROR ",error)
    if n==4
        expanded=expand_couplings(decomposed)
        for selected in ((1,2,3,4),(1,6,12,18),(5,6,11,12),(1,8,15,24),
                         (6,12,18,24),(1,7,13,19),(2,9,16,23),(3,10,17,24))
            mask=sum(UInt64(1)<<(i-1) for i in selected)
            actual=act_map(expanded,mask);expected=act_map(full,mask)
            difference=maximum((abs(get(actual,k,0im)-get(expected,k,0im))
                                for k in union(keys(actual),keys(expected)));init=0.0)
            @test difference<2e-11
        end
    end
    for channel in decomposed
        @test sum(channel.sec[1,:])==0
        @test sum(channel.sec[3,:])==0
        @test sum(channel.sec[4,:])==0
        @test iseven(sum(channel.sec[5,:]))
    end
end
record=(status="passed",Norb=n,Ne=n,R_squared=n,U1=0.197,h1=-0.0985,
        FuzzifiED_version=Base.pkgversion(FuzzifiED),Julia_version=VERSION,
        model_sha256=bytes2hex(sha256(read(joinpath(@__DIR__,"model_222.jl")))),
        upstream_source_commit="877d1403f97a7044645af48df5caa8cd0e211a8a",
        segment_flavours=(("+e1","-e1"),("+e2","-e2"),("zero_vector","scalar")),
        quantum_rows=("Ne","2Lz","Q1","Q2","Nv_mod_2"),
        model_convention="full density has Ne/(4pi); gradient has -q(Nv+5Ns), q=(n-1)/(4pi*n)",
        component_max_coefficient_errors=component_errors,
        selected_Ne4_CAR_action_check=n==4 ? "8 states per component passed" : "not run",
        normal_order="creators ascending, annihilators descending; compare complete operator coefficient maps",
        coefficients=coefficient_rows,diagnostics=model.diagnostics)
write(joinpath(@__DIR__,"model_222_tests_n$(n).json"),test_json(record)*"\n")
println("MODEL_222_TESTS_PASSED N=",n)
return record
end

for n in (isempty(ARGS) ? [4] : parse.(Int,ARGS))
    test_model(n)
end
