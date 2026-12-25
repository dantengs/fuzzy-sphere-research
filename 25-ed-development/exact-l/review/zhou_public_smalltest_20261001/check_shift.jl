# Diagnostic only: use the same unchanged upstream sources and test whether
# the benchmark's -1000 I shift avoids the observed hard-locking failure.
src = read(joinpath(@__DIR__, "run_smalltests.jl"), String)
Base.include_string(Main, src[1:first(findfirst("save_result(\"runtime\"", src))-1], joinpath(@__DIR__, "definitions.jl"))

struct ShiftedAction{T}
    op::T
    shift::Float64
end
Base.:*(a::ShiftedAction,x::Vector{Float64}) = a.op*x + a.shift*x

function test_shift(name,op,h,k,active,seed; shift=0.0)
    shifted=ShiftedAction(op,shift)
    hshift=h+shift*I
    ref=eigen(Hermitian(hshift))
    x=normalize(randn(MersenneTwister(seed),size(h,1)))
    a=measure_solver(shifted,hshift,ref,x,k,min(size(h,1),max(2k+8,20)),"ordinary")
    b=measure_solver(shifted,hshift,ref,x,k,active,"locked")
    data=Dict("dimension"=>size(h,1),"shift"=>shift,"ordinary"=>a,"locked"=>b,
        "reference_energies_unshifted"=>ref.values.-shift,
        "locked_energies_unshifted"=>b["energies"].-shift,
        "status"=>a["status"]==b["status"]=="PASS" ? "PASS" : "FAIL")
    save_result(name,data)
end

for shift in (0.0,-1000.0)
    # A simple non-degenerate diagonal problem separates eigensolver behavior
    # from SO3lver, Wigner symbols, native code, and physical degeneracies.
    h=Matrix(Diagonal(collect(1.0:64.0)))
    test_shift("diagonal_shift$(Int(shift))",h,h,24,12,42;shift)
end

for (n,l,point) in [(8,0,"example"),(10,0,"example"),(10,1,"example"),(10,0,"paper")]
    u0,hfield=point=="example" ? (4.75,3.16) : (4.825,3.158)
    m=prefix_module("ising_generator.jl","cpsp0 =",[
        "nm = 12"=>"nm = $n", "[4.75, 1.0]"=>"[$u0, 1.0]",
        "3.16 * cpd_nx"=>"$hfield * cpd_nx"])
    space=BuildCompSpace([m.sgsp,m.sgsp],m.sec_tot,2l)
    op=BuildCompOperator(space,m.cpd_hmt,m.sgop_hmt)
    dense=Matrix(op)
    test_shift("ising_N$(n)_L$(l)_$(point)_shifted",op,dense,24,12,261001+n*10+l;shift=-1000.0)
end
println("SHIFT_DIAGNOSTIC_COMPLETE")
