# Bounded root-control regression using the controller's actual loop and scalar oracles.
# This does not replace physical eigensolver validation.
using Test
controller=joinpath(@__DIR__,"locked_g_scan.jl")
s=read(controller,String)
a=findfirst("    # Keep only the current bracket",s).start
b=findfirst("    finalordinary=",s).start
body=s[a:prevind(s,b)]
point(f,meta,root,g,solver)=(g=g,F=f(g))
overlaps(a,b)=Dict("test"=>1.0)
include_string(Main,"function test_root(f)\nN=10;start=.9437;locked=(g=start,F=f(start));scan=f;meta=nothing;out=\"\";maxpoints=16\n"*body*"\n(best=best.g,F=best.F,width=b.g-a.g,count=length(points))\nend")
for target in (.9437,.94365,.92,1.02)
    r=test_root(g->g-target)
    @test abs(r.F)<=1e-5
    @test r.width<=1e-4
    @test r.count<=16
    @test .85<=r.best<=1.08
    println("target=",target," result=",r)
end
@test_throws ErrorException test_root(g->1.0)
println("BIDIRECTIONAL_ROOT_TEST_PASS exact_initial / near / left / right / unbracketed")
