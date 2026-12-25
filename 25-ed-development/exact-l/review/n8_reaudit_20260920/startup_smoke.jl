using Test
const ROOT = normpath(joinpath(@__DIR__, "..", "..", "kimi-ds-gemini"))
module ActualRunner
include(joinpath(Main.ROOT, "experiments", "n8_q11_global_regression.jl"))
end
@testset "Actual CSV and manifest parsers" begin
    mktempdir() do d
        p = joinpath(d,"input.csv")
        write(p, "\ufeffa,b\n\"x,y\",\"q\"\"r\"\n\nz,2\n")
        headers, rows = ActualRunner.read_csv_table(p)
        @test headers == ["a","b"]
        @test rows[1]["a"] == "x,y"
        @test rows[1]["b"] == "q\"r"
        @test length(rows) == 2
        write(p,"a,b\nx,1\n\nwrong\n")
        err = try ActualRunner.read_csv_table(p); nothing catch e; e end
        @test err isa Exception
        @test occursin("4", sprint(showerror,err))
        write(p,"a,a\n1,2\n")
        @test_throws Exception ActualRunner.read_csv_table(p)
        p = joinpath(d,"manifest.tsv")
        write(p,"key\tvalue\na\t1\n\nb\t2\n")
        @test ActualRunner.q11_read_manifest(p) == Dict("a"=>"1","b"=>"2")
        write(p,"key\tvalue\na\t1\n\nbad\n")
        err = try ActualRunner.q11_read_manifest(p); nothing catch e; e end
        @test err isa Exception
        @test occursin("4", sprint(showerror,err))
        write(p,"key\tvalue\na\t1\na\t2\n")
        @test_throws Exception ActualRunner.q11_read_manifest(p)
    end
end
# This checks Julia's dynamic-load boundary; it is not a legacy physics export.
module DynamicBoundary
module Loaded end
tail() = Loaded.new_function()
function direct(path)
    Base.include(Loaded,path)
    tail()
end
module LoadedLatest end
latest_tail() = LoadedLatest.new_function()
function latest(path)
    Base.include(LoadedLatest,path)
    Base.invokelatest(latest_tail)
end
end
@testset "Dynamic include boundary semantics" begin
    mktemp() do path, io
        write(io,"new_function() = 42\n"); close(io)
        @test_throws MethodError DynamicBoundary.direct(path)
        @test DynamicBoundary.latest(path) == 42
    end
end
module ContractTests
include(joinpath(Main.ROOT,"test","test_n8_q11_eight_sector_contract.jl"))
end
