# julia --startup-file=no --compiled-modules=no --threads=1 --project=... run.jl MODE OUT
# MODE=selftest or warm, OUT must not already exist. The launcher also seals
# Julia startup diagnostics and stderr from any fatal library errors.
const started = time_ns()
length(ARGS) == 2 || exit(2)
const MODE = ARGS[1]
const OUT = abspath(ARGS[2])
MODE in ("selftest","warm") || exit(2)
try
    mkdir(OUT)
    open(joinpath(OUT,"sealed.log"),"w") do io
        redirect_stdio(stdout=io, stderr=io) do
            try
                include("reference.jl")
            catch err
                showerror(io, err, catch_backtrace())
                println(io)
                rethrow()
            finally
                Base.Libc.flush_cstdio()
            end
        end
    end
catch
    exit(1)
end
