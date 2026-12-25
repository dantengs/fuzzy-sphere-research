# julia --startup-file=no --compiled-modules=no --threads=1 --project=... run.jl MODE OUT N
# MODE=selftest or warm. Use a new OUT per attempt. The launcher pins one
# thread, seals startup diagnostics and times the complete Julia process.
# Select one size per invocation. The launch protocol gates N=6 on N=5.
const started = time_ns()
length(ARGS) == 3 || exit(2)
const MODE = ARGS[1]
const OUT = abspath(ARGS[2])
MODE in ("selftest","warm") || exit(2)
ARGS[3] in ("5","6") || exit(2)
const N = parse(Int,ARGS[3])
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
