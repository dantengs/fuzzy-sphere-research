using LinearAlgebra, Serialization, TOML, Random
const ROOT=normpath(joinpath(@__DIR__,".."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"));pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)
old_elements(O,s,t)=t.V'*apply(O,s.V)
function check(reference,out,N)
    mkpath(out);ref=deserialize(reference)
    s=D.build_sector(N);U=D.compact_isometry(s);t=D.observable_sector(s;two_L=2)
    O=D.density_tensor(s,t;two_rank=2,two_M_source=0,two_M_target=0,
        flavour_weights=(1.,-1.,1.,-1.),parallel=true)
    source=(V=apply(U,ref.V),)
    target=(V=Matrix(qr(randn(MersenneTwister(10),t.dim,8)).Q),)
    truth=old_elements(O,source,target);actual=matrix_elements(O,source,target)
    oldbytes=minimum(@allocated(old_elements(O,source,target)) for _ in 1:2)
    newbytes=minimum(@allocated(matrix_elements(O,source,target)) for _ in 1:2)
    sc=(V=complex.(source.V,0.3.*source.V),)
    tc=(V=complex.(target.V,-0.4.*target.V),)
    r=Dict("N"=>N,"threads"=>Threads.nthreads(),"source_dimension"=>s.dim,"target_dimension"=>t.dim,
        "old_allocated_bytes"=>oldbytes,"new_allocated_bytes"=>newbytes,
        "real_matrix_element_error"=>maximum(abs,actual-truth),
        "complex_matrix_element_error"=>maximum(abs,matrix_elements(O,sc,tc)-old_elements(O,sc,tc)),
        "scope"=>"L0 low eigenstates to eight orthonormal L1 test vectors; exact same physical rectangular operator, including complex phases")
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
    @assert r["real_matrix_element_error"]<1e-10
    @assert r["complex_matrix_element_error"]<1e-10
    @assert newbytes<oldbytes
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)
