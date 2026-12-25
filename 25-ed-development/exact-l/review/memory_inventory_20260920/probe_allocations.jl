using LinearAlgebra, Random, TOML
const SRC=joinpath(@__DIR__,"baseline")
pushfirst!(LOAD_PATH,joinpath(SRC,"packages"));pushfirst!(LOAD_PATH,joinpath(SRC,"models"))
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)
include_string(Main,replace(read(joinpath(SRC,"experiments","raw_helpers.jl"),String),"import O5Vector, SO5DQCP"=>"import SO5DQCP"),"frozen_raw_helpers.jl")
function measure(f)
    f(); f(); f()
    b=[@allocated(f()) for _ in 1:5]
    Dict("minimum"=>minimum(b),"maximum"=>maximum(b))
end
function main()
    s=D.build_sector(6);U=D.compact_isometry(s);A=D.hamiltonian(s,-0.915;compact=true,isometry=U)
    rng=MersenneTwister(98);X=randn(rng,size(A,1),4);Z=complex.(X,randn(rng,size(X)))
    Y=similar(X);YZ=similar(Z)
    r=Dict{String,Any}("scope"=>"Frozen c2c0c8c, N6, serial, warmed Julia allocations; not RSS or ED performance.","full_dimension"=>s.dim,"compact_dimension"=>size(A,1))
    r["apply_real"]=measure(()->apply!(Y,A,X))
    r["apply_complex"]=measure(()->apply!(YZ,A,Z))
    r["complex_output_payload_bytes"]=sizeof(YZ)
    apply!(Y,A,X);apply!(YZ,A,Z)
    r["complex_linearity_error"]=norm(YZ-complex.(Y,apply(A,imag.(Z))))
    state=StateSet(collect(1.0:4.0),X,zeros(4);info=(absolute_residuals=zeros(4),))
    r["StateSet_copies_input_matrix"]=state.V !== X
    r["StateSet_constructor"]=measure(()->StateSet(collect(1.0:4.0),X,zeros(4)))
    r["state_input_payload_bytes"]=sizeof(X)
    r["matrix_elements"]=measure(()->matrix_elements(A,state,state))
    r["matrix_elements_output_payload_bytes"]=sizeof(matrix_elements(A,state,state))
    # This is an allocation probe on random coordinates, not an eigenstate validation.
    C=IsometryAction(D.so5_casimir(s),U)
    r["labelled_random_coordinates"]=measure(()->labelled(state,C,A))
    r["labelled_scope"]="Random vectors with separated synthetic E; only memory behaviour, no physical spectrum claimed."
    tensor=D.density_reduced(s,s;two_rank=0)
    r["tensor_pins_original_source_sector"]=tensor.source === s
    r["tensor_pins_original_target_sector"]=tensor.target === s
    r["tensor_graph_bytes"]=Base.summarysize(tensor)
    r["sector_graph_bytes"]=Base.summarysize(s)
    r["tensor_increment_beyond_sector_bytes"]=Base.summarysize((s,tensor))-Base.summarysize(s)
    r["transpose_wrapper_aliases_parent"]=parent(transpose(X)) === X
    r["materialized_transpose_copies"]=Matrix(transpose(X)) !== X
    cache=SpectrumCache(D.affine_family(s))
    cache.states[0.0]=state
    r["cache_state_alias"]=cache.states[0.0] === state
    # Avoid public constructor copying so retained parent behaviour is isolated.
    r["column_view_pins_parent"]=parent(view(X,:,1)) === X
    open(joinpath(@__DIR__,"allocation_probe.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
end
main()
