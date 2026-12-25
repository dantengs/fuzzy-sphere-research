module ExactLReduction
using LinearAlgebra, Serialization, TOML
const ROOT=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"models"));pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"))
using FuzzySphereCore, SO5DQCP
include("memory_kernels.jl");using .MemoryKernels
export build_reduced, save_reduced, validate_adapter, save_payload_once, update_report, atomic_write_toml

"""Stream columns; never constructs an ambient identity or dense isometry."""
function dense_columns(A;report_every=256)
    n=size(A,2);B=zeros(size(A));x=zeros(n);y=zeros(size(A,1))
    for j=1:n
        j>1 && (x[j-1]=0);x[j]=1;mul!(y,A,x);B[:,j]=y
        j%report_every==0 && (println("operator columns $j/$n");flush(stdout))
    end
    B
end

"""Project a physical component in bounded compact batches.
Only vectors are lifted to the exact-L ambient sector. Both compact singlet
leakage and leakage outside the discrete-character isometry are measured.
"""
function reduce_component(A,U,W;batch=16)
    d,r=size(W);h=zeros(r,r);Y=zeros(d,min(batch,r));rawcheck=zeros(size(U,1))
    compact_leak2=0.0;character_leak2=0.0;max_column=0.0
    for firstcol=1:batch:r
        cols=firstcol:min(r,firstcol+batch-1);Z=view(Y,:,1:length(cols))
        for (k,j) in enumerate(cols)
            mul!(view(Z,:,k),A,view(W,:,j))
            mul!(rawcheck,U,view(Z,:,k));rawcheck .-= A.output
            character_leak2+=sum(abs2,rawcheck)
        end
        mul!(view(h,:,cols),adjoint(W),Z)
        mul!(Z,W,view(h,:,cols),-1.0,1.0)
        compact_leak2+=sum(abs2,Z)
        max_column=max(max_column,maximum(norm(view(Z,:,k)) for k=1:length(cols)))
    end
    h,Dict("compact_singlet_leakage_frobenius"=>sqrt(compact_leak2),
        "character_leakage_frobenius"=>sqrt(character_leak2),
        "full_ambient_leakage_frobenius"=>sqrt(compact_leak2+character_leak2),
        "max_compact_column_leakage"=>max_column,"hermiticity_frobenius"=>hermitian_defect(h))
end

"""Bounded first implementation: exact-L/discrete compact space then C2 kernel.
N4/N6 are enabled locally. N8 needs explicit cost approval; N>8 is rejected.
The result retains compact×singlet W, and separate Hd/Hp only, never raw×singlet.
"""
function build_reduced(N;L=2,batch=16,parallel=true,allow_n8_dense=false,casimir_tolerance=1e-8,retain_runtime=false)
    N<=8 || throw(ArgumentError("Dense compact Casimir is prohibited for N>8; no scalable decomposition implemented"))
    N<8 || allow_n8_dense || throw(ArgumentError("N8 requires measured cost gate; default is N4/N6 verification only"))
    batch>=1 || throw(ArgumentError("batch must be positive"))
    phases=Dict{String,Float64}();start=time();report=Dict{String,Any}()
    phases["exact_L_sector_and_discrete_isometry"]=@elapsed begin
        sector=SO5DQCP.build_sector(N;two_L=2L)
        U=SO5DQCP.compact_isometry(sector;C=1,X1=1,X2=1,X=1)
    end
    d=size(U,2);println("N=$N exact_L=$(sector.dim) compact=$d");flush(stdout)
    phases["Casimir_operator_setup"]=@elapsed C=IsometryAction(SO5DQCP.so5_casimir(sector;parallel),U)
    phases["Casimir_stream_assembly"]=@elapsed c=dense_columns(C)
    casimir_hermiticity=hermitian_defect(c);casimir_hermiticity<2e-8 || error("non-Hermitian C2: $casimir_hermiticity")
    phases["Casimir_eigendecomposition"]=@elapsed e=eigen!(Hermitian(c))
    minimum(e.values)>-casimir_tolerance || error("C2 has negative eigenvalue $(minimum(e.values))")
    singlets=findall(v->abs(v)<casimir_tolerance,e.values)
    println("C2 kernel dimension=",length(singlets),"; eigenvalue range=",extrema(e.values));flush(stdout)
    isempty(singlets) && error("no singlet kernel")
    W=e.vectors[:,singlets];c2values=copy(e.values);e=nothing;c=nothing
    orthogonality=orthogonality_defect(W)
    orthogonality<2e-8 || error("singlet isometry is not orthonormal")
    Wnorm_bound=sqrt(1+orthogonality)
    gap=minimum(v for v in c2values if v>=casimir_tolerance)
    gap>100casimir_tolerance || error("unresolved Casimir gap $gap")
    casimir_raw_max=0.0;casimir_compact_max=0.0;y=zeros(d)
    phases["Casimir_kernel_independent_action_check"]=@elapsed for j=1:size(W,2)
        mul!(y,C,view(W,:,j))
        casimir_compact_max=max(casimir_compact_max,norm(y))
        casimir_raw_max=max(casimir_raw_max,norm(C.target_work))
    end
    casimir_raw_max<casimir_tolerance || error("C2 kernel raw residual $casimir_raw_max")
    phases["component_operator_setup"]=@elapsed begin
        Ad=SO5DQCP.CompactAction(SO5DQCP.BlockAction(sector,1.0,0.0;parallel),U)
        Ap=SO5DQCP.CompactAction(SO5DQCP.BlockAction(sector,0.0,1.0;parallel),U)
    end
    phases["Hd_stream_reduction"]=@elapsed Hd,hdchecks=reduce_component(Ad,U,W;batch)
    phases["Hp_stream_reduction"]=@elapsed Hp,hpchecks=reduce_component(Ap,U,W;batch)
    for checks in (hdchecks,hpchecks)
        checks["full_ambient_leakage_frobenius"]<2e-8 || error("H component leaks: $checks")
        checks["hermiticity_frobenius"]<2e-8 || error("H component is non-Hermitian")
    end
    # Only after the unsymmetrized physical checks pass, remove roundoff
    # antisymmetry so the exported action honestly satisfies ishermitian.
    for (h,checks) in ((Hd,hdchecks),(Hp,hpchecks))
        correction=symmetrize_with_correction!(h)
        checks["symmetrization_correction_frobenius"]=correction
        checks["post_symmetrization_full_leakage_upper_bound"]=checks["full_ambient_leakage_frobenius"]+Wnorm_bound*correction
        checks["post_symmetrization_full_leakage_upper_bound"]<2e-8 || error("symmetrized operator exceeds leakage tolerance")
        ishermitian(h) || error("exported component must be exactly Hermitian")
    end
    phases["total_build_seconds"]=time()-start
    merge!(report,Dict("N"=>N,"L"=>L,"particle_number"=>2N,"C"=>1,"X1"=>1,"X2"=>1,"X"=>1,
        "exact_L_dimension"=>sector.dim,"compact_dimension"=>d,"singlet_dimension"=>size(W,2),
        "batch"=>batch,"phases"=>phases,"C2_hermiticity"=>casimir_hermiticity,
        "C2_kernel_raw_max_column_residual"=>casimir_raw_max,"C2_kernel_compact_max_column_residual"=>casimir_compact_max,
        "C2_spectrum"=>c2values,"C2_positive_gap"=>gap,"W_orthogonality"=>orthogonality,
        "Hd_checks"=>hdchecks,"Hp_checks"=>hpchecks,"W_bytes"=>Base.summarysize(W),
        "component_bytes"=>Base.summarysize(Hd)+Base.summarysize(Hp),"dense_C2_array_bytes"=>8d*d,
        "compact_batch_array_bytes"=>8d*min(batch,size(W,2)),"raw_singlet_matrix_allocated"=>false,
        "maxrss_bytes"=>Sys.maxrss(),"scope"=>"Exact-L and discrete compact basis, complete C2 singlet kernel, streamed Hd/Hp reduction; dense C2 limited to N<=8 and N8 cost-gated"))
    result=(W=W,Hd=Hd,Hp=Hp,report=report)
    retain_runtime ? merge(result,(sector=sector,U=U,C=C,Ad=Ad,Ap=Ap)) : result
end

function save_reduced(path,result)
    mkpath(path)
    serialize(joinpath(path,"reduced.jls"),(W=result.W,Hd=result.Hd,Hp=result.Hp,report=result.report))
    open(joinpath(path,"report.toml"),"w") do io;TOML.print(io,result.report);end
end

# All writes are single-writer per output directory. Same-directory native rename
# is used directly: Base.mv(force=true) removes the old file first, and Base.rename
# may fall back to copy/remove, neither of which preserves atomic replacement.
function atomic_file_write(f,path;replace)
    directory=dirname(abspath(path));mkpath(directory)
    !replace && ispath(path) && error("refusing to overwrite immutable payload: $path")
    temporary,io=mktemp(directory;cleanup=false)
    try
        f(io);flush(io);close(io)
        !replace && ispath(path) && error("immutable payload appeared during write: $path")
        code=ccall(:jl_fs_rename,Int32,(Cstring,Cstring),temporary,abspath(path))
        Base.uv_error("atomic rename",code)
    finally
        isopen(io) && close(io)
        ispath(temporary) && rm(temporary;force=true)
    end
    path
end

"""Write immutable W/Hd/Hp and stable metadata once; existing payload is an error.
This API intentionally does not embed a mutable progress report. One writer per
output directory is required; atomic visibility is not a disk-fsync guarantee.
"""
function save_payload_once(path;W,Hd,Hp,metadata)
    size(Hd)==size(Hp)==(size(W,2),size(W,2)) || throw(DimensionMismatch("payload components do not match W"))
    atomic_file_write(joinpath(path,"reduced.jls");replace=false) do io
        serialize(io,(W=W,Hd=Hd,Hp=Hp,metadata=metadata))
    end
end
"""Atomically replace only report.toml; numerical payload is not rewritten."""
function update_report(path,report)
    atomic_write_toml(joinpath(path,"report.toml"),report)
end
"""Atomically replace an arbitrary TOML report through a same-directory temporary."""
function atomic_write_toml(path,data)
    atomic_file_write(path;replace=true) do io
        TOML.print(io,data)
    end
end

"""Independent adapter solve-then-classify regression; only N4/N6.
This is a verification cost, kept separate from reduced construction.
"""
function validate_adapter(result;coupling=-0.8904)
    N=result.report["N"];N<=6 || error("Full compact adapter validation gated to N<=6")
    s=SO5DQCP.build_sector(N;two_L=2result.report["L"])
    U=SO5DQCP.compact_isometry(s;C=1,X1=1,X2=1,X=1)
    H=SO5DQCP.hamiltonian(s,coupling;compact=true,isometry=U,parallel=true)
    C=IsometryAction(SO5DQCP.so5_casimir(s;parallel=true),U)
    h=dense_columns(H);norm(h-h')<2e-8 || error("adapter H is non-Hermitian")
    ev=eigen(Hermitian(h));d=length(ev.values);i=1
    while i<=d
        j=i;while j<d && abs(ev.values[j+1]-ev.values[i])<1e-9;j+=1;end
        if j>i
            V=view(ev.vectors,:,i:j);cv=apply(C,V);rotation=eigen(Hermitian(V'*cv));V.=V*rotation.vectors
        end
        i=j+1
    end
    cv=apply(C,ev.vectors);norms=[norm(view(cv,:,j)) for j=1:d];indices=findall(<(1e-8),norms)
    energies=eigvals(Hermitian(result.Hd+coupling*result.Hp));reference=ev.values[indices]
    length(energies)==length(reference) || error("adapter/reduced singlet count mismatch")
    err=maximum(abs.(energies-reference));err<2e-8 || error("adapter spectrum mismatch $err")
    Dict("coupling"=>coupling,"adapter_singlet_dimension"=>length(indices),"ordered_spectrum_max_error"=>err,
        "adapter_C2_max_column_residual"=>maximum(norms[indices]),"energies"=>energies,"adapter_energies"=>reference)
end
end
