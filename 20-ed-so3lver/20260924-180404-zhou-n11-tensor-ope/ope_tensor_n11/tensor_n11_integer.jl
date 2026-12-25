#!/usr/bin/env julia
# Read-only N11 integer-sector local tensor pilot; no eigensolve or atlas rebuild.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf

FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
include(ENV["ZHOU_TENSOR_TERMS"])
using .ZhouTensorLocalTerms

const N=11
const G=0.9753477137817606
const R2=11.0
const INT_EIG_SHA="137ccad101e3e483dec8ee1f509b879e3699e3575d61364e49df887910cdeed1"
const SEG_SHA="1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5"
const RUN_SHA="3df36f5b44a20455875ad66504a65a50770adcbbfe7c2f4365f5d46ee754b3f2"
const COMP_SHA="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
sha(path)=bytes2hex(open(sha256,path))

function checked(dir,expected_sha=nothing)
    data=joinpath(dir,"payload.jls")
    isfile(data) || error("checkpoint missing: $dir")
    got=sha(data)
    got==strip(read(joinpath(dir,"sha256.txt"),String)) || error("checkpoint receipt mismatch: $dir")
    expected_sha===nothing || got==expected_sha || error("checkpoint pinned SHA mismatch: $dir")
    open(deserialize,data)
end

function atomic_stage(compute,root,name,meta)
    dir=joinpath(root,"stages",name*".ckpt")
    if isdir(dir)
        saved=checked(dir)
        saved.meta==meta && saved.name==name || error("stage metadata mismatch: $name")
        println("STAGE_RESUME $name value=$(saved.value)")
        return saved.value
    end
    started=time(); value=compute()
    mkpath(dirname(dir));temp=mktempdir(dirname(dir);prefix=".pending-")
    try
        data=joinpath(temp,"payload.jls")
        open(data,"w") do io
            serialize(io,(meta=meta,name=name,value=value));flush(io)
        end
        write(joinpath(temp,"sha256.txt"),sha(data)*"\n")
        mv(temp,dir;force=false)
    finally
        isdir(temp) && rm(temp;recursive=true,force=true)
    end
    println("STAGE_SAVED $name seconds=$(time()-started) value=$value")
    flush(stdout)
    value
end

phase_bra(v,z)=(abs(z)>1e-12 || error("zero bra anchor");(z/abs(z)).*v)
phase_ket(v,z)=(abs(z)>1e-12 || error("zero ket anchor");(conj(z)/abs(z)).*v)

function selected_states(input)
    run=checked(joinpath(input,"run.ckpt"),RUN_SHA)
    run.meta.nm==N && run.meta.g==G && run.meta.format=="zhou-so5-block-v2-c2-phase" ||
        error("wrong N11 g* run metadata")
    seg=checked(joinpath(input,"segment_spaces.ckpt"),SEG_SHA)
    sg=seg.spaces[1]
    space=BuildCompSpace([sg,sg],[2N,0,0],0)
    key=joinpath(input,"blocks","s0_s0_L0")
    eig=checked(joinpath(key,"eig.ckpt"),INT_EIG_SHA)
    result=checked(joinpath(key,"result_h.ckpt"))
    index=joinpath(key,"eig.ckpt","index.jls")
    sha(index)==strip(read(joinpath(key,"eig.ckpt","index.sha256.txt"),String)) ||
        error("N11 integer index hash mismatch")
    idx=open(deserialize,index)
    size(eig.vectors)==idx.vector_shape && size(eig.vectors,1)==space.dim==1280172 ||
        error("N11 integer vector shape mismatch")
    length(result.rows)==size(eig.vectors,2) || error("result/eigen row mismatch")
    getfirst(c2)=first(i for i in eachindex(result.rows) if abs(result.rows[i].c2-c2)<1e-5)
    getsecond(c2)=begin
        cs=[i for i in eachindex(result.rows) if abs(result.rows[i].c2-c2)<1e-5]
        length(cs)>=2 || error("second C2=$c2 state missing")
        cs[2]
    end
    ivac,iphi,itg,ising=getfirst(0),getfirst(2),getfirst(5),getsecond(0)
    expected=(vac=13.907015245143073,phi=14.843172891728013,
              tg=16.23878498341567,s=18.404368219571314)
    for (label,i,c2,e) in (("vacuum",ivac,0,expected.vac),
                           ("phi",iphi,2,expected.phi),
                           ("T_G",itg,5,expected.tg),
                           ("S",ising,0,expected.s))
        row=result.rows[i]
        abs(row.c2-c2)<1e-5 && abs(row.energy-e)<1e-7 ||
            error("N11 state identity mismatch $label i=$i E=$(row.energy) C2=$(row.c2)")
        max(row.rh,row.rc)<1e-6 && abs(row.norm-1)<1e-6 ||
            error("N11 H/C2/norm residual failure $label")
    end
    tg=eig.vectors[:,itg]
    ptg=dot(tg,PermFirstSecondSegs(space,tg))
    abs(ptg-1)<1e-8 || error("T_G parity is not +")
    println("STATE_GATE dim=$(space.dim) vac=$ivac phi=$iphi TG=$itg S=$ising E_TG=$(eig.energy[itg]) P_TG=$ptg")
    (space=space,vac=eig.vectors[:,ivac],phi=eig.vectors[:,iphi],
     tg=tg,sraw=eig.vectors[:,ising],indexes=(ivac,iphi,itg,ising),
     energies=(eig.energy[ivac],eig.energy[iphi],eig.energy[itg],eig.energy[ising]),
     parity_tg=ptg)
end

function save_csv(path,row)
    mkpath(dirname(path));isfile(path)&&error("refusing overwrite $path")
    temp,io=mktemp(dirname(path);cleanup=false)
    try
        println(io,join(keys(row),','));println(io,join(values(row),','))
        flush(io);close(io);mv(temp,path;force=false)
    finally
        isopen(io)&&close(io)
        isfile(temp)&&rm(temp;force=true)
    end
end

function main(args)
    length(args)==3 || error("usage tensor_n11_integer.jl frozen-root output-root threads")
    input,out=abspath.(args[1:2]);threads=parse(Int,args[3])
    FuzzifiED.NumThreads=threads
    comp=joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl")
    sha(comp)==COMP_SHA || error("frozen SO3lver mismatch")
    st=selected_states(input)
    meta=(format="zhou-tensor-n11-integer-v1",n=N,g=G,radius2=R2,
          run_sha=RUN_SHA,segment_sha=SEG_SHA,eig_sha=INT_EIG_SHA,
          operator_sha=sha(ENV["ZHOU_TENSOR_TERMS"]),runner_sha=sha(@__FILE__),
          comp_sha=COMP_SHA)
    println("INPUT_SHA $meta")
    anchor=atomic_stage(out,"s_phase_anchor",meta) do
        density=AngModes(GetDensityObs(N,2,Matrix{Int}(I,2,2);norm_r2=R2))
        d0=FilterL2(density,0)
        cp=SingleSegCouple(2,1,d0,0,[0,0,0])-
           SingleSegCouple(2,2,d0,0,[0,0,0])
        op=BuildCompOperator(st.space,cp)
        a=dot(st.phi,op*st.vac)
        phi=phase_bra(st.phi,a)
        b=dot(phi,op*st.sraw)
        (vac_phi_raw=a,phi_s_raw=b)
    end
    saligned=phase_ket(st.sraw,anchor.phi_s_raw)
    qg=tensor_g_fierz_couplings(N;radius2=R2)
    direct=direct_tensor_terms(N,:G;radius2=R2)
    error_terms,nd,nr=term_error(direct,expanded_coupling_terms(N,qg))
    error_terms<1e-11 && nd==nr || error("N11 Q_G Terms gate $error_terms $nd/$nr")
    println("TERM_GATE Q_G terms=$nd channels=$(length(qg)) error=$error_terms")
    response=atomic_stage(out,"qg_integer",meta) do
        op=BuildCompOperator(st.space,qg)
        zraw=dot(st.tg,op*st.vac)
        tga=phase_bra(st.tg,zraw)
        (z_raw=zraw,ggg=dot(tga,op*tga),
         stt_raw_numerator=dot(st.sraw,op*tga),
         stt_aligned_numerator=dot(saligned,op*tga),
         vacuum_forbidden=dot(st.vac,op*st.vac),
         sst_forbidden=dot(st.sraw,op*st.sraw))
    end
    zg=abs(response.z_raw);cg=3/sqrt(20)
    traceg=response.ggg/(zg*cg)
    stt_raw=response.stt_raw_numerator/zg
    stt_aligned=response.stt_aligned_numerator/zg
    vals=(N=N,g=G,radius_squared=R2,int_eig_sha=INT_EIG_SHA,
          operator_sha=meta.operator_sha,vac_index=st.indexes[1],
          phi_index=st.indexes[2],TG_index=st.indexes[3],S_index=st.indexes[4],
          E_vac=st.energies[1],E_phi=st.energies[2],E_TG=st.energies[3],
          E_S=st.energies[4],P_TG=st.parity_tg,
          vac_phi_raw=anchor.vac_phi_raw,phi_S_raw=anchor.phi_s_raw,
          Z_TG_raw=response.z_raw,Z_TG=zg,GGG=response.ggg,
          CG_trace_G=cg,TTT_trace_G=traceg,
          TTT_isometric_G=sqrt(27/20)*traceg,
          STT_cross_G_Sraw=stt_raw,STT_cross_G_Saligned=stt_aligned,
          vacuum_QG_forbidden=response.vacuum_forbidden,
          S_QG_S_forbidden=response.sst_forbidden,
          term_error=error_terms,
          status="provisional_integer_component_wait_TF_half")
    csv=joinpath(out,"n11_integer_tensor.csv")
    save_csv(csv,vals)
    println("FINAL_SAVED $csv SHA=$(sha(csv))")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
