# Independent, contraction-only delta. Frozen Tcc code and old outputs are READ ONLY.
# julia --threads=256 targeted_kk.jl input_spec.toml results/N11
using LinearAlgebra, SHA, TOML, Printf, Dates

const GIB = 1024^3
required_lf(L) = L == 0 ? [1] : [L-1,L,L+1]
selected_ids(E,C,E0,alpha,dmax) = findall(i -> round(Int,C[i]) in (15,20) && alpha*(E[i]-E0)<=dmax+1e-10,eachindex(E))
function rss_bytes()
    Sys.islinux() || return 0
    for line in eachline("/proc/self/status")
        startswith(line,"VmRSS:") && return parse(Int,split(line)[2])*1024
    end
    0
end
function phase_parity(N,L,pseg)
    Int(pseg)*(isodd(N+L) ? -1 : 1)
end
function assert_budget(current,anticipated,limit,phase)
    current+anticipated<=limit || error("MEMORY_PREFLIGHT_STOP $phase: estimate=$(round((current+anticipated)/GIB,digits=2)) GiB > soft=$(round(limit/GIB,digits=2)); no expansion/eigensolve fallback")
end
function selftest()
    @assert required_lf(0)==[1] && required_lf(2)==[1,2,3]
    @assert sum(length(required_lf(L)) for L in 0:3)==10
    @assert phase_parity(11,0,1)==-1 && phase_parity(11,1,-1)==-1
    @assert selected_ids([5.,6.,7.],[15.,20.,14.],0.,1.,6.8)==[1,2]
    @assert selected_ids([6.9],[15.],0.,1.,6.8)==Int[]
    assert_budget(10,20,30,"fixture")
    caught=false
    try assert_budget(10,21,30,"fixture") catch; caught=true end
    @assert caught
    # Same calibrated two-candidate contraction used by the blind reader.
    A=[1. 2.;3. 4.];B=[-2. 1.;0. 3.];c=[.2,-.7];q=[.6,.8]
    @assert norm((c[1]*A+c[2]*B)*q-c[1]*(A*q)-c[2]*(B*q))<1e-12
    println("TARGETED_KK_HELPER_TESTS_PASS")
end

if ARGS==["--parse-only"]
    expression=Meta.parseall(read(@__FILE__,String))
    function checkparse(x)
        x isa Expr || return
        x.head in (:error,:incomplete) && error("Julia parse failure: $x")
        foreach(checkparse,x.args)
    end
    checkparse(expression);println("TARGETED_KK_PARSE_PASS");exit()
elseif ARGS==["--self-test"]
    selftest();exit()
end

length(ARGS)==2 || error("usage: targeted_kk.jl input_spec.toml NEW_OUTPUT_DIRECTORY")
const PACKAGE = realpath(@__DIR__)
const SPECFILE = realpath(ARGS[1])
const SPEC = TOML.parsefile(SPECFILE)
const INPUTS = joinpath(PACKAGE,"restored_inputs")
const SOURCE = get(ENV,"TCC_SOURCE_FILE","/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
isfile(SOURCE) || error("Frozen Tcc source not found")
get(ENV,"SLURM_JOB_ID","")!="" || error("Scientific contractions require the reviewed Slurm allocation")
Threads.nthreads()==Int(SPEC["workers"]) || error("Julia thread count differs from reviewed configuration")

# Check existence, sidecar and source identity before including the science code.
for entry in SPEC["windows"]
    p=joinpath(INPUTS,"windows","L$(entry["L"]).ckpt")
    isfile(joinpath(p,"payload.jls")) || error("RESTORE_REQUIRED: missing L$(entry["L"]), never solve it here")
    strip(read(joinpath(p,"sha256.txt"),String))==entry["sha256"] || error("Window sidecar changed")
end
segpath=joinpath(INPUTS,"segment.ckpt")
strip(read(joinpath(segpath,"sha256.txt"),String))==SPEC["segment_sha"] || error("Segment sidecar changed")
include(SOURCE)
using .Tcc
string(Tcc.TCC_VERSION)=="0.2.7" || error("Wrong Tcc release")
Tcc.tree_digest(dirname(SOURCE))==SPEC["scientific_code_tree_sha"] || error("Frozen source tree changed")
all(x->isdefined(Tcc,x),[:edge_arrays,:kk_terms,:kk_classify,:_checked_load,:_atomic_save,:window_gate]) || error("Missing frozen API")

function canonical_new(path)
    p=abspath(path);tail=String[]
    while !ispath(p)
        pushfirst!(tail,basename(p));q=dirname(p);q==p && error("Bad output root");p=q
    end
    normpath(joinpath(realpath(p),tail...))
end
const OUT = canonical_new(ARGS[2])
startswith(OUT,joinpath(PACKAGE,"results")*"/") || error("Outputs must be inside review-package/results/")
mkpath(OUT)
const ALLOCATED = parse(Int,ENV["SLURM_MEM_PER_NODE"])*1024^2
ALLOCATED==Int(SPEC["slurm_memory_mib"])*1024^2 || error("Allocation is not reviewed 300G")
const SOFT = floor(Int,ALLOCATED*SPEC["soft_memory_fraction"])
const OPERATOR_RESERVE = 128*GIB # conservative headroom, NOT a measured peak
const MEMLOG=joinpath(OUT,"memory_phases.tsv")
isfile(MEMLOG) || write(MEMLOG,"utc\tphase\trss_bytes\tanticipated_bytes\tsoft_limit_bytes\n")
function guard(phase;anticipated=0)
    GC.gc(true)
    rss=rss_bytes()
    open(io->println(io,Dates.format(now(UTC),dateformat"yyyy-mm-ddTHH:MM:SS"),'\t',phase,'\t',rss,'\t',anticipated,'\t',SOFT),MEMLOG,"a")
    println("MEMORY_CHECK ",phase," rss_GiB=",round(rss/GIB,digits=3)," anticipated_GiB=",round(anticipated/GIB,digits=3));flush(stdout)
    assert_budget(rss,anticipated,SOFT,phase)
end

function load_window(L)
    info=only(filter(w->w["L"]==L,SPEC["windows"]))
    # Loading one full payload may require deserialization overhead. It is
    # released before a second window is loaded; no window cache is retained.
    guard("before_load_L$L";anticipated=ceil(Int,1.25*info["payload_bytes"])+2*GIB)
    path=joinpath(INPUTS,"windows","L$L.ckpt")
    w=Tcc._checked_load(path) # streams SHA before deserializing; never trusts sidecar alone
    String(Tcc._ckpt_sha(path))==info["sha256"] || error("Window changed during read")
    w.g==SPEC["g"] && w.basis_sha==SPEC["segment_sha"] || error("N/g/basis mismatch")
    w.raw_dmax==SPEC["raw_dmax"] && w.dim==info["dim"] || error("Window contract mismatch")
    length(w.energy)==info["states"] && size(w.vectors)==(w.dim,length(w.energy)) || error("Window shape mismatch")
    w.frontier>SPEC["E0"]+SPEC["raw_dmax"]/SPEC["alpha"]+1e-4 || error("Insufficient saved frontier")
    Tcc.window_gate("reused L$L",w.energy,w.vectors;rh=w.rh,rc=w.rc,c2=w.c2)
    guard("loaded_L$L")
    w
end

function source_subset(L)
    w=load_window(L)
    ids=selected_ids(w.energy,w.c2,SPEC["E0"],SPEC["alpha"],SPEC["raw_dmax"])
    expected=filter(x->x["L"]==L,SPEC["sources"])
    ids==[x["index"] for x in expected] || error("Source IDs changed at L$L")
    for (i,s) in zip(ids,expected)
        abs(w.energy[i]-s["energy"])<=1e-9 || error("Source energy mismatch")
        abs(w.c2[i]-s["C2"])<=1e-5 && w.pseg[i]==s["pseg"] || error("C2/parity mismatch")
        phase_parity(11,L,w.pseg[i])==s["P"] || error("Physical parity mismatch")
        abs(norm(view(w.vectors,:,i))-1)<=1e-8 || error("Source vector norm mismatch")
    end
    # Only these tiny column copies survive this function. The full source
    # window does not remain live while a target window is loaded.
    (E=copy(w.energy[ids]),V=copy(w.vectors[:,ids]),C2=copy(w.c2[ids]),
     parity=zeros(Int,length(ids)),pseg=copy(w.pseg[ids]),ids=ids,rh=maximum(w.rh))
end

function write_metadata(path,data)
    isfile(path) && error("Refusing to overwrite $path")
    open(io->TOML.print(io,data),path,"w")
end

function main()
    binding=Dict("profile"=>SPEC["profile"],"spec_sha256"=>Tcc.file_digest(SPECFILE),
       "script_sha256"=>Tcc.file_digest(@__FILE__),"source_tree_sha256"=>Tcc.tree_digest(dirname(SOURCE)),
       "N"=>11,"g"=>SPEC["g"],"source_casimirs"=>[15,20],"source_Lmax"=>3,"target_Lmax"=>4,
       "source_count"=>7,"raw_dmax"=>6.8,"new_eigensolve"=>false,"OPE_computed"=>false,
       "allocated_bytes"=>ALLOCATED,"soft_limit_bytes"=>SOFT,"chunk"=>1)
    bp=joinpath(OUT,"input_binding.toml")
    isfile(bp) ? (TOML.parsefile(bp)==binding || error("Existing output binding mismatch")) : write_metadata(bp,binding)
    guard("before_segment";anticipated=4*GIB)
    seg=Tcc._checked_load(segpath)
    seg.N==11 || error("Wrong segment N")
    String(Tcc._ckpt_sha(segpath))==SPEC["segment_sha"] || error("Wrong segment payload")
    ss=[seg.space,seg.space]
    cs=Dict{Int,Any}()
    for L in 0:4
        guard("before_compspace_L$L";anticipated=8*GIB)
        cs[L]=Tcc.BuildCompSpace(ss,[22,0,2],2L)
        cs[L].dim==SPEC["windows"][L+1]["dim"] || error("Comp-space dimension changed")
    end
    # Generator-only library: no Hamiltonian/Casimir solve operators, Krylov
    # bases, parity re-solve or OPE operators are built.
    lib=Tcc.SegLibrary(builder=:tiled,tile_width=64,workers=Int(SPEC["workers"]),opmat_threads=8)
    guard("before_generator_terms";anticipated=OPERATOR_RESERVE)
    kt=Tcc.kk_terms(11;cache=joinpath(OUT,"operator_terms"))
    coeff=Float64.(SPEC["generator_coefficients"])
    run="/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N11"
    calibration=Tcc._checked_load(joinpath(run,"kk","calibration.ckpt"))
    String(Tcc._ckpt_sha(joinpath(run,"kk","calibration.ckpt")))==SPEC["calibration_sha"] || error("Calibration SHA changed")
    calibration.E0==SPEC["E0"] && calibration.alpha==SPEC["alpha"] && calibration.coefficients==coeff || error("Calibration values changed")
    coverage=Any[];export_edges=Any[];all_complete=true
    for li in 0:3
        S=source_subset(li);guard("source_subset_L$li")
        edges=Any[]
        for lf in required_lf(li)
            ep=joinpath(OUT,"kk","edges","L$(li)_L$(lf).ckpt")
            if isdir(ep)
                e=Tcc._checked_load(ep)
                e.input_binding==binding && e.source_ids==S.ids || error("Saved edge binding/IDs mismatch")
                println("TARGETED_EDGE_REUSE L$li->$lf");push!(edges,e)
                continue
            end
            t=load_window(lf)
            atol=max(1e-8,10*(S.rh+maximum(t.rh)))
            maximum(S.E)<t.frontier-atol || error("Target frontier does not guard sources")
            # Includes two action images, a source work vector and a very
            # conservative operator-build reserve. This is not a Krylov model.
            scratch=8*(2*cs[lf].dim+cs[li].dim)
            guard("before_edge_L$(li)_L$lf";anticipated=OPERATOR_RESERVE+scratch)
            A=Tcc.edge_arrays(lib,ss,cs[li],cs[lf],kt,2,S.V,t.vectors;workers=Int(SPEC["workers"]),chunk=1)
            mask=[abs(a-b)>1e-5 for a in t.c2,b in S.C2]
            ratios=[norm(M.*mask)/max(1,norm(M)) for M in A.overlaps]
            maximum(ratios)<=1e-6 || error("Generator C2 selection rule failed")
            e=(li=li,lf=lf,source_ids=S.ids,source_E=S.E,source_C2=S.C2,source_pseg=S.pseg,
               source_P=[phase_parity(11,li,x) for x in S.pseg],target_E=copy(t.energy),target_C2=copy(t.c2),
               target_pseg=copy(t.pseg),target_P=[phase_parity(11,lf,x) for x in t.pseg],
               overlaps=A.overlaps,image_gram=A.image_gram,energy_atol=atol,target_frontier=t.frontier,
               target_parities=[0],source_sha=SPEC["windows"][li+1]["sha256"],
               target_sha=SPEC["windows"][lf+1]["sha256"],input_binding=binding,
               c2_forbidden_relative_norms=ratios)
            Tcc._atomic_save(ep,e);push!(edges,e)
            t=nothing;A=nothing;GC.gc(true);guard("after_edge_L$(li)_L$lf")
            println("TARGETED_EDGE_PASS L$li->$lf sources=$(length(S.ids))");flush(stdout)
        end
        # Use the frozen completeness implementation, split by the inherited
        # segment parity. 0.25 is ONLY the legacy coverage-audit call; final
        # P/D labels belong to the frozen blind v0.5.0 workflow, not this job.
        for ps in unique(S.pseg)
            loc=findall(==(ps),S.pseg)
            sub=(E=S.E[loc],C2=S.C2[loc],parity=zeros(Int,length(loc)))
            es=[merge(e,(overlaps=[M[:,loc] for M in e.overlaps],image_gram=e.image_gram[:,:,loc])) for e in edges]
            for ch in Tcc.kk_classify(es,sub,li,coeff;threshold=.25)
                good=ch.status=="finite_saved_window_complete_K_action"
                all_complete &= good
                push!(coverage,(11,li,ch.C2,ps,phase_parity(11,li,ps),ch.status,
                      length(ch.source_ids),length(ch.excluded_ids),join(ch.missing_L,";")))
            end
        end
        for e in edges
            name="L$(e.li)_L$(e.lf)";edir=joinpath(OUT,"export");mkpath(edir)
            bin=joinpath(edir,name*".f64")
            buffer=IOBuffer()
            for M in e.overlaps;write(buffer,vec(M));end
            write(buffer,vec(e.image_gram));bytes=take!(buffer)
            expected_bin_sha=bytes2hex(sha256(bytes))
            if isfile(bin)
                open(io->bytes2hex(sha256(io)),bin)==expected_bin_sha || error("Existing portable edge is corrupt: $bin")
            else
                tmp,io=mktemp(edir)
                try
                    write(io,bytes);close(io);mv(tmp,bin)
                finally
                    isopen(io) && close(io)
                    isfile(tmp) && rm(tmp)
                end
            end
            push!(export_edges,Dict("name"=>name,"li"=>e.li,"lf"=>e.lf,"ns"=>length(e.source_E),
                 "nt"=>length(e.target_E),"parts"=>length(e.overlaps),"source_ids"=>e.source_ids,
                 "source_E"=>e.source_E,"source_C2"=>e.source_C2,"source_pseg"=>e.source_pseg,"source_P"=>e.source_P,
                 "target_E"=>e.target_E,"target_C2"=>e.target_C2,"target_pseg"=>e.target_pseg,"target_P"=>e.target_P,
                 "source_sha"=>e.source_sha,"target_sha"=>e.target_sha,"target_frontier"=>e.target_frontier,
                 "energy_atol"=>e.energy_atol,"bin"=>basename(bin),"bin_sha256"=>open(io->bytes2hex(sha256(io)),bin),
                 "layout"=>"column_major overlaps[1],overlaps[2],image_gram[parts,parts,ns]"))
        end
        S=nothing;edges=nothing;GC.gc(true);guard("released_L$li")
    end
    Tcc._csv(joinpath(OUT,"coverage.csv"),["N","L","C2","pseg","P","status","source_count","excluded_count","missing_L"],coverage)
    em=joinpath(OUT,"export","targeted_meta.toml")
    isfile(em) || write_metadata(em,Dict("profile"=>SPEC["profile"],"N"=>11,"g"=>SPEC["g"],
         "E0"=>SPEC["E0"],"alpha"=>SPEC["alpha"],"coefficients"=>coeff,"source_count"=>7,
         "raw_dmax"=>6.8,"edges"=>export_edges,"input_binding"=>binding,
         "classification_note"=>"Data-only delta; merge by raw state IDs with old sources before frozen blind v0.5.0 analysis"))
    all_complete || error("COVERAGE_INCOMPLETE: preserve status; no automatic expansion")
    status=joinpath(OUT,"COMPLETE.toml")
    isfile(status) || write_metadata(status,Dict("status"=>"TARGETED_KK_DATA_COMPLETE","source_count"=>7,
        "directed_edges"=>length(export_edges),"final_PD_computed"=>false,"new_eigensolve"=>false,
        "maxrss_bytes"=>Sys.maxrss(),"input_binding"=>binding))
    println("TARGETED_KK_ALL_PASS: 7 sources, 10 directed edges; final blind labels are a separate step")
end

main()
