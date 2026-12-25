include(joinpath(ARGS[1], "src", "Tcc.jl"))
using .Tcc, LinearAlgebra, TOML, SHA, Printf, DelimitedFiles, FuzzifiED
BLAS.set_num_threads(16)
out, prior, frozen = ARGS[2:4]
basis = "1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5"
g = 0.9753477137817606
strip(read(joinpath(frozen,"run.ckpt","sha256.txt"),String))=="3df36f5b44a20455875ad66504a65a50770adcbbfe7c2f4365f5d46ee754b3f2" || error("frozen run pin differs")
strip(read(joinpath(frozen,"segment_spaces.ckpt","sha256.txt"),String))==basis || error("basis pin differs")
function checked(p)
    Tcc._checked_load(p)
end
records = Dict{String,Any}()
energy = Dict{Tuple{Int,Int,Int},Vector{Float64}}()
count_old = 0; count_new = 0
pkgroot=dirname(pathof(FuzzifiED))
pkgfiles=sort([joinpath(d,n) for (d,_,ns) in walkdir(pkgroot) for n in ns if endswith(n,".jl")])
pkgsha=bytes2hex(sha256(join((replace(relpath(f,pkgroot),'\\'=>'/')*":"*open(io->bytes2hex(sha256(io)),f) for f in pkgfiles),"\n")))
pkgsha=="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1" || error("unaccepted physical package")
mkpath(joinpath(out,"gauge_maps"))
for a in 0:2, b in a:2, l in 0:2
    key = "s$(a)_s$(b)_L$l"
    dir = joinpath(out, "blocks", key)
    e = checked(joinpath(dir, "eig.ckpt"))
    r = checked(joinpath(dir, "result.ckpt"))
    o = checked(joinpath(prior, "blocks", key, "eig.ckpt"))
    f = checked(joinpath(frozen, "blocks", key, "eig.ckpt"))
    fr = checked(joinpath(frozen, "blocks", key, "result_h.ckpt"))
    e.N == 11 && e.g == g && e.basis_sha == basis || error("source identity $key")
    size(e.vectors, 2) == length(f.energy) == length(r.rows) || error("source count $key")
    all(isfinite, e.vectors) && all(isfinite, e.energy) && issorted(e.energy) || error("invalid source $key")
    [x.energy for x in r.rows]==e.energy || error("source rows/eigenvalues differ $key")
    all(isfinite(x.rh) && isfinite(x.rc) && x.rh>=0 && x.rc>=0 for x in r.rows) || error("invalid source diagnostics $key")
    de = maximum(abs.(e.energy - f.energy))
    unused=collect(eachindex(fr.rows)); dc=0.0
    for x in r.rows
        matches=[i for i in unused if abs(x.energy-fr.rows[i].energy)<=1e-7 && abs(x.c2-fr.rows[i].c2)<=1e-5]
        isempty(matches) && error("unmatched energy/C2 state $key")
        i=matches[argmin([abs(x.energy-fr.rows[j].energy) for j in matches])]
        dc=max(dc,abs(x.c2-fr.rows[i].c2)); deleteat!(unused,findfirst(==(i),unused))
    end
    orth = norm(e.vectors' * e.vectors - I)
    B=f.vectors' * e.vectors
    smin = minimum(svdvals(B))
    einter=norm(Diagonal(f.energy)*B-B*Diagonal(e.energy))
    cinter=norm(Diagonal([x.c2 for x in fr.rows])*B-B*Diagonal([x.c2 for x in r.rows]))
    einter<=1e-6 && cinter<=1e-5 || error("source H/C2 intertwining $key")
    writedlm(joinpath(out,"gauge_maps",key*".csv"),B,',')
    rh = maximum(x.rh for x in r.rows); rc = maximum(x.rc for x in r.rows)
    cnorm = maximum(abs(norm(view(e.vectors, :, j)) - 1) for j in axes(e.vectors, 2))
    de <= 1e-7 && dc <= 1e-5 && orth <= 1e-6 && smin >= 1-1e-5 || error("source E/C2/subspace $key: $de $dc $orth $smin")
    rh <= 1e-6 && rc <= 1e-6 && cnorm <= 1e-6 || error("source residual/norm $key")
    all(x.converged > 0 for x in r.rows) || error("source unconverged $key")
    # Exact byte hashes, not approximate fingerprints, attest that old columns survive.
    preserved = 0
    for j in eachindex(o.energy)
        oldsha = bytes2hex(sha256(reinterpret(UInt8, view(o.vectors, :, j))))
        ix = findall(==(o.energy[j]), e.energy)
        any(bytes2hex(sha256(reinterpret(UInt8, view(e.vectors, :, i))))==oldsha for i in ix) || error("old vector changed $key $j")
        preserved += 1
    end
    records[key] = Dict("states"=>length(e.energy), "old_columns_bit_preserved"=>preserved,
        "max_energy_difference"=>de, "max_C2_difference"=>dc, "orthogonality"=>orth,
        "min_subspace_singular_value"=>smin, "max_H_residual"=>rh, "max_C2_residual"=>rc,
        "max_norm_error"=>cnorm,"energy_intertwining"=>einter,"C2_intertwining"=>cinter,
        "gauge_map_sha"=>open(io->bytes2hex(sha256(io)),joinpath(out,"gauge_maps",key*".csv")),
        "source_sha"=>strip(read(joinpath(dir,"eig.ckpt","sha256.txt"),String)))
    energy[(a,b,l)] = e.energy
    global count_old += preserved
    global count_new += length(e.energy)
    println("SOURCE_GATE_PASS $key old=$preserved states=$(length(e.energy)) dE=$de dC=$dc smin=$smin"); flush(stdout)
    e=nothing; r=nothing; o=nothing; f=nothing; fr=nothing; GC.gc(true)
end
count_old == 720 && count_new == 739 || error("unexpected total")
# Import only completed J1 targets after checking current requirements and identity.
# Attempts and independent-check caches from the smaller source window are never imported.
imports = Dict{String,Any}()
for a in 0:2, b in a:2, l in 0:3
    key="s$(a)_s$(b)_L$l"; p=joinpath(prior,"targets",key*".ckpt")
    isdir(p) || continue
    t=checked(p)
    need=maximum(maximum(energy[(a,b,s)]) for s in 0:2 if l in (s==0 ? [1] : [s-1,s,s+1]))
    (t.N==11 && t.g==g && t.basis_sha==basis) || error("target identity $key")
    # Saved frontier must be beyond the new source energies. Unsafe imports are omitted.
    t.status in ("guarded_lowest_window","reused_run_window") || error("target status $key")
    fr=Tcc.sector_frontier(sort(t.energy),t.dim;guard=1e-5)
    (fr==t.frontier || abs(fr-t.frontier)<=1e-8) || error("saved target frontier $key")
    if fr <= need+1e-5
        imports[key]=Dict("imported"=>false,"reason"=>"old frontier too small","need"=>need)
        continue
    end
    maximum(t.rh;init=0.) <= 1e-6 && maximum(t.rc;init=0.) <= 1e-6 || error("target residual $key")
    norm(t.vectors'*t.vectors-I) <= 1e-6 || error("target orthogonality $key")
    all(==(0),t.parity) || error("target parity differs $key")
    if t.status=="guarded_lowest_window"
        hasproperty(t,:independent_min_singular_value) && t.independent_min_singular_value >= 1-1e-5 || error("missing independent target proof $key")
    end
    dst=joinpath(out,"targets",key*".ckpt"); mkpath(dirname(dst))
    ispath(dst) || cp(p,dst)
    strip(read(joinpath(dst,"sha256.txt"),String))==strip(read(joinpath(p,"sha256.txt"),String)) || error("target import SHA $key")
    imports[key]=Dict("imported"=>true,"need"=>need,"frontier"=>t.frontier,
        "producer_payload_sha"=>strip(read(joinpath(p,"sha256.txt"),String)))
    println("TARGET_IMPORT $key"); t=nothing; GC.gc(true)
end
open(io->TOML.print(io,Dict("status"=>"PASS","old_states"=>720,"new_states"=>739,
    "blocks"=>records,"target_imports"=>imports)),joinpath(out,"source_gate.toml"),"w")
println("SOURCE_GATE_ALL_PASS")
