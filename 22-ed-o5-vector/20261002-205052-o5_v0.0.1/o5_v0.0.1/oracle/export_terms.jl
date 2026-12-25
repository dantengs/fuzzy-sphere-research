# Run using the repository project and its existing depot; installs nothing.
# Terms are exported straight from O5Vector.model_terms, not rederived here.
using O5Vector, SHA
const F = O5Vector.FuzzifiED

jsonstr(s) = "\"" * replace(string(s), '\\' => "\\\\", '"' => "\\\"", '\n' => "\\n", '\r' => "\\r") * "\""
jsonarr(xs) = "[" * join(xs, ",") * "]"
function write_terms(io, ts)
    print(io, "[")
    for (i,t) in enumerate(ts)
        i > 1 && print(io, ",")
        # Original cstr ordering and 1-based indices intentionally retained.
        print(io, "[", real(t.coeff), ",", imag(t.coeff), ",", jsonarr(t.cstr), "]")
    end
    print(io, "]")
end
function export_model(n, outdir)
    ts = O5Vector.model_terms(n)
    path = joinpath(outdir, "terms_n$(n).json")
    open(path, "w") do io
        print(io, "{\"schema\":1,\"Norb\":", n, ",\"Nf\":6,\"R2\":", n,
              ",\"hamiltonian\":\"density - U1 * gradient + h1 * field\",",
              "\"mode_order\":\"orbital-major; m ascending; +e1,-e1,+e2,-e2,0,scalar\",",
              "\"cstr\":\"left-to-right [p,index]; creation p=1, annihilation p=0; indices 1-based\",",
              "\"model_source_sha256\":", jsonstr(bytes2hex(sha256(read(pathof(O5Vector))))),
              ",\"fuzzified_version\":", jsonstr(string(pkgversion(F))), ",\"terms\":{")
        for (i,label) in enumerate((:density,:gradient,:field,:L2,:C2))
            i > 1 && print(io, ",")
            print(io, jsonstr(label), ":")
            write_terms(io, getproperty(ts,label))
        end
        print(io, "}}\n")
    end
    println(path, " ", [(k,length(getproperty(ts,k))) for k in (:density,:gradient,:field,:L2,:C2)])
    return ts
end

# Full Ne=1,2 reference columns at N=3 only. These bounded spaces contain
# every independent one/two-body matrix element. No large parent matrix.
function export_native_columns(n, ts, outdir)
    n == 3 || error("Native-column oracle is deliberately restricted to N=3")
    for ne in (1,2)
        cfs = F.Confs(6n,[ne],[F.GetNeQNDiag(6n)];num_th=1,disp_std=false)
        bs = F.Basis(cfs)
        open(joinpath(outdir,"native_n$(n)_ne$(ne).json"),"w") do io
            print(io,"{\"Norb\":",n,",\"Ne\":",ne,",\"masks\":",jsonarr(cfs.conf),",\"columns\":{")
            for (k,label) in enumerate((:density,:gradient,:field,:L2,:C2))
                k > 1 && print(io,",")
                print(io,jsonstr(label),":[")
                op = F.Operator(bs,bs,getproperty(ts,label);red_q=0,sym_q=0)
                for j in 1:bs.dim
                    j > 1 && print(io,",")
                    v=zeros(ComplexF64,bs.dim); v[j]=1
                    w=*(op,v;num_th=1,disp_std=false)
                    print(io,"[")
                    first=true
                    for i in eachindex(w)
                        abs(w[i]) < 1e-14 && continue
                        first || print(io,","); first=false
                        print(io,"[",cfs.conf[i],",",real(w[i]),",",imag(w[i]),"]")
                    end
                    print(io,"]")
                end
                print(io,"]")
            end
            print(io,"}}\n")
        end
        println("native oracle n=",n," ne=",ne," dimension=",bs.dim)
    end
end

outdir = @__DIR__
ns = isempty(ARGS) ? [3,4,6] : parse.(Int,ARGS)
for n in ns
    ts=export_model(n,outdir)
    n == 3 && export_native_columns(n,ts,outdir)
end
