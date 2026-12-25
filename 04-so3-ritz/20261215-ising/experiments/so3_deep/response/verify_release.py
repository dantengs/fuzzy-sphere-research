"""Post-seal authentication and independent readback of released raw quantities.
Every retained energy and the scalar cluster are verified again from matrices.
PASS checks publication fidelity, not physical state identification.
"""
import ast,csv,hashlib,io,json,math,os,re,stat,subprocess,sys,warnings,zipfile
from decimal import Decimal as D, localcontext
from functools import cache
from pathlib import Path
R=Path(__file__).resolve().parents[3]
B="experiments/so3_deep/"
C,P,A=B+"capped/",B+"response/","so3_deep/capped/"
CUT=(1e-8,1e-7,1e-9)
G="vacuum s j t DeltaS_J DeltaS_T ratio".split()
T=["transformed_"+k for k in G]
S="mean connected_sq connected r0_over_connected m weight multiplicity cluster_weight point".split()
BAD=set("NO_S NEGATIVE_CONNECTED NO_NORM NO_TRANSITION NONPOSITIVE VACUUM_CLUSTER S_CLUSTER".split())
def sha(x): return hashlib.sha256(x).hexdigest()
def canon(x): return json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def pretty(x): return (json.dumps(x,sort_keys=True,ensure_ascii=False,indent=2)+"\n").encode()
def parse(b):
    def unique(p):
        assert len(p)==len(dict(p))
        return dict(p)
    x=json.loads(b,object_pairs_hook=unique)
    canon(x)
    return x
def git(*a):
    return subprocess.check_output(["git","--no-replace-objects",*a],cwd=R,stderr=subprocess.DEVNULL,
        env=dict(os.environ,GIT_NO_LAZY_FETCH="1",GIT_OPTIONAL_LOCKS="0",GIT_TERMINAL_PROMPT="0"))
def disk(k):
    p=R
    for a in k.split("/"):
        assert re.fullmatch("[A-Za-z0-9_.-]+",a) and a not in (".","..")
        p=p/a
        s=p.lstat()
        assert not stat.S_ISLNK(s.st_mode) and not getattr(s,"st_file_attributes",0)&1024
    assert stat.S_ISREG(s.st_mode)
    return p.read_bytes()
@cache
def pin(k):
    b=disk(k)
    assert b==git("cat-file","blob",head+":"+k)
    return b
def pins(paths): return {k:sha(pin(k)) for k in paths}
def exact_files(base, names):
    # All path components are previously authenticated by disk().
    def walk(path, prefix=""):
        seen=set()
        with os.scandir(path) as entries:
            for entry in entries:
                info=entry.stat(follow_symlinks=False)
                assert not stat.S_ISLNK(info.st_mode) and not getattr(info,"st_file_attributes",0)&1024
                name=prefix+entry.name
                if stat.S_ISDIR(info.st_mode):
                    members=walk(entry.path,name+"/")
                    assert members
                    seen.update(members)
                else:
                    assert stat.S_ISREG(info.st_mode)
                    seen.add(name)
        return seen
    assert walk(R/base)==names

def load(p,anchors,ids):
    cap=p==C
    name,schema,lib,native=("capped","so3-cap","orbit.so","native3") if cap else ("response","so3-response","response.so","native1")
    ticket,title=("capped1" if cap else sys.argv[1]),name.capitalize()+"-results.zip"
    path,base=p+ticket+".json",f"scratch/so3_{name}/{ticket}/"
    rec=pin(path) if cap or git("ls-tree",head,"--",path) else disk(path)
    data=disk(base+title)
    assert sha(data)==parse(rec)["sha256"]
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert not z.comment and z.namelist()==sorted(set(z.namelist()))
        assert all(i.orig_filename==i.filename and i.compress_type==8 and not i.flag_bits for i in z.infolist())
        assert data.startswith(b"PK\x03\x04") and data[-22:-18]==b"PK\x05\x06"
        f={k:z.read(k) for k in z.namelist()}
    meta=f.pop("sources.json")
    assert rec==pretty(dict(schema="so3-publication-receipt/2",ticket=ticket,archive=title,
        sha256=sha(data),sources=sha(meta),count=len(f)+1))
    m=parse(meta)
    assert meta==pretty(dict(schema="so3-publication/2",sources=m["sources"],groups=m["groups"],files={k:sha(v) for k,v in f.items()}))
    plan=parse(pin(p+"plan.json"))
    st,mods=plan["stages"],plan["modules"]
    assert plan["schema"]==schema+"-plan/1" and len(st)==8
    copy={"plan.json","plan.md","reviews/physics.md",native+".json"}
    if cap: copy.add("design.md")
    core={k for v in mods.values() for k in v}|{p+k for k in copy|{"bundle.py","proof.py","campaign.py"}}
    fixed=core|{p+"build.py",B+"extension/large.py","experiments/so3_ritz_v1/lifecycle.py"}
    fixed.update("experiments/so3_mc/"+x for x in "blind.py n12/engine.py n12/batch.sh n12/bundle.py n12/dispatch.py scale/run.py".split())
    fixed.update(C+x for x in (["design.md","failures/native1.json"] if cap else ["design.md","native3.json","plan.json"]))
    pub=core|{B+"artifacts.py",C+"capped1.json",C+"reviews/verified-capped1.md",P+"publish_response.py",P+"verify_release.py",P+"build.py"}
    if cap:
        pub=core|{B+x for x in ("artifacts.py","block1.json","residual/residual1.json","scales/scales1.json")}
        pub.update(C+x for x in ("reviews/abi.json","reviews/native2.md","publish_capped.py","verify_release.py"))
        pub.update(A+x for x in ("THEORY.md","table.py","run.py","README.md"))
    else:
        pub.add(P+"replay_spectrum.py")
    names=copy|{"response.csv","adjacent.csv","comparison.csv","README.md"}
    assert all(f[k]==pin(p+k) for k in copy)
    build=parse(pin(p+native+".json"))
    assert build["ticket"]==native and build["identical_builds"]==2 and build["builder"]==sha(pin(p+"build.py"))
    assert build["inputs"]==pins([A+"orbit.cpp"]+([] if cap else [P+"response.cpp"]))
    assert set(build["images"])=={lib} and re.fullmatch("[0-9a-f]{64}",build["images"][lib])
    groups,items,raw,gate=[],[],{},None
    for letter,ns in zip("cdef",([3,4],[5,6],[7,8],[9,10,11,12])):
        prefix=("p" if cap else "v")+letter
        serial="2" if prefix=="vc" else "1"
        a,b=prefix+serial,prefix+"_check"+serial
        prod,rev=st[a],st[b]
        assert prod.get("gate")==rev.get("gate")==gate and rev["source"]==a
        gate=b
        (key,job),=rev["jobs"].items()
        case=job["cases"]
        assert case["sizes"]==ns and sorted(job["inputs"])==sorted(prod["jobs"])
        assert case["inputs"]=={k:v["cases"] for k,v in prod["jobs"].items()}
        proof,review="proofs/"+b+".json","reviews/"+b
        evidence={proof,review+".md",review+".json","records/"+a+".json","records/"+b+".json"}
        if cap: assert all(f["evidence/"+k]==pin(p+k) for k in evidence)
        pub.update(p+k for k in evidence)
        q,ok=parse(pin(p+proof)),parse(pin(p+review+".json"))
        assert ok["cleared"] is q["verified"] is True and ok["stage"]==q["stage"]==b
        assert ok["proof"]==sha(pin(p+proof)) and ok["review_sha256"]==sha(pin(p+review+".md"))
        assert q["sources"]==pins(fixed) and set(q["jobs"])==set(prod["jobs"])|{key}
        assert q["records"]=={s:sha(pin(p+"records/"+s+".json")) for s in (a,b)}
        inputs={}
        if not cap:
            tag="p"+letter+"_check1"
            pub.add(C+"proofs/"+tag+".json")
            assert rev["anchor"]==prod["anchor"]==tag and case["anchors"]==anchors[tag][0]
            inputs.update(anchors[tag][1])
        for s in (a,b):
            r=parse(pin(p+"records/"+s+".json"))
            assert r["stage"]==s and r["cluster"]=="ResearchCluster" and r["jobs"].keys()==st[s]["jobs"].keys()
            assert r["directory"]==build["remote"].rsplit("/",1)[0]+"/"+s
            for k,j in r["jobs"].items():
                ev,file=q["jobs"][k],"raw/"+k+".json"
                assert type(j["id"]) is int and j["id"]>0 and j["id"] not in ids and j["node"]
                ids.add(j["id"])
                assert [j[x] for x in ("state","exit_code","partition","cpus_per_task")]==["COMPLETED","0:0","normal","1"]
                assert ev["receipt"]==j["receipt"] and 0<ev["peak_kib"]<=st[s]["jobs"][k]["mem_gib"]*2**20
                assert 0<=ev["cpu_seconds"]<12660 and re.fullmatch("[0-9a-f]{40}",r["commit"])
                assert all(re.fullmatch("[0-9a-f]{64}",x) for x in (j["receipt"],j["freeze"],ev["runtime"],r["manifest"],r["archive"],r["source_tar"]))
                assert file not in names and ev["sha256"]==sha(f[file])
                names.add(file)
                doc=parse(f[file])
                if s==b: break
                inputs[k]=ev["sha256"]
                cfg=case["inputs"][k]
                leg,rows=cfg.get("leg",2),doc["rows"]
                meta0={Path(t).name:sha(pin(t)) for t in mods[cfg["kind"]] if Path(t).name!=prod["jobs"][k]["entry"]+".py"}
                if leg!=2: meta0.update(build["images"]|{native+".json":sha(pin(p+native+".json"))})
                assert doc==dict(schema=schema+"/1",label=k,case=cfg,meta=meta0,rows=rows)
                assert [(v["n"],v.get("sector")) for v in rows]==[(n,h) for n in cfg["sizes"] for h in cfg.get("sectors",[None])]
                for v in rows:
                    idx=v["n"],leg,v.get("sector")
                    assert idx not in raw and (leg==2 or v["leg"]==leg and v["library"]==meta0[lib] and "tail" in v)
                    raw[idx]=v
        if cap:
            streams={k:v for k,v in case["inputs"].items() if v["kind"]=="stream"}
            anchors[b]=streams,{k:inputs[k] for k in streams}
        batch=doc["assessments"]
        h=sha(canon(batch))
        assert h==q["calibration"] and [v["n"] for v in batch]==ns
        assert canon(doc)==canon(dict(schema=schema+"-audit/1",verified=True,inputs=inputs,sizes=ns,checks=case["checks"],calibration=h,assessments=batch))
        items.extend(batch)
        groups.append(dict(stage=b,sizes=ns,raw=key,calibration=h))
    assert m["groups"]==groups and m["sources"]==pins(pub)
    if not cap: assert set(f)==names
    assert disk(base+"sources.json")==meta and all(disk(base+k)==v for k,v in f.items())
    exact_files(base,set(f)|{title,"sources.json"})
    return f,items,raw
def join(a,b=0.):
    assert type(a) is type(b) is float and math.fsum((a,b))==a
    return D(a)+D(b)
def ld(x):
    # Round each reconstructed matrix operation to a 64-bit significand.
    if not x: return x
    u=D(2)**(math.frexp(x)[1]-64)
    if abs(x)<u*2**63: u/=2
    return round(x/u)*u
def near(x,y):
    if y is None: assert x is None
    else: assert type(x) in (float,int,D) and abs(D(x)-D(y))<=D("1e-6")*max(1,abs(D(y)))
def decode(v,fields,m):
    tail=v.get("tail")
    def flat(t,k):
        a=t[k]
        assert len(a)==m and (k=="lengths" or all(len(row)==m for row in a))
        return a if k=="lengths" else sum(a,[])
    return {k:list(map(join,flat(v,k),flat(tail,k))) if tail is not None else list(map(join,flat(v,k))) for k in ["lengths",*fields]}
def matrices(n,cap,raw,item,tests):
    w=8*((n-1)//2)
    data=[{k:decode(cap[n,l,k],"GBK",w if k=="S" else 8) for k in "SJT"} for l in (0,1)]
    legs,stats=[],{}
    def compare(a,b,k,name,tol=1e-9):
        pairs=list(zip(a[k],b[k],strict=True))
        if k=="lengths": assert all((x>D(1e-9))==(y>D(1e-9)) for x,y in pairs)
        d=max(abs(x-y) for x,y in pairs)
        e=max(abs(x-y)/max(1,abs(x),abs(y)) for x,y in pairs)
        v=item["tests"][name]
        assert e<D(tol) and v["count"]==len(pairs)
        for key,value in (("absolute",d),("scaled",e)):
            assert v[key]>=0 and math.isclose(v[key],float(value),rel_tol=1e-6,abs_tol=1e-25)
        stats[name]=[n,name,len(pairs),v["absolute"],v["scaled"]]
    for l in range(3 if n<=6 else 2):
        v=raw[n,l,None]
        a=decode(v,["G","A","A2","AD"] if l==1 else ["G","X","X2"],w)
        legs.append(a)
        if l<2:
            s=data[l]["S"]
            assert v["counts"][:2]==cap[n,l,"S"]["counts"][:2] and v["counts"][2:4]==[64,w]
            for k in ("G","lengths"): compare(a,s,k,k+str(l))
            if l:
                m=a["AD"]
                assert all(max(map(abs,a[k][:w]))<D(1e-9) for k in ("A","A2","AD"))
                a["X"]=[ld(x-y) for x,y in zip(a["A"],s["B"])]
                a["X2"]=[ld(ld(ld(x+y)-m[i])-m[i%w*w+i//w]) for i,(x,y) in enumerate(zip(a["A2"],s["K"]))]
            s.update(X=a["X"],Q=a["X2"])
            assert max(abs(x+y) for x,y in zip(s["X"][::w],s["B"][::w]))<D(1e-9) and abs(s["Q"][0]-s["K"][0])<D(1e-9)
        for i in range(l):
            for k in ("G","lengths","X","X2"): compare(legs[i],a,k,f"{i}{l}_{k}",2e-8 if l==2 else 1e-9)
    assert stats.keys()==item["tests"].keys()
    tests.extend(stats[k] for k in sorted(stats))
    return data
def gaps(e):
    o,*a=e["S"]
    s,j,t=a[0]-o if a else None,e["J"][0]-o,e["T"][0]-o
    valid=s is not None and s>0
    return dict(zip(G,[o,s,j,t,2*s/j if valid and j>0 else None,3*s/t if valid and t>0 else None,2*t/(3*j) if j>0 and t>0 else None]))
def rounded_contact(r,data):
    """Replay x86 extended precision for discrete decisions on the two columns."""
    w=len(data["lengths"])
    m=len(r[0]["coefficients"])
    def matrix(label):
        src=data[label]
        return [[ld(ld(src[w*i+j]+src[w*j+i])/2) for j in range(m)] for i in range(m)]
    g,x,q=map(matrix,("G","X","Q"))
    def dot(a,b):
        s=D(0)
        for i,j in zip(a,b,strict=True):
            s=ld(s+ld(i*j))
        return s
    def mv(a,v):
        return [dot(row,v) for row in a]
    def normalized(root):
        a=[ld(join(x,y)) for x,y in zip(root["coefficients"],root["low"],strict=True)]
        norm=ld(dot(mv(g,a),a).sqrt())
        assert norm>0
        return [ld(v/norm) for v in a]
    u=normalized(r[0])
    d=dot(mv(x,u),u)
    square=ld(dot(mv(q,u),u)-ld(d*d))
    b=float(ld(square.sqrt())) if square>=0 else None
    if len(r)==1: return d,square,b,None
    v=normalized(r[1])
    centered=[[ld(x[i][j]-ld(d*g[i][j])) for j in range(m)] for i in range(m)]
    amp=float(abs(dot(v,mv(centered,u))))
    return d,square,b,amp

def contact(n,c,r,form,raw,cluster):
    u=r[0]
    g=form("G",u,u)
    d=form("X",u,u)/g
    q=form("Q",u,u)/g-d*d
    b=q.sqrt() if q>=0 else None
    vacuum,counted,weight=cluster
    rd,rq,rb,rm=rounded_contact(r,raw)
    near(rd,d); near(rq,q); near(rb,b)
    good=rb is not None and rb>1e-12
    width=u["width"]
    flags=[x for x,y in zip(("NEGATIVE_CONNECTED","NO_NORM","NO_VACUUM_WIDTH"),(rq<0,not good,width is None)) if y]
    ratio=D(width)/b if good and width is not None else None
    m=w=point=None
    count=0
    if len(r)==1: flags.append("NO_S")
    else:
        v=r[1]
        m=abs(form("X",v,u)-d*form("G",v,u))/(g*form("G",v,v)).sqrt()
        gap=v["energy"]-u["energy"]
        near(rm,m)
        if rm<=1e-12: flags.append("NO_TRANSITION")
        if gap<=0: flags.append("NONPOSITIVE")
        if vacuum: flags.append("VACUUM_CLUSTER")
        else:
            count=counted
            assert count>=1
            if count>1: flags.append("S_CLUSTER")
            point=m*n*n/(D(2*math.pi*(n-1))**2*(2*n-1))
            if good:
                w=m*m/q
                x,total=c["weight"],c["cluster_weight"]
                near(total,weight)
                assert min(x,total)>=0 and math.isclose(x,c["m"]**2/c["connected_sq"],rel_tol=1e-6,abs_tol=1e-30)
                near(D(x).sqrt(),m/b)
                if max(x,total)>1+1e-6: flags.append("EXCESS_WEIGHT")
                if x>total+1e-6 or (count==1 and abs(x-total)>1e-6): flags.append("UNRESOLVED_WEIGHT")
                elif count==1: near(total,w)
    assert c["flags"]==flags and type(c["multiplicity"]) is int and c["multiplicity"]==count
    if w is None: assert c["cluster_weight"] is None and weight is None
    for k,y in zip(S[:6]+["point"],[d,q,b,ratio,m,w,point]): near(c[k],y)
def check(row,n,i,trial,base,data):
    cluster=replay(n,trial,i,row,data)
    old,flags={},[]
    assert set(row["all_energies"])==set(row["energies"])==set(row["fidelity"])==set("SJT")
    for k in "SJT":
        a=data[k]
        w=len(a["lengths"])
        step=trial["channels"][k][i]
        r,m,rank=step["roots"],w*(i+1)//8,step["rank"]
        assert step["depth"]==i+1 and step["cut"]==trial["cut"] and 0<rank==sum(x>trial["cut"]*step["metric"][-1] for x in step["metric"])
        assert len(step["metric"])==m and len(r)==min(rank,2 if k=="S" else 1)
        old[k]=[v["energy"] for v in r]
        flags.extend(k+"_"+x for x in step["flags"])
        z=row["energies"][k]
        all_z=row["all_energies"][k]
        assert len(all_z)==rank and sorted(all_z)==all_z and all(math.isfinite(x) for x in all_z)
        assert canon(z)==canon(all_z[:len(r)])
        assert len(z)==len(r) and z==sorted(z) and all(x<=y+1e-6*max(1,abs(y)) for x,y in zip(z,old[k]))
        def coeff(v): return list(map(join,v["coefficients"],v["low"]))
        def form(t,u,v):
            h,x,y=a[t],coeff(u),coeff(v)
            return sum(b*c*(h[w*p+j]+h[w*j+p]) for p,b in enumerate(x) for j,c in enumerate(y))/2
        for v in r:
            assert len(v["coefficients"])==len(v["low"])==m
            g,h,b=(form(t,v,v) for t in "GBK")
            e=join(*v["shift"])
            near(g,1); near(h,e); near(v["energy"],e+2*n-1)
            near(b-e*(2*h-e*g),join(v["width_sq"],v["width_sq_tail"]))
            assert v["width"]==(math.sqrt(v["width_sq"]) if v["width_sq"]>=0 else None)
        refs=base[k][7]["roots"]
        for j,x in enumerate(row["fidelity"][k]):
            v,y=r[j],refs[j]
            assert 0<=x<=1+1e-6
            near(x,form("G",v,y)**2/(form("G",v,v)*form("G",y,y)))
        assert len(row["fidelity"][k])==min(len(r),len(refs))
        if k=="S":
            assert row["contact"]["multiplicity"]<rank
            contact(n,row["contact"],r,form,a,cluster)
    x=gaps(old)
    flags.extend(t for t,k in zip(("S_GAP","J_SCALE","T_SCALE"),"sjt") if x[k] is None or x[k]<=0)
    x.update(flags=flags,n=n,depth=i+1,cut=trial["cut"])
    assert row["original"]==trial["estimates"][i]==x and row["filtered"]==gaps(row["energies"])
def changes(a,b,keys):
    def different(x,y): return x is not y if None in (x,y) else abs(x-y)>=1e-6*max(1,abs(x),abs(y))
    return [k for k in keys if different(a[k],b[k])]
def full_reader():
    # Only this independently authored source from the verified commit is loaded.
    import importlib.util
    key=P+"replay_spectrum.py"
    spec=importlib.util.spec_from_file_location("standalone_replay",R/key)
    mod=importlib.util.module_from_spec(spec)
    assert pin(key)==disk(key)
    # Execute authenticated source bytes only. Do not read bytecode caches.
    exec(compile(pin(key),str(R/key),"exec",dont_inherit=True),mod.__dict__)
    assert disk(key)==pin(key)
    return mod.replay

def main():
    global head,replay
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode): raise RuntimeError
    assert len(sys.argv)==2 and re.fullmatch("response[1-9][0-9]*",sys.argv[1])
    assert Path(__file__).resolve()==R/P/"verify_release.py"
    assert Path(git("rev-parse","--show-toplevel").decode().strip()).resolve()==R
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    head=git("rev-parse","HEAD").decode().strip()
    anchors,ids={},set()
    _,prior,cap=load(C,anchors,ids)
    f,items,raw=load(P,anchors,ids)
    replay=full_reader()
    hdr="N leg cut depth".split()+G+T+S+"overlap_0 overlap_S overlap_J overlap_T original_flags contact_flags study_digest_match original_difference probe_sensitivity".split()
    table,pairs,tests=[hdr],["Nlow Nhigh leg cut depth point_slope area_slope orbital_slope low_flags high_flags eligible".split()],["N entry count absolute scaled".split()]
    index,first,second={},[],[]
    for item,prev in zip(items,prior,strict=True):
        n=item["n"]
        assert item["explicit"] is (n<=6) and [x["leg"] for x in item["runs"]]==[0,1]
        assert prev["n"]==n and [x["leg"] for x in prev["runs"]]==[0,1]
        data=matrices(n,cap,raw,item,tests)
        for l,run in enumerate(item["runs"]):
            studies,ref=run["studies"],prev["runs"][l]["studies"]
            assert [v["cut"] for v in studies]==list(CUT) and len(run["rows"])==24
            assert run["study"]==sha(canon(studies)) and run["replay"]==dict(rows=24,pencils=72,contacts=24)
            exact=run["study"]==sha(canon(ref))
            for j,v in enumerate(run["rows"]):
                t,i=divmod(j,8)
                key=n,l,CUT[t],i+1
                assert (v["n"],l,v["cut"],v["depth"])==key and key not in index
                check(v,n,i,studies[t],studies[0]["channels"],data[l])
                a,b,c=v["original"],v["filtered"],v["contact"]
                old,base=ref[t]["estimates"][i],item["runs"][0]["rows"][i]
                delta=changes(a,old,G)+["flags"]*(a["flags"]!=old["flags"])
                sens=changes(c,base["contact"],S)+["transformed_"+k for k in changes(b,base["filtered"],G)]
                sens+=["flags"]*(c["flags"]!=base["contact"]["flags"])
                fid=[(v["fidelity"][k]+[None,None])[u] for k,u in zip("SSJT",(0,1,0,0))]
                x=[*key,*map(a.get,G),*map(b.get,G),*map(c.get,S),*fid,"|".join(a["flags"]),"|".join(c["flags"]),exact,"|".join(delta),"|".join(sens)]
                table.append(x)
                index[key]=dict(zip(hdr,x,strict=True))
                if n==3: continue
                low=index[n-1,l,CUT[t],i+1]
                flags=[z["contact_flags"] for z in (low,index[key])]
                ok=not any(BAD.intersection(y.split("|")) for y in flags)
                slopes=[None]*3
                if ok:
                    def slope(x,y,r): return -2*math.log(y/x)/math.log(r)
                    u,w,r=low["m"],c["m"],(n-1)/(n-2)
                    assert min(u,w,low["connected"],c["connected"])>1e-12
                    slopes=[slope(low["point"],c["point"],r),slope(u/(n-2),w/(n-1),r),slope(u/(n-1),w/n,n/(n-1))]
                pairs.append([n-1,*key,*slopes,*flags,ok])
                if l==t==0 and i==7: adj=slopes
        def fmt(x,d=7): return "—" if x is None else format(float(x),f".{d}g")
        y=index[n,0,CUT[0],8]
        first.append([n,*[fmt(y[k]) for k in "m connected weight cluster_weight r0_over_connected".split()],fmt(index[n,0,CUT[0],7]["overlap_S"]),y["contact_flags"].replace("|",", ") or "—"])
        second.append([n,*[fmt(y[k]) for k in (G[4],T[4],G[5],T[5])],*[fmt(v,6) for v in (adj if n>3 else [None]*3)]])
    assert len(table)==481 and len(pairs)==433 and len(tests)==113
    for k,rows in zip(("response","adjacent","comparison"),(table,pairs,tests)):
        out=io.StringIO(newline="")
        csv.writer(out,lineterminator="\n").writerows(rows)
        assert f[k+".csv"]==out.getvalue().encode("utf-8-sig")
    fn,=[v for v in ast.parse(pin(P+"publish_response.py")).body if isinstance(v,ast.FunctionDef) and v.name=="report"]
    lines,=[v.value.elts for v in fn.body if isinstance(v,ast.Assign) and v.targets[0].id=="lines"]
    def render(a):
        if isinstance(a,ast.Constant): return a.value
        assert a.func.id=="markdown"
        return "\n".join("| "+" | ".join(map(str,r))+" |" for r in [ast.literal_eval(a.args[0]),["---:"]*8,*{"first":first,"second":second}[a.args[1].id]])
    assert f["README.md"]==("\n\n".join(map(render,lines))+"\n").encode() and head==git("rev-parse","HEAD").decode().strip()
    return len(ids)
if __name__=="__main__":
    try:
        with localcontext() as ctx:
            ctx.prec=192
            warnings.simplefilter("error")
            jobs=main()
    except BaseException as exc:
        tb,lines=exc.__traceback__,[]
        while tb:
            if tb.tb_frame.f_globals is globals(): lines.append(tb.tb_lineno)
            elif tb.tb_frame.f_globals.get("__name__")=="standalone_replay": lines.append("replay"+str(tb.tb_lineno))
            tb=tb.tb_next
        print("BLOCKED",type(exc).__name__,*lines)
        raise SystemExit(1) from None
    print("PASS archives=2 groups=4 rows=480 adjacent=432 comparisons=112 spectra=1440 jobs="+str(jobs))
