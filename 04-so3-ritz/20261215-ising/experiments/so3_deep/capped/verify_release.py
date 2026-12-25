"""Independent capped publication checker. Use python -I -B verify_release.py capped1.
Authored from source only, without data inspection or execution. Branch verification
during authorship relied on the dispatcher. Trust HEAD and committed approvals for
sealed jobs, generalized eigen-replay and prior ZIP receipts. PASS means faithful
publication, including adverse diagnostics and missing entries.
"""
import ast, contextlib, csv, hashlib, io, json, math, os, re, stat, subprocess, sys, warnings, zipfile
from decimal import Decimal as D, localcontext
from pathlib import Path

R = Path(__file__).resolve().parents[3]
B, P, A = "experiments/so3_deep/", "experiments/so3_deep/capped/", "so3_deep/capped/"
OLD = [("block1","deep","estimates.csv"),("residual1","residual","residuals.csv"),("scales1","scales","scales.csv")]
PRIOR = [B+("" if loc=="deep" else loc+"/")+t+".json" for t,loc,_ in OLD]
WAVES = [("p"+k+"1","p"+k+"_check1",ns) for k,ns in zip("cdef",([3,4],[5,6],[7,8],[9,10,11,12]))]
FIELDS, CUTS, RATIOS = ("lengths","G","B","K"), (1e-8,1e-7,1e-9), ("DeltaS_J","DeltaS_T","ratio")
def sha(b): return hashlib.sha256(b).hexdigest()
def canon(x): return json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def pretty(x): return (json.dumps(x,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+"\n").encode()
def same(a,b): assert canon(a)==canon(b)
def keys(x,s): assert type(x) is dict and set(x)==set(s.split())
def parse(b):
    def unique(pairs):
        assert len(dict(pairs))==len(pairs)
        return dict(pairs)
    x=json.loads(b.decode(),object_pairs_hook=unique)
    canon(x)
    return x
def git(*args):
    return subprocess.check_output(["git","--no-replace-objects",*args],cwd=R,stderr=subprocess.DEVNULL,
        env=dict(os.environ,GIT_NO_LAZY_FETCH="1",GIT_OPTIONAL_LOCKS="0",GIT_TERMINAL_PROMPT="0"))
def local(name,folder=False):
    p=R
    for part in name.split("/"):
        assert re.fullmatch("[a-zA-Z0-9_.-]+",part) and part not in (".","..")
        p=p/part
        st=p.lstat()
        assert not stat.S_ISLNK(st.st_mode) and not getattr(st,"st_file_attributes",0)&1024
    assert stat.S_ISDIR(st.st_mode) if folder else stat.S_ISREG(st.st_mode)
    return p if folder else p.read_bytes()
def tree(prefix,names):
    assert {x.name for x in local(prefix,True).iterdir()}=={p.split("/")[0] for p in names}
    for sub in {p.split("/")[0] for p in names if "/" in p}:
        tree(prefix+"/"+sub,{p[len(sub)+1:] for p in names if p.startswith(sub+"/")})
def archive(ticket,loc,receipt,names):
    title,base=ticket[:-1].capitalize()+"-results.zip","scratch/so3_"+loc+"/"+ticket
    names=names|{"sources.json"}
    if loc=="capped": tree(base,names|{title})
    data=local(base+"/"+title)
    rec=parse(receipt)
    assert rec["sha256"]==sha(data) and data.startswith(b"PK\x03\x04") and data[-22:-18]==b"PK\x05\x06"
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert not z.comment and z.namelist()==sorted(names)
        files,cursor={},0
        for i in z.infolist():
            assert i.filename==i.orig_filename and not (i.extra or i.comment or i.flag_bits)
            assert i.external_attr==0o100644<<16 and i.compress_type==zipfile.ZIP_DEFLATED and i.create_system==3
            assert i.header_offset==cursor and i.date_time==(1980,1,1,0,0,0)
            cursor+=30+len(i.filename)+i.compress_size
            files[i.filename]=z.read(i)
            if loc=="capped": assert files[i.filename]==local(base+"/"+i.filename)
        assert cursor==z.start_dir and len(data)==cursor+sum(46+len(k) for k in names)+22
    meta=files.pop("sources.json")
    assert receipt==pretty(dict(schema="so3-publication-receipt/2",ticket=ticket,archive=title,sha256=sha(data),sources=sha(meta),count=len(names)))
    m=parse(meta)
    keys(m,"schema sources files groups")
    assert meta==pretty(m) and m["schema"]=="so3-publication/2" and m["files"]=={k:sha(v) for k,v in files.items()}
    return files,m

def load():
    head=git("rev-parse","HEAD").decode().strip()
    assert Path(git("rev-parse","--show-toplevel").decode().strip()).resolve()==R
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    def pinned(p):
        x=local(p)
        assert x==git("cat-file","blob",head+":"+p)
        return x
    plan=parse(pinned(P+"plan.json"))
    stages=plan["stages"]
    assert plan["schema"]=="so3-cap-plan/1" and list(stages)==[s for a,b,_ in WAVES for s in (a,b)]
    mods={P+x for x in "cap_worker.py explicit.py charges.py cap_audit.py reconstruct.py".split()}|{A+"orbit.cpp",A+"spectrum.py","so3_deep/validation/neutral.py"}
    assert mods=={s for v in plan["modules"].values() for s in v}
    core=mods|{P+x for x in "plan.md plan.json design.md native3.json reviews/physics.md campaign.py bundle.py proof.py".split()}
    fixed=core|{P+"build.py",P+"failures/native1.json",B+"extension/large.py","experiments/so3_ritz_v1/lifecycle.py"}
    fixed.update("experiments/so3_mc/"+p for p in "blind.py scale/run.py n12/engine.py n12/batch.sh n12/bundle.py n12/dispatch.py".split())
    evidence={f"records/{s}.json" for s in stages}|{f"{d}/{b}.{e}" for _,b,_ in WAVES for d,e in (("proofs","json"),("reviews","md"),("reviews","json"))}
    pub=core|set(PRIOR)|{B+"artifacts.py"}|{P+s for s in evidence|set("reviews/abi.json reviews/native2.md publish_capped.py verify_release.py".split())}
    pub.update(A+s for s in "THEORY.md table.py run.py README.md".split())
    src={p:pinned(p) for p in pub|fixed}
    copy={"evidence/"+k:P+k for k in evidence}
    copy.update({k:P+k for k in "plan.md plan.json design.md native3.json reviews/physics.md reviews/native2.md".split()})
    copy["THEORY.md"]=A+"THEORY.md"
    labels=[k for st in stages.values() for k in st["jobs"]]
    assert len(labels)==len(set(labels)) and all(re.fullmatch("[a-z][a-z0-9_]*",k) for k in labels)
    names=set(copy)|{"raw/"+k+".json" for k in labels}|{"earlier/"+t for _,_,t in OLD}
    names.update("README.md dimensions.csv alternate.csv comparisons.csv sensitivity.csv depth2.csv gaps.csv".split())
    receipt=P+"capped1.json"
    data=pinned(receipt) if git("ls-tree",head,"--",receipt) else local(receipt)
    f,m=archive("capped1","capped",data,names)
    assert all(f[k]==src[p] for k,p in copy.items()) and m["sources"]=={p:sha(src[p]) for p in pub}
    for (t,loc,name),p,jobs in zip(OLD,PRIOR,("bsp bsa bmp bma blp9 blp11 blp12 bla","rsverify rmverify rlverify","usverify umverify ulverify")):
        extra="block.md calibrations.json block.pdf block.png block-points.json" if loc=="deep" else "report.md plan.md"
        old,_=archive(t,loc,src[p],{name,*extra.split()}|{"raw/"+k+".json" for k in jobs.split()})
        assert old[name]==f["earlier/"+name]
    items,raw=authenticate(stages,src,{p:sha(src[p]) for p in fixed},f,m)
    assert git("rev-parse","HEAD").decode().strip()==head
    return f,items,raw,src[P+"publish_capped.py"]

def authenticate(stages,src,pins,f,m):
    items,raw,groups,ids,gate=[],{},[],set(),None
    build=parse(src[P+"native3.json"])
    lib=build["images"]["orbit.so"]
    assert build["schema"]=="so3-native/1" and build["ticket"]=="native3" and build["identical_builds"]==2
    assert build["builder"]==pins[P+"build.py"] and build["inputs"]=={A+"orbit.cpp":pins[A+"orbit.cpp"]} and re.fullmatch("[a-f0-9]{64}",lib)
    for a,b,ns in WAVES:
        prod,rev=stages[a],stages[b]
        assert prod.get("gate")==rev.get("gate")==gate and rev["source"]==a
        gate=b
        (key,job),=rev["jobs"].items()
        case=job["cases"]
        assert job["entry"]=="cap_audit" and sorted(job["inputs"])==sorted(prod["jobs"]) and case["sizes"]==ns
        assert case["checks"]=="analytic counts deflation energy explicit frames legs metric nesting norm ratio residual signed stencil".split()
        same(case["inputs"],{k:j["cases"] for k,j in prod["jobs"].items()})
        proof=src[P+"proofs/"+b+".json"]
        q,ok=parse(proof),parse(src[P+"reviews/"+b+".json"])
        assert q["stage"]==ok["stage"]==b and ok["cleared"] is q["verified"] is True and q["sources"]==pins
        assert ok["proof"]==sha(proof) and ok["review_sha256"]==sha(src[P+"reviews/"+b+".md"])
        assert set(q["jobs"])==set(prod["jobs"])|{key} and set(q["records"])=={a,b}
        inputs={}
        for stage in (a,b):
            data=src[P+"records/"+stage+".json"]
            r=parse(data)
            assert sha(data)==q["records"][stage] and r["stage"]==stage and r["cluster"]=="ResearchCluster"
            assert r["directory"]==build["remote"].rsplit("/",1)[0]+"/"+stage and set(r["jobs"])==set(stages[stage]["jobs"])
            assert re.fullmatch("[a-f0-9]{40}",r["commit"]) and all(re.fullmatch("[a-f0-9]{64}",r[x]) for x in ("manifest","archive","source_tar"))
            for k,j in r["jobs"].items():
                ev,d=q["jobs"][k],f["raw/"+k+".json"]
                keys(ev,"sha256 receipt runtime peak_kib cpu_seconds")
                assert type(j["id"]) is int and j["id"]>0 and j["id"] not in ids and j["node"]
                ids.add(j["id"])
                assert [j[x] for x in ("state","exit_code","partition","cpus_per_task")]==["COMPLETED","0:0","normal","1"]
                assert sha(d)==ev["sha256"] and j["receipt"]==ev["receipt"] and all(re.fullmatch("[a-f0-9]{64}",x) for x in (j["receipt"],j["freeze"],ev["runtime"]))
                assert 0<ev["peak_kib"]<=stages[stage]["jobs"][k]["mem_gib"]*2**20 and 0<=ev["cpu_seconds"]<12660
                doc=parse(d)
                assert d==(json.dumps(doc,sort_keys=True)+"\n").encode()
                if k==key:
                    rows=doc["assessments"]
                    assert [v["n"] for v in rows]==ns and sha(canon(rows))==q["calibration"]
                    same(doc,dict(schema="so3-cap-audit/1",verified=True,checks=case["checks"],sizes=ns,inputs=inputs,calibration=q["calibration"],assessments=rows))
                    items.extend(rows)
                    groups.append(dict(stage=b,sizes=ns,raw=k,calibration=q["calibration"]))
                    continue
                inputs[k]=sha(d)
                cfg=case["inputs"][k]
                leg=cfg.get("leg","explicit")
                assert prod["jobs"][k]["entry"]=="cap_worker" and cfg["kind"]==("explicit" if leg=="explicit" else "stream")
                paths=[P+"explicit.py",P+"charges.py","so3_deep/validation/neutral.py"] if leg=="explicit" else [A+"orbit.cpp",P+"native3.json",A+"spectrum.py"]
                meta={Path(p).name:pins[p] for p in paths}
                if leg!="explicit": meta["orbit.so"]=lib
                same(doc,dict(schema="so3-cap/1",case=cfg,label=k,meta=meta,rows=doc["rows"]))
                same([[v["n"],v["sector"]] for v in doc["rows"]],[[n,s] for n in cfg["sizes"] for s in cfg["sectors"]])
                for v in doc["rows"]:
                    idx=v["n"],v["sector"],leg
                    assert idx not in raw and (leg=="explicit" or (v["leg"]==leg and v["library"]==lib))
                    raw[idx]=v
    same(m["groups"],groups)
    assert set(raw)=={(n,s,l) for n in range(3,13) for s in "SJT" for l in ([0,1,"explicit"] if n<=6 else [0,1])}
    return items,raw

def join(x,y=0.):
    assert type(x) is type(y) is float and math.fsum((x,y))==x and abs(y)<=1e-15*max(1.,abs(x))
    return D(x)+D(y)
def decode(x,m):
    native="leg" in x
    keys(x,"n sector lengths G B K"+(" leg counts library tail" if native else ""))
    if native:
        assert set(x["tail"])==set(FIELDS) and len(x["counts"])==6 and all(type(t) is int and t>0 for t in x["counts"])
        assert x["counts"][3]>=64 and x["counts"][4]>=x["counts"][0]
    def flat(doc,k):
        z=doc[k]
        assert len(z)==m and (k=="lengths" or all(len(r)==m for r in z))
        return z if k=="lengths" else [v for row in z for v in row]
    return {k:list(map(join,flat(x,k),flat(x["tail"],k))) if native else list(map(join,flat(x,k))) for k in FIELDS}
def compare(item,raw,test):
    n=item["n"]
    data={}
    assert set(item["comparisons"])==set("SJT")
    for s in "SJT":
        m=8*((n-1)//2 if s=="S" else 1)
        assert raw[n,s,0]["counts"][:2]==raw[n,s,1]["counts"][:2]
        legs={l:decode(v,m) for (i,k,l),v in raw.items() if (i,k)==(n,s)}
        data[s]=legs
        methods={"stencil":(0,1)}
        if n<=6: methods.update(complete=(0,"explicit"),other_complete=(1,"explicit"))
        stats=item["comparisons"][s]
        assert set(stats)==set(methods)
        for name,(i,j) in sorted(methods.items()):
            assert set(stats[name])==set(FIELDS)
            for k in FIELDS:
                a,b=legs[i][k],legs[j][k]
                if k=="lengths": assert all((x>D(1e-9))==(y>D(1e-9)) for x,y in zip(a,b))
                diff=[abs(x-y) for x,y in zip(a,b)]
                peak=max(d/max(1,abs(x),abs(y)) for d,x,y in zip(diff,a,b))
                v=stats[name][k]
                keys(v,"absolute scaled count")
                assert peak<D(1e-9 if j==1 else 2e-8) and v["count"]==len(a)
                assert all(math.isclose(v[t],float(z),rel_tol=1e-13) for t,z in (("scaled",peak),("absolute",max(diff))))
                test.append([n,s,name,k,len(a),v["absolute"],v["scaled"]])
    return data
def near(x,y): assert abs(x-y)<=D("1e-6")*max(1,abs(y))
def step(v,n,s,d,cut,mats,prev,bits):
    keys(v,"depth rank cut metric roots flags")
    m=len(mats["lengths"])
    b=m*d//8
    lam,roots=v["metric"],v["roots"]
    assert v["depth"]==d and v["cut"]==cut and len(lam)==b and lam==sorted(lam) and lam[-1]>0
    near(sum(map(D,lam)),sum(mats["G"][i*m+i] for i in range(b)))
    limit=cut*lam[-1]
    rank=sum(t>limit for t in lam)
    want=2 if s=="S" else 1
    assert type(v["rank"]) is int and 0<rank==v["rank"] and len(roots)==min(want,rank)
    assert [r["energy"] for r in roots]==sorted(r["energy"] for r in roots)
    flags=["METRIC_EDGE"] if min(abs(x-limit) for x in lam)<=.01*limit else []
    if rank<want: flags.append("MISSING")
    cols=[]
    def form(k,x,y):
        a=mats[k]
        return sum(u*w*a[m*i+j] for i,u in enumerate(x) for j,w in enumerate(y))
    for i,r in enumerate(roots):
        keys(r,"energy width_sq width galerkin coefficients low shift width_sq_tail mantissa")
        assert r["mantissa"]+1==bits and len(r["coefficients"])==len(r["low"])==b and len(r["shift"])==2
        c=list(map(join,r["coefficients"],r["low"]))
        g,h,k=(form(t,c,c) for t in "GBK")
        e=join(*r["shift"])
        var=join(r["width_sq"],r["width_sq_tail"])
        for actual,expected in ((g,1),(h,e),(h/g,e),(k-e*(2*h-e*g),var)): near(actual,expected)
        assert abs(D(r["energy"])-(e+2*n-1))<=D("1e-14")*max(1,abs(D(r["energy"])))
        for u in cols: near((form("G",c,u)+form("G",u,c))/2,0)
        cols.append(c)
        assert r["galerkin"]>=0
        if r["galerkin"]>1e-7: flags.append(f"GALERKIN_{i}")
        w=r["width_sq"]
        same(r["width"],None if w<0 else math.sqrt(w))
        if w<0: flags.append(("NEGATIVE_K_" if w< -1e-7 else "ROUNDING_K_")+str(i))
        if i<len(prev) and r["energy"]>prev[i]["energy"]+1e-7: flags.append(f"NONNESTED_{i}")
    assert flags==v["flags"]
    return [s+"_"+x for x in flags]
def derive(n,d,cut,steps,flags,table):
    rr=[steps[k]["roots"][i] if i<len(steps[k]["roots"]) else {} for k,i in zip("SSJT",(0,1,0,0))]
    vac=rr[0]["energy"]
    s,j,t=[r["energy"]-vac if r else None for r in rr[1:]]
    valid=s is not None and s>0
    flags.extend(x for x,bad in zip(("S_GAP","J_SCALE","T_SCALE"),(not valid,j<=0,t<=0)) if bad)
    ratios=[2*s/j if valid and j>0 else None,3*s/t if valid and t>0 else None,2*t/(3*j) if min(t,j)>0 else None]
    widths=[r["width"]/g if r.get("width") is not None and g and g>0 else None for r,g in zip(rr,(s,s,j,t))]
    table.append([n,d,cut,vac,s,j,t,*ratios,*[steps[k]["rank"] for k in "SJT"],*[r.get("width_sq") for r in rr],*widths,"|".join(flags)])
    return dict(n=n,depth=d,cut=cut,vacuum=vac,s=s,j=j,t=t,flags=flags,**dict(zip(RATIOS,ratios)))

def sensitivity(trials,i):
    def changed(x,y):
        if x is None or y is None: return x is not y
        return abs(x-y)>=1e-6*max(1.,abs(x),abs(y))
    base,out=trials[0],[]
    for a,v in enumerate(trials[1:],1):
        prefix=f"leg{a//3}_cut{a%3}_"
        for s in "SJT":
            x,y=[t["channels"][s][i] for t in (base,v)]
            if x["rank"]!=y["rank"]: out.append(prefix+s+"_RANK")
            for j,(p,q) in enumerate(zip(x["roots"],y["roots"])):
                out.extend(prefix+s+str(j)+"_"+k for k in ("energy","width_sq") if changed(p[k],q[k]))
        out.extend(prefix+k for k in RATIOS if changed(base["estimates"][i][k],v["estimates"][i][k]))
    return out
def depth(n,leg,t,prior,rows):
    block,res,scale=prior
    def add(key,k,x,old,tol):
        diff=lim=None
        status="PRIOR_MISSING" if old=="" else "NEW_MISSING"
        if old!="" and x is not None:
            assert math.isfinite(float(old))
            diff,lim=x-float(old),tol*max(1.,abs(float(old)))
            status="OK" if abs(diff)<=lim else "MISMATCH"
        rows.append([n,leg,key,k,x,old,diff,lim,status])
    for k,i in zip("SSJT",(0,1,0,0)):
        roots=t["channels"][k][1]["roots"]
        r=roots[i] if i<len(roots) else {}
        old,=[p for p in (res if k=="S" else scale) if int(p["N"])==n and p["index"]==str(i) and (p["space"]=="shared2" if k=="S" else p["channel"]==k)]
        add(k+str(i),"E",r.get("energy"),old["E"],1e-7)
        add(k+str(i),"r2",r.get("width_sq"),old["r2"],1e-6)
    row,=[p for p in block if int(p["N"])==n and p["space"]=="shared2"]
    for k in ("vacuum","s","j","t","DeltaS_J","DeltaS_T"):
        add("shared",k,t["estimates"][1][k],row[{"j":"Jblock","t":"Tblock"}.get(k,k+"block" if k.startswith("Delta") else k)],1e-7)
def report(src,summary,checks):
    fn,=[f for f in ast.parse(src).body if isinstance(f,ast.FunctionDef) and f.name=="report"]
    lines,=[a.value.elts for a in fn.body if isinstance(a,ast.Assign) and a.targets[0].id=="lines"]
    counts=dict(absent=sum(r[-1]=="PRIOR_MISSING" for r in checks),changed=sum(r[-1] in ("MISMATCH","NEW_MISSING") for r in checks))
    def render(x):
        if isinstance(x,ast.Constant): return x.value
        if isinstance(x,ast.JoinedStr): return "".join(map(render,x.values))
        if isinstance(x,ast.FormattedValue): return str(counts[x.value.id])
        assert isinstance(x,ast.Call) and x.func.id=="markdown"
        return "\n".join("| "+" | ".join(map(str,r))+" |" for r in [ast.literal_eval(x.args[0]),["---:"]*7,*summary])
    return ("\n\n".join(map(render,lines))+"\n").encode()
def main():
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode): raise RuntimeError
    assert sys.argv[1:]==["capped1"] and Path(__file__).resolve()==R/P/"verify_release.py"
    f,items,raw,src=load()
    prior=[list(csv.DictReader(io.StringIO(f["earlier/"+k].decode("utf-8-sig")),strict=True)) for _,_,k in OLD]
    header="N depth cut vacuum s j t DeltaS_J DeltaS_T ratio rank_S rank_J rank_T r2_0 r2_S r2_J r2_T r0_over_s rS_over_s rJ_over_j rT_over_t flags".split()
    tests=[["N","sector","comparison","field","count","absolute","scaled"]]
    detail=[["N","depth","sensitivity","J2","J8","T2","T8"]]
    checks=[["N","leg","root","field","depth2","prior","difference","tolerance","status"]]
    gaps=[["N","depth","leg","cut","gap","primary","other","difference","status"]]
    tables,summary=[[header],[header]],[]
    def fmt(x,d): return "—" if x is None else format(x,f".{d}g")
    for item in items:
        n,runs=item["n"],item["runs"]
        assert item["explicit"] is (n<=6) and [r["leg"] for r in runs]==[0,1]
        mats=compare(item,raw,tests)
        for leg,run in enumerate(runs):
            assert [v["cut"] for v in run["studies"]]==list(CUTS)
            roots=0
            for v in run["studies"]:
                ch,cut=v["channels"],v["cut"]
                assert set(ch)==set("SJT") and all(len(a)==8 for a in [*ch.values(),v["estimates"]])
                for i,row in enumerate(v["estimates"]):
                    flags=[]
                    for s in "SJT":
                        roots+=len(ch[s][i]["roots"])
                        flags.extend(step(ch[s][i],n,s,i+1,cut,mats[s][leg],ch[s][i-1]["roots"] if i else [],raw[n,s,leg]["counts"][3]))
                    same(row,derive(n,i+1,cut,{s:ch[s][i] for s in "SJT"},flags,tables[leg]))
            same(run["replay"],dict(matrices=9,joint=3,steps=72,roots=roots,estimates=24,ratios=72))
            depth(n,leg,run["studies"][0],prior,checks)
        trials=[v for run in runs for v in run["studies"]]
        sens=[sensitivity(trials,i) for i in range(8)]
        assert sens==item["sensitivity"]
        est=trials[0]["estimates"]
        for idx,other in enumerate(trials[1:],1):
            for i,alternative in enumerate(other["estimates"],1):
                for part in "sjt":
                    x,y=est[i-1][part],alternative[part]
                    diff=None
                    if x is None and y is None: status="BOTH_MISSING"
                    elif None in (x,y): status="MISSING"
                    else:
                        diff=y-x
                        status="STABLE" if abs(diff)<1.e-6*max(1,abs(x),abs(y)) else "SENSITIVE"
                    gaps.append([n,i,idx//3,other["cut"],part,x,y,diff,status])
        pairs=[est[i][k] for k in RATIOS[:2] for i in (1,7)]
        detail.extend([n,i,"|".join(tags),*pairs] for i,tags in enumerate(sens,1))
        labels=est[-1]["flags"]+(["SENSITIVE"] if sens[-1] else [])
        summary.append([n,*[fmt(x,7) for x in pairs],fmt(est[-1]["ratio"],6),", ".join(labels) or "—"])
    assert len(gaps)==1201 and len(checks)==281 and f["README.md"]==report(src,summary,checks)
    for k,rows in zip(("dimensions","alternate","comparisons","sensitivity","depth2","gaps"),[*tables,tests,detail,checks,gaps]):
        buf=io.StringIO(newline="")
        csv.writer(buf,lineterminator="\n").writerows(rows)
        assert f[k+".csv"]==buf.getvalue().encode("utf-8-sig")
if __name__=="__main__":
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()), warnings.catch_warnings(), localcontext() as ctx:
            warnings.simplefilter("error")
            ctx.prec=96
            main()
    except BaseException as e:
        tb,lines=e.__traceback__,[]
        while tb:
            if tb.tb_frame.f_globals is globals(): lines.append(tb.tb_lineno)
            tb=tb.tb_next
        print("BLOCKED",type(e).__name__,*lines)
        raise SystemExit(1) from None
    print("PASS archives=4 groups=4 tables=6")
