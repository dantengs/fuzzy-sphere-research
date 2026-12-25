"""Independent read-only delivery review. Prepared from source without execution.
Trust committed component receipts. No solver execution or scientific certification.
An uncommitted final receipt cannot independently authenticate rendered figures.
"""
import ast, csv, hashlib, io, json, math, os, re, subprocess, sys, warnings, zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
BASE, OUT = "experiments/so3_deep/", "scratch/so3_deep/final1/"
TITLE, OLD, CAP = "S-scaling-2.1.0.zip", "S-dimensions.zip", "Capped-results.zip"
EXT, SRC, CLI, FIL = "Extra-shell.zip", "so3-capped-2.1.0.zip", "check.zip", "Filtered-results.zip"
RESP = "Response-results.zip"
PARTS = [(OLD,"study/complete1"), (CAP,"capped/capped1"), (EXT,"extension/extension1"),
         (SRC,"capped/release1"), (CLI,"capped/cli1"), (RESP,"response/response1")]
NS = list(range(3,13))
CASES = "DeltaS_J DeltaS_T ratio".split()
WIDTH = "r0_over_s rS_over_s rJ_over_j rT_over_t".split()
SIGNED = "r2_0 r2_S r2_J r2_T".split()
RANK = "rank_S rank_J rank_T".split()
HEX = re.compile(r"[0-9a-f]{64}")

def sha(b): return hashlib.sha256(b).hexdigest()
def canon(x): return json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def pretty(x): return (json.dumps(x,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+"\n").encode()
def unique(pairs):
    d = dict(pairs)
    assert len(d) == len(pairs)
    return d

def load(b):
    x = json.loads(b,object_pairs_hook=unique)
    canon(x)
    return x

def git(*args):
    env = {k:v for k,v in os.environ.items() if not k.upper().startswith("GIT_")}
    env.update(GIT_OPTIONAL_LOCKS="0",GIT_NO_LAZY_FETCH="1",GIT_ALLOW_PROTOCOL="")
    return subprocess.run(["git","--no-replace-objects","-c","protocol.allow=never",*args],
        cwd=ROOT,env=env,stdin=subprocess.DEVNULL,capture_output=True,check=True,timeout=30).stdout

def read(rel):
    p = ROOT/rel
    assert p.resolve(strict=True) == p and p.is_file() and p.is_relative_to(ROOT)
    assert all(not getattr(q.lstat(),"st_file_attributes",0)&1024 for q in (p,*p.parents) if q != ROOT.parent)
    return p.read_bytes()

def pinned(rev,key):
    raw = read(BASE+key)
    assert raw == git("cat-file","blob",rev+":"+BASE+key)
    return raw

def unpack(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names = z.namelist()
        assert not z.comment and len(names) == len(set(names))
        for x in z.infolist():
            k = x.filename
            assert k == x.orig_filename and not x.is_dir() and not x.flag_bits&1
            assert re.fullmatch(r"[A-Za-z0-9_./-]+",k) and not set(k.split("/"))&{"",".",".."}
        return {k:z.read(k) for k in names}

def publication(raw,name,tag,receipt):
    assert sha(raw) == receipt["sha256"]
    f = unpack(raw)
    assert list(f) == sorted(f)
    b = f.pop("sources.json")
    m = load(b)
    assert pretty(m) == b and set(m) == {"schema","sources","groups","files"}
    assert m["schema"] == "so3-publication/2"
    assert m["files"] == {k:sha(v) for k,v in f.items()}
    assert all(HEX.fullmatch(h) for h in m["sources"].values())
    assert receipt == dict(schema="so3-publication-receipt/2",ticket=tag,archive=name,
                           sha256=sha(raw),sources=sha(b),count=len(f)+1)
    return m,f

def inputs(rev,m,f):
    keys = {k+".json" for _,k in PARTS}
    keys.update("study/"+k for k in ("final.py verify_final.py cap_chart.py cartan.py "
                "verify_cartan.py cartan1.json reviews/verified-complete1.md").split())
    keys.update("capped/"+k for k in ("reviews/verified-capped1.md reviews/cli1.md reviews/cli1.json "
                "reviews/release1.md cli1_job.json smoke.py smoke.sh portable.py verify_release.py readback.py").split())
    keys.update({"artifacts.py","extension/reviews/verified-extension1.md",
                 "response/reviews/verified-response1.md","capped/reviews/secondary.md"})
    keys.update("capped/retention/"+k for k in ("plan.md","review.md","retention1.json"))
    source = m["sources"]
    assert set(source) == {BASE+k for k in keys}
    refs = {}
    for k in sorted(keys):
        if "/reviews/" in k or k in ("capped/smoke.py","capped/smoke.sh","capped/verify_release.py"):
            assert sha(pinned(rev,k)) == source[BASE+k]
            continue  # Technical provenance only.
        b = pinned(rev,k)
        assert sha(b) == source[BASE+k]
        refs[k] = load(b) if k.endswith(".json") else b
    groups, pubs = [], {}
    for name,key in PARTS:
        tag,rec = key.split("/")[1],refs[key+".json"]
        h = sha(f[name])
        if name in (OLD,CAP,EXT,RESP):
            pubs[name] = publication(f[name],name,tag,rec)
        elif name == SRC:
            assert rec["version"] == "2.1.0" and rec["archive"] == h
        else:
            assert rec["status"]["zip_sha256"] == h
        groups.append(dict(archive=name,ticket=tag,sha256=h))
    assert canon(m["groups"]) == canon(groups)
    b = pinned(rev,"filtered/filtered1.json")
    assert sha(b) == pubs[OLD][0]["sources"][BASE+"filtered/filtered1.json"]
    pubs[FIL] = publication(pubs[OLD][1][FIL],FIL,"filtered1",load(b))
    return refs,pubs

def encode(lines):
    s = io.StringIO(newline="")
    csv.writer(s,lineterminator="\n").writerows(lines)
    return s.getvalue().encode("utf-8-sig")

def table(b):
    h,*rows = list(csv.reader(io.StringIO(b.decode("utf-8-sig"),newline=""),strict=True))
    assert h and len(h) == len(set(h)) and all(len(r)==len(h) for r in rows)
    assert encode([h,*rows]) == b
    return [dict(zip(h,r)) for r in rows]

def export(rows):
    h = list(rows[0])
    assert all(list(r)==h for r in rows)
    return encode([h,*[list(r.values()) for r in rows]])

def audits(pub):
    m,f = pub
    for g in m["groups"]:
        d = load(f["raw/"+g["raw"]+".json"])
        a = d["assessments"]
        assert d["verified"] is True and [r["n"] for r in a] == d["sizes"] == g["sizes"]
        assert sha(canon(a)) == d["calibration"] == g["calibration"]
        yield d

def campaign(pub,f):
    data,raw,studies = pub[1],{},{}
    h = "N depth cut vacuum s j t".split()+CASES+RANK+SIGNED+WIDTH+["flags"]
    lines,diag = [h],["N depth sensitivity J2 J8 T2 T8".split()]
    for d in audits(pub):
        for label,pin in d["inputs"].items():
            b = data["raw/"+label+".json"]
            assert sha(b) == pin
            x = load(b)
            assert x["label"] == label
            if x["case"].get("leg") != 0:
                continue
            assert x["case"]["kind"] == "stream"
            for r in x["rows"]:
                key = r["n"],r["sector"]
                assert key not in raw and r["leg"] == 0
                raw[key] = r
        for a in d["assessments"]:
            n = a["n"]
            assert n not in studies and [v["leg"] for v in a["runs"]] == [0,1]
            cases = studies[n] = a["runs"][0]["studies"]
            assert [v["cut"] for v in cases] == [1e-8,1e-7,1e-9]
            first = cases[0]["estimates"]
            assert len(a["sensitivity"]) == 8
            for i,flags in enumerate(a["sensitivity"],1):
                diag.append([n,i,"|".join(flags),*[first[j][k] for k in CASES[:2] for j in (1,7)]])
            for case in cases:
                assert len(case["estimates"]) == 8
                for i,r in enumerate(case["estimates"]):
                    assert (r["n"],r["depth"],r["cut"]) == (n,i+1,case["cut"])
                    ch = {k:case["channels"][k][i] for k in "SJT"}
                    signed,widths = [],[]
                    for k,j in (("S",0),("S",1),("J",0),("T",0)):
                        roots = ch[k]["roots"]
                        mode = roots[j] if j<len(roots) else {}
                        w,gap = mode.get("width"),r[k.lower()]
                        signed.append(mode.get("width_sq"))
                        widths.append(w/gap if w is not None and gap is not None and gap>0 else None)
                    lines.append([n,i+1,r["cut"],*[r[k] for k in h[3:10]],
                                  *[ch[k]["rank"] for k in "SJT"],*signed,*widths,"|".join(r["flags"])])
    assert list(studies) == NS and set(raw) == {(n,k) for n in NS for k in "SJT"}
    assert len(lines)==241 and encode(lines)==data["dimensions.csv"]==f["depths.csv"]
    assert len(diag)==81 and encode(diag)==data["sensitivity.csv"]==f["sensitivity.csv"]
    records = [dict(n=n,raw=[raw[n,k] for k in "SJT"],studies=studies[n]) for n in NS[:3]]
    return records,encode(lines[:73])

def cli(f,refs,m,records,expected):
    rec,pkg = refs["capped/cli1.json"],refs["capped/release1.json"]
    s,launch,job = rec["status"],rec["launch"],rec["slurm"]
    assert launch == refs["capped/cli1_job.json"]
    assert s["job"] == launch["job"] == job["JobId"] and job["JobState"] == "COMPLETED"
    assert job["ExitCode"] == "0:0" and job["NumNodes"] == job["NumTasks"] == job["CPUs/Task"] == "1"
    assert s["sizes"] == [3,4,5] and s["rows"] == 72
    assert s["no_overwrite"] is s["pin_rejected"] is True
    assert s["archive"] == launch["pins"][SRC] == sha(f[SRC])
    assert s["source"] == launch["pins"]["smoke.py"] == m["sources"][BASE+"capped/smoke.py"]
    assert s["library"] == launch["pins"]["orbit.so"] and HEX.fullmatch(s["library"])
    assert HEX.fullmatch(s["sealed"]) and s["sealed"] != s["zip_sha256"] == sha(f[CLI])
    code = unpack(f[SRC])
    manifest, = [k for k in code if k.split("/")[-1]=="SHA256SUMS"]
    prefix = manifest.removesuffix("SHA256SUMS")
    assert set(code) == {manifest}|{prefix+k for k in pkg["files"]}
    assert all(sha(code[prefix+k])==v for k,v in pkg["files"].items())
    assert code[manifest].decode("ascii").splitlines()==[v+"  "+k for k,v in sorted(pkg["files"].items())]
    z = unpack(f[CLI])
    assert list(z)==["dimensions.csv","results.json"] and z["dimensions.csv"]==expected
    assert sha(expected)==s["table"] and sha(z["results.json"])==s["trial"]
    sources = {k:pkg["files"][k] for k in ("orbit.cpp","spectrum.py","table.py","run.py")}
    sources["orbit.so"] = s["library"]
    assert z["results.json"] == canon(dict(version="2.1.0",sources=sources,records=records))+b"\n"

def controls(f,pubs,refs):
    result,cartan = [],[]
    for kind,name,ns in (("filtered",FIL,NS[:5]),("extension",EXT,[8])):
        rows = table(pubs[name][1]["dimensions.csv"])
        b = f["cartan/"+kind+".csv"]
        assert sha(b)==refs["study/cartan1.json"][kind]["sha"]
        checks = table(b)
        source = [a for d in audits(pubs[name]) for a in d["assessments"]]
        assert [a["n"] for a in source]==ns and len(rows)==len(checks)==len(ns)
        for r,c,a in zip(rows,checks,source):
            assert r["N"]==c["N"]==str(a["n"])
            assert a["verified_low_modes"] is (not a["flags"])
            assert r["verified_low_modes"]==c["verified_low_modes"]==str(a["verified_low_modes"])
            assert r["flags"]==c["flags"]=="|".join(a["flags"])
            end = a["path"][-1]
            assert end["depth"]==64
            for k,v in zip("s j t DeltaS_J DeltaS_T scale_ratio".split(),"s j t DS_J DS_T ratio".split()):
                assert r[k]==("" if end[v] is None else str(end[v]))
        result.extend(rows)
        cartan.extend(checks)
    assert f["explicit.csv"]==export(result) and f["Cartan.csv"]==export(cartan)
    return result,cartan

def joined(f,pubs,refs):
    old = table(pubs[OLD][1]["DeltaS-all.csv"])
    assert [r["N"] for r in old]==list(map(str,range(2,13)))
    explicit,cartan = controls(f,pubs,refs)
    levels = {(int(r["N"]),int(r["depth"])):r for r in table(f["depths.csv"]) if float(r["cut"])==1e-8}
    sensitivity = {int(r["N"]):r["sensitivity"] for r in table(f["sensitivity.csv"]) if r["depth"]=="8"}
    out = []
    for n,o in zip(NS,old[1:]):
        x = explicit[n-3] if n<=8 else {}
        if n<=7:
            assert all(o["filtered_"+k]==x[k] for k in "DeltaS_J DeltaS_T scale_ratio verified_low_modes depth2_matches flags s j t".split())
        r = {"N":str(n)}
        for d in (8,7,2):
            r.update({f"d{d}_{k}":levels[n,d][k] for k in CASES+["s","j","t","flags"]})
        r["sensitivity"] = sensitivity[n]
        r.update({k:levels[n,8][k] for k in WIDTH+SIGNED+RANK})
        for k in "JT":
            r["original_"+k],r["shared2_"+k] = o["DeltaS_"+k+"2"],o["DeltaS_"+k+"block"]
        for k in CASES+["s","j","t"]:
            r["explicit_"+k] = x.get("scale_ratio" if k=="ratio" else k,"")
        r.update({k:x.get(k,"") for k in ("verified_low_modes","flags","depth2_matches")})
        r["cartan_status"] = cartan[n-3]["status"] if n<=8 else ""
        for k in CASES[:2]:
            for label in ("d2","d7","explicit"):
                a,b = r["d8_"+k],r[label+"_"+k]
                r[k+"_d8_minus_"+label] = str(float(a)-float(b)) if a and b else ""
        out.append(r)
    assert f["DeltaS.csv"]==export(out)
    return out

def figures(f,rows):
    panels = []
    titles = ["用守恒流候选态 J 定标","用应力张量候选态 T 定标","两种能量单位之比","第 8 层的完整能量残差与能隙之比"]
    for letter,title,unit in zip("ABCD",titles,CASES+["relative_width"]):
        specs = [(v,k,"all") for v,k in zip(["真空","S","J","T"],WIDTH)] if letter=="D" else [
            ("第 2 层","d2_"+unit,"all"),("第 8 层","d8_"+unit,"all"),
            ("显式核验通过","explicit_"+unit,"valid"),("显式核验未通过","explicit_"+unit,"flagged")]
        series = []
        for label,key,scope in specs:
            subset = [r for r in rows if scope=="all" or r["verified_low_modes"]==str(scope=="valid")]
            coords = [[int(r["N"]),float(r[key]) if r[key]!="" else None] for r in subset]
            series.append(dict(field=key,series=label,scope=scope,coordinates=coords))
        panels.append(dict(panel=letter,title=title,unit=unit,baseline=1. if letter=="C" else None,series=series))
    assert f["DeltaS-points.json"]==pretty(panels)
    assert f["DeltaS.png"].startswith(b"\x89PNG\r\n\x1a\n") and f["DeltaS.png"].endswith(b"IEND\xaeB`\x82")
    assert f["DeltaS.pdf"].startswith(b"%PDF-") and f["DeltaS.pdf"].rstrip().endswith(b"%%EOF")

def report(f,rows,template):
    def values(r,keys):
        # An exact zero must remain visible, including a zero difference.
        assert all(r[k]=="" or math.isfinite(float(r[k])) for k in keys)
        return ["—" if r[k]=="" else format(float(r[k]),".7g") for k in keys]
    def md(header,body):
        h = header.split("|")
        return "\n".join("| "+" | ".join(x)+" |" for x in [h,["---:"]*len(h),*body])
    main,changes,small = [],[],[]
    for r in rows:
        n = r["N"]
        flag = r["d8_flags"].replace("|",", ")
        diag = "，".join(filter(None,[flag,"层内敏感" if r["sensitivity"] else ""])) or "—"
        main.append([n,*values(r,["d8_"+k for k in CASES]+WIDTH),diag])
        changes.append([n,*values(r,["original_J","original_T"]+[f"d{d}_DeltaS_{k}" for d in (2,7,8) for k in "JT"])])
        if int(n)<=8:
            status = {"True":"通过","False":"未通过"}[r["verified_low_modes"]]
            keys = ["explicit_DeltaS_J","explicit_DeltaS_T","DeltaS_J_d8_minus_explicit","DeltaS_T_d8_minus_explicit"]
            small.append([n,status,*values(r,keys),r["flags"].replace("|",", ") or "—",r["cartan_status"]])
    s,j,t,a,b,p = values(rows[-1],"d8_s d8_j d8_t d8_DeltaS_J d8_DeltaS_T d8_ratio".split())
    dynamic = {3:f"用第 8 层相同真空得到 s = {s}，j = {j}，t = {t}。以守恒流定标得到 **ΔS(J) = {a}**，以应力张量定标得到 **ΔS(T) = {b}**，能量单位之比 ρ = {p}。这两个数共享标量和真空，不能平均成一个带统计误差的测量。",
        8:md("N|ΔS(J)|ΔS(T)|ρ|r₀/s|rS/s|rJ/j|rT/t|诊断",main),
        11:md("N|原版 J|原版 T|二层 J|二层 T|七层 J|七层 T|八层 J|八层 T",changes),
        14:md("N|原判据|显式 J|显式 T|差 J|差 T|原标记|Cartan 复核",small)}
    fn, = [x for x in ast.parse(template).body if isinstance(x,ast.FunctionDef) and x.name=="report"]
    body, = [x.value for x in fn.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="text" for t in x.targets)]
    assert {i for i,x in enumerate(body.elts) if not isinstance(x,ast.Constant)}==set(dynamic)
    text = [dynamic[i] if i in dynamic else x.value for i,x in enumerate(body.elts)]
    assert f["README.md"]==("\n\n".join(text)+"\n").encode()

def probes(f,pubs,refs,rows):
    """Source-only review. Branch verified by dispatcher. No data or tests run during review."""
    from itertools import product

    def num(x):
        v=float(x)
        assert math.isfinite(v)
        return v

    def cell(x):
        return "" if x is None else str(x)

    def fmt(*xs):
        return [format(num(x),".7g") if x!="" else "—" for x in xs]

    def raw(p):
        return unique([(a["n"],a) for d in audits(pubs[p]) for a in d["assessments"]])

    key="capped/retention/retention1.json"
    rec=refs[key]
    b=f["retention/retention1.json"]
    assert b==pinned("HEAD",key) and load(b)==rec
    assert rec["manifest"]["input_sha256"]==refs["capped/capped1.json"]["sha256"]==sha(f[CAP])
    b=f["retention/depth.csv"]
    assert sha(b)==rec["files"]["depth.csv"]==rec["run"]["table"]
    assert b.isascii() and b"\r" not in b
    data=table(b"\xef\xbb\xbf"+b)
    assert len(data)==1680 and rec["run"]["rows"]==1680
    assert list(data[0])==("N leg cut depth sector root rank_old rank_new old new rise flag loss "
                           "trace_loss min_mass upper margin").split()
    cap=raw(CAP)
    assert list(cap)==NS
    nesting=[]
    paired=flagged=0
    T=1e-7
    grid=product(NS,(0,1),enumerate((1e-8,1e-7,1e-9)),range(2,9),zip("SSJT",(0,1,0,0)))
    for r,(n,l,(i,c),d,(s,j)) in zip(data,grid,strict=True):
        run=cap[n]["runs"][l]
        trial=run["studies"][i]
        assert run["leg"]==l and trial["cut"]==c
        steps=trial["channels"][s]
        assert len(steps)==8
        a,z=steps[d-2:d]
        for h,t in ((a,d-1),(z,d)):
            assert h["cut"]==c and h["depth"]==t and h["rank"]>0
            assert len(h["roots"])==min(1+(s=="S"),h["rank"])
        x,y=[h["roots"][j]["energy"] if j<len(h["roots"]) else None for h in (a,z)]
        p=list(r.values())
        assert p[:10]==list(map(cell,[n,l,c,d,s,j,a["rank"],z["rank"],x,y]))
        flag=None not in (x,y) and y>x+T
        assert ("NONNESTED_"+str(j) in z["flags"])==flag
        if None in (x,y):
            assert p[10:]==["","0"]+[""]*5
        else:
            paired+=1
            flagged+=flag
            assert p[10:12]==[str(y-x),str(int(flag))]
            loss,tr,m,u,g=map(num,p[12:])
            assert -1e-8<=loss<=1+T and loss<=tr+T and tr<=j+1+T
            assert 1e-9<m<=1+T and max(loss,tr/(j+1))-2*T<=1-m<=tr+2*T
            assert y<=u+T and g==u-y and g>=-T
        if (l,i,d,s,j)==(0,0,8,"S",0):
            nesting.append([p[0],*p[6:8],*fmt(p[12],p[10],p[16]),p[11]])
    assert canon(rec["stats"])==canon(dict(rows=1680,paired=paired,flagged=flagged,missing=1680-paired))
    assert [r[0] for r in nesting]==list(map(str,NS))

    def index(p,ns,d=0,adj=False):
        name,k=("adjacent","Nhigh") if adj else ("response" if d else "diagnostics","N")
        src=table(pubs[p][1][name+".csv"])
        if d:
            src=[r for r in src if r["leg"]=="0" and num(r["cut"])==1e-8 and r["depth"]==str(d)]
        elif p!=OLD:
            src=[r for r in src if r["sector"]=="S"]
        out=unique([(r[k],r) for r in src])
        assert set(out)==set(map(str,ns))
        return out

    high,low=index(RESP,NS,8),index(RESP,NS,7)
    adj=index(RESP,NS[1:],8,True)
    exp=index(FIL,NS[:5])|index(EXT,[8])
    old=index(OLD,NS[:5])
    resp,diag=raw(RESP),raw(FIL)|raw(EXT)
    primary,comparison,contact=[],[],[]
    keys=("N DeltaS_J DeltaS_T transformed_DeltaS_J transformed_DeltaS_T "
          "m connected weight cluster_weight r0_over_connected").split()
    for n,row in zip(NS,rows,strict=True):
        N=str(n)
        assert row["N"]==N
        r=high[N]
        out={k:r[k] for k in keys}
        out.update(overlap_S_d7=low[N]["overlap_S"],original_flags=r["original_flags"],
                   contact_flags=r["contact_flags"])
        run=resp[n]["runs"][0]
        prev,v=run["rows"][6:8]
        assert run["leg"]==0
        assert [(q["n"],q["cut"],q["depth"]) for q in (prev,v)]==[(n,1e-8,7),(n,1e-8,8)]
        a,b,c=v["original"],v["filtered"],v["contact"]
        vals=[n,*[t[k] for t in (a,b) for k in CASES[:2]],*[c[k] for k in keys[5:]],
              (prev["fidelity"]["S"]+[None,None])[1],"|".join(a["flags"]),"|".join(c["flags"])]
        assert list(out.values())==list(map(cell,vals))
        for k in CASES[:2]:
            x,y=row["d8_"+k],r[k]
            assert x==y=="" or abs(num(x)-num(y))<=1e-6*max(1,abs(num(x)),abs(num(y)))
        p=adj.get(N)
        if p:
            assert p["Nlow"]==str(n-1)
            assert p["low_flags"]==high[str(n-1)]["contact_flags"]
            assert p["high_flags"]==r["contact_flags"]
        z=exp.get(N)
        norm,w=(z["connected_norm"],z["connected_weight"]) if z else ("","")
        if z:
            q=diag[n]
            assert norm==cell(q["connected"]["S"]["norm"])
            assert w==cell(q["diagnostics"].get("S",{}).get("connected"))
        m=str(num(norm)*math.sqrt(num(w))) if norm and w else ""
        direct=old[N]["m_N"] if n<=7 else ""
        if direct and m:
            x,y=num(direct),num(m)
            assert abs(x-y)<=1e-8*max(abs(x),abs(y))
        status=row["verified_low_modes"]
        assert n<=8 or status==row["flags"]==""
        out.update(point_slope=p["point_slope"] if p else "",eligible=p["eligible"] if p else "",
                   explicit_norm=norm,explicit_weight=w,explicit_m=m,verified_low_modes=status,
                   flags=row["flags"],separate_m=direct,amplitude_ok=old[N]["amplitude_ok"] if n<=7 else "")
        contact.append(out)
        primary.append([N,*fmt(r["m"],r["connected"],r["weight"],r["r0_over_connected"],
                                out["overlap_S_d7"]),r["contact_flags"].replace("|",", ") or "—"])
        comparison.append([N,*fmt(*(r[keys[i]] for i in (1,3,2,4)),out["point_slope"],m,w),
                           {"True":"通过","False":"未通过"}.get(status,"—")])
    assert f["contact.csv"]==export(contact)

    fn,=[x for x in ast.parse(refs["study/final.py"]).body
         if isinstance(x,ast.FunctionDef) and x.name=="signal"]
    body,=[x.value for x in fn.body if isinstance(x,ast.Assign)
           and any(isinstance(t,ast.Name) and t.id=="lines" for t in x.targets)]
    assert isinstance(body,ast.List)
    tables=iter([("primary",primary),("comparison",comparison),("nesting",nesting)])
    lines=[]
    for x in body.elts:
        if isinstance(x,ast.Constant) and type(x.value) is str:
            lines.append(x.value)
            continue
        assert isinstance(x,ast.Call) and isinstance(x.func,ast.Name)
        assert x.func.id=="markdown" and not x.keywords
        h,var=x.args
        name,values=next(tables)
        assert isinstance(var,ast.Name) and var.id==name and isinstance(h,ast.List)
        head=ast.literal_eval(h)
        assert all(type(k) is str for k in head) and all(len(t)==len(head) for t in values)
        lines.append("\n".join("| "+" | ".join(t)+" |" for t in [head,["---:"]*len(head),*values]))
    assert next(tables,None) is None
    assert f["Signal.md"]==("\n\n".join(lines)+"\n").encode("utf-8")


def main():
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError
    assert sys.argv[1:]==["final1"] and Path(__file__).resolve()==ROOT/BASE/"study/verify_final.py"
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    rev = git("rev-parse","--verify","HEAD").strip().decode("ascii")
    assert re.fullmatch("[0-9a-f]{40,64}",rev)
    key = BASE+"study/final1.json"
    b = read(key)
    if git("ls-tree",rev,"--",key):
        assert b==git("cat-file","blob",rev+":"+key)
    rec = load(b)
    assert pretty(rec)==b
    m,f = publication(read(OUT+TITLE),TITLE,"final1",rec)
    wanted = {k for k,_ in PARTS}|set(("cartan/filtered.csv cartan/extension.csv depths.csv sensitivity.csv "
        "explicit.csv Cartan.csv DeltaS.csv DeltaS-points.json DeltaS.png DeltaS.pdf README.md readback.py").split())
    wanted.update(("contact.csv","Signal.md"))
    wanted.update("retention/"+k for k in ("plan.md","review.md","retention1.json","depth.csv"))
    assert set(f)==wanted and read(OUT+"sources.json")==pretty(m)
    assert all(read(OUT+k)==v for k,v in f.items())
    refs,pubs = inputs(rev,m,f)
    assert refs["capped/readback.py"]==f["readback.py"]
    records,expected = campaign(pubs[CAP],f)
    cli(f,refs,m,records,expected)
    rows = joined(f,pubs,refs)
    for k in ("plan.md","review.md","retention1.json"):
        assert f["retention/"+k]==pinned(rev,"capped/retention/"+k)
    probes(f,pubs,refs,rows)
    figures(f,rows)
    report(f,rows,refs["study/final.py"])
    assert git("rev-parse","--verify","HEAD").strip().decode()==rev
    print("PASS",f"files={len(f)+1}","combined=10 explicit=6 depths=240 cli=72 panels=4 series=16 signals=10 retention=1680")

if __name__=="__main__":
    try:
        warnings.simplefilter("error")
        main()
    except BaseException as exc:
        tb,line = exc.__traceback__,0
        while tb:
            if tb.tb_frame.f_globals is globals():
                line = tb.tb_lineno
            tb = tb.tb_next
        print("BLOCKED",type(exc).__name__,line)
        raise SystemExit(1) from None
