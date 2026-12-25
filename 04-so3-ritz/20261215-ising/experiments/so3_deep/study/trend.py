"""Post-publication adjacent shell differences, with no solver dependencies."""
from __future__ import annotations
import csv, hashlib, io, itertools, json, math, re, subprocess, sys, zipfile
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
CUTS=(1.e-8,1.e-7,1.e-9)
VARIANTS=("original","transformed")


def git(*args):
    return subprocess.run(["git","--no-replace-objects",*args],check=True,cwd=ROOT,
                          capture_output=True,timeout=25).stdout


def pin(p):
    k=p.relative_to(ROOT).as_posix()
    assert p.resolve(strict=True)==p
    raw=p.read_bytes()
    assert git("cat-file","blob","HEAD:"+k)==raw
    return raw


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def tables(family,files):
    ticket=family+"1"
    rec=json.loads(pin(HERE.parent/family/(ticket+".json")))
    name=family.capitalize()+"-results.zip"
    assert rec["ticket"]==ticket and rec["archive"]==name
    p=ROOT/("scratch/so3_"+family)/ticket/name
    assert p.resolve(strict=True)==p
    raw=p.read_bytes()
    assert sha(raw)==rec["sha256"]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        src=z.read("sources.json")
        assert sha(src)==rec["sources"]
        hashes=json.loads(src)["files"]
        assert sorted([*hashes,"sources.json"])==z.namelist()
        for filename in files:
            content=z.read(filename)
            assert sha(content)==hashes[filename]
            yield list(csv.DictReader(io.StringIO(content.decode("utf-8-sig"))))


def source():
    result={}
    def add(leg,kind,data,pre,flags):
        for r in data:
            nu,d,cut=int(r["N"]),int(r["depth"]),float(r["cut"])
            for c,factor in (("J",2),("T",3)):
                key=(kind,c,int(r["leg"]) if leg is None else leg,cut,d,nu)
                s,g,q=[r[pre+k] for k in ("s",c.lower(),"DeltaS_"+c)]
                if s and g and min(float(s),float(g))>0:
                    assert all(math.isfinite(float(x)) for x in (s,g,q))
                    assert factor*float(s)/float(g)==float(q)
                else:
                    assert q==""
                assert key not in result
                result[key]=(s,g,q,r[flags])
    for leg,t in enumerate(tables("capped",["dimensions.csv","alternate.csv"])):
        add(leg,"original",t,"","flags")
    z,=tables("response",["response.csv"])
    add(None,"transformed",z,"transformed_","original_flags")
    assert len(result)==1920
    return result


def write(rows):
    f=io.StringIO(newline="")
    w=csv.writer(f,lineterminator="\n")
    w.writerows(rows)
    return f.getvalue().encode("utf-8-sig")


def products(values):
    headers="variant calibration leg cut depth".split()
    edge=[headers+"Nlow Nhigh s_low s_high denominator_low denominator_high "
                 "Delta_low Delta_high change direction original_flags_low original_flags_high".split()]
    tracks=[headers+"D8 D9 D10 D11 D12 direction_8_to_12 net_change".split()]
    def subtract(a,b):
        return float(b)-float(a) if a and b else ""
    for key in itertools.product(VARIANTS,"JT",range(2),CUTS,range(1,9)):
        marks=[]
        for n in range(3,12):
            l=values[(*key,n)]
            h=values[(*key,n+1)]
            diff=subtract(l[2],h[2])
            tag="?" if diff=="" else "U" if diff>0 else "D" if diff<0 else "E"
            edge.append([*key,n,n+1,l[0],h[0],l[1],h[1],l[2],h[2],diff,tag,l[3],h[3]])
            if n>=8:
                marks.append(tag)
        five=[values[(*key,n)][2] for n in range(8,13)]
        tracks.append([*key,*five,"".join(marks),subtract(five[0],five[-1])])
    assert len(edge)==1729 and len(tracks)==193
    return {"adjacent.csv":write(edge),"N8-N12.csv":write(tracks)}


def main(ticket):
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    assert re.fullmatch(r"trend[1-9][0-9]*",ticket)
    dst=ROOT/"scratch/so3_deep"/ticket
    rec=HERE/(ticket+".json")
    assert not dst.exists() and not rec.exists()
    names=[HERE/k for k in ("trend.py","verify_trend.py","trend.md")]
    names.extend(HERE.parent/f/(f+"1.json") for f in ("capped","response"))
    def pins():
        return {p.relative_to(ROOT).as_posix():sha(pin(p)) for p in names}
    origin=pins()
    files=products(source())
    assert pins()==origin
    info=dict(ticket=ticket,sources=origin,files={k:sha(v) for k,v in files.items()})
    payload=(json.dumps(info,indent=2,sort_keys=True)+"\n").encode("ascii")
    dst.mkdir(exist_ok=False)
    for name,data in files.items():
        with (dst/name).open("xb") as f:
            f.write(data)
    with rec.open("xb") as f:
        f.write(payload)
    print("SEALED",ticket,sha(payload))


if __name__=="__main__":
    try:
        if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
            raise RuntimeError
        main(*sys.argv[1:])
    except BaseException as e:
        import traceback
        print("BLOCKED",type(e).__name__,[(Path(t.filename).name,t.lineno)
                                           for t in traceback.extract_tb(e.__traceback__)])
        sys.exit(1)
