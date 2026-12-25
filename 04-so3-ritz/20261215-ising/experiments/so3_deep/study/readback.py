"""Portable, read-only verification of the delivered finite-size dimension table.

Only the Python standard library and files in this study directory are needed.
This checks the conversion and data consistency. It is not a spectrum solver.
"""
import csv
from fractions import Fraction as Q
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import sys
import zipfile

ORDER = ("Block","Control","Residual","Scales")
HEAD = ("N DeltaS_J2 DeltaS_T2 scale_T2_over_J2 s J2 T2 DeltaS_Jblock DeltaS_Tblock "
        "pair_J2 all2_J2 r0_over_s rS_over_s rJ_over_j2 rT_over_t2 "
        "rPairVac_over_j2 rPairVac_over_t2 deep_J deep_T deep_ratio "
        "verified_low_modes depth2_matches flags status_J2 status_T2 "
        "status_Jblock status_Tblock status_pair_J2 status_all2_J2").split()


def require(ok):
    if not ok:
        raise ValueError("consistency")


def sha(data):
    return sha256(data).hexdigest()


def unzip(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        files = json.loads(z.read("sources.json"))["files"]
        require(z.namelist()==sorted([*files,"sources.json"]))
        result = {}
        for key,h in files.items():
            raw = z.read(key)
            require(sha(raw)==h)
            if key.endswith((".json",".csv")):
                result[key] = raw
        return result


def table(b):
    return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))


def keyed(rows,fields):
    d = {tuple(row[k] for k in fields):row for row in rows}
    require(len(d)==len(rows))
    return d


def collect(block):
    poles,anchors = {},{}
    for k,v in block.items():
        if not k.startswith("raw/"):
            continue
        doc = json.loads(v)
        if doc["case"]["kind"]=="pole":
            for a in doc["rows"]:
                n = a["matrix"]["n"]
                require(n not in poles)
                poles[n] = a["levels"]
        else:
            require(doc["case"]["kind"]=="anchor")
            for a in doc["document"]["points"]:
                require(a["n"] not in anchors)
                anchors[a["n"]] = a["roots"]
    require(sorted(poles)==sorted(anchors)==list(range(2,13)))
    return poles,anchors


def near(s,ref):
    if ref is None:
        require(s=="")
    else:
        require(s!="" and math.isfinite(float(s)))
        require(abs(Q(s)-ref)<=Q(1,10**13)*max(1,abs(ref)))


def width(row):
    value = Q(row["r2"])
    sensitivity = Q(row["sensitivity"])
    require(sensitivity>=0 and value>=-sensitivity)
    if row["status"]=="ROUNDOFF":
        require(value<=sensitivity and row["r"]=="" and row["r_over_gap"]=="")
        return None
    require(row["status"]=="RESOLVED" and value>sensitivity)
    x = Q(row["r"])
    require(x>0 and abs(x*x-value)<=abs(value)/10**13)
    return x


def ratio(numerator,denominator):
    if numerator is None or denominator is None or denominator<=0:
        return None
    return numerator/denominator


def deep_checks(control,ctrl,poles,anchors):
    """Reconstruct the final gaps and all depth-two matches from archived roots."""
    by_n = {}
    for name,blob in control.items():
        if name.startswith("raw/"):
            doc = json.loads(blob)
            require(doc["verified"] is True)
            for a in doc["assessments"]:
                require(a["n"] not in by_n)
                by_n[a["n"]] = a
    cross = keyed(table(control["cross-space.csv"]), ("N","sector","index"))
    require(sorted(by_n)==list(range(3,8)) and len(cross)==20)
    for n,a in by_n.items():
        c = ctrl[str(n),]
        require(c["flags"]=="|".join(a["flags"]))
        require(a["verified_low_modes"] is (not a["flags"]))
        require(c["verified_low_modes"]==str(a["verified_low_modes"]))
        paths = a["trial_paths"]
        for k in ("S","J","T"):
            require([q["depth"] for q in paths[k]]==[1,2,4,8,12,16,24,32,48,64])
        s = paths["S"][-1]["roots"]
        for name,k,slot in (("s","S",1),("j","J",0),("t","T",0)):
            ends = paths[k][-1]["roots"]
            gap = ends[slot]-s[0] if len(ends)>slot else None
            require(a["path"][-1][name]==gap)
            near(c[name],Q(gap) if gap is not None else None)
        require(a["path"][-1]["vacuum"]==s[0])
        refs = {"S":poles[n]["shared2"]["roots"],"T":poles[n]["stress2"]["roots"],
                "J":anchors[n]["J2"] or anchors[n]["J1"]}
        comparisons = []
        for k,i in (("S",0),("S",1),("J",0),("T",0)):
            check = cross[str(n),k,str(i)]
            second = paths[k][1]
            got,want = second["roots"][i],float(refs[k][i])
            err,lim = abs(got-want),2e-9*max(1.,abs(want))
            ok = second["label_rank"]==len(refs[k]) and err<=lim
            for field,q in (("actual_depth",second["actual"]),("control_rank",second["label_rank"]),
                            ("block_rank",len(refs[k])),("consistent",ok)):
                require(check[field]==str(q))
            for field,v in (("control_root",got),("block_root",want),("abs_difference",err),
                            ("tolerance",lim)):
                require(float(check[field])==v and math.isfinite(v))
            comparisons.append(ok)
        require(c["depth2_matches"]==str(all(comparisons)))


def make(data):
    block,controls,variances,scales = (unzip(data[name+"-results.zip"]) for name in ORDER)
    poles,anchors = collect(block)
    rows = keyed(table(block["estimates.csv"]),("N","space"))
    ctrl = keyed(table(controls["dimensions.csv"]),("N",))
    scalar = keyed(table(variances["residuals.csv"]),("N","space","index"))
    channel = keyed(table(scales["scales.csv"]),("N","channel","index"))
    require(len(rows)==55 and len(ctrl)==5)
    deep_checks(controls,ctrl,poles,anchors)
    combined = []
    for n in sorted(poles):
        levels = poles[n]
        a = anchors[n]
        i = str(n)
        main = rows[i,"shared2"]
        vac = Q(levels["shared2"]["roots"][0])
        def gap(name):
            values = levels[name]["roots"]
            return Q(values[1])-Q(values[0]) if len(values)>=2 else None
        s = gap("shared2")
        base = Q(a["vac2"][0]) if a["vac2"] else None
        jpair = a["J2"]
        tpair = levels["stress2"]["roots"]
        j = Q(jpair[0]) if len(jpair)==2 else None
        t = Q(tpair[0]) if len(tpair)==2 else None
        jj = j-base if j is not None and base is not None else None
        tt = t-base if t is not None and base is not None else None
        rel = ratio(2*tt,3*jj) if tt and tt>0 and jj and jj>0 else None
        near(main["s"],s)
        near(main["J2"],jj)
        near(main["T2"],tt)
        near(main["scale_T2_over_J2"],rel)
        for key,g,unit in (("J2",jj,2),("T2",tt,3),
                           ("Jblock",j-vac if j is not None else None,2),
                           ("Tblock",t-vac if t is not None else None,3)):
            for space in ("shared2","pair","all2") if key=="J2" else ("shared2",):
                v = gap(space)
                x = rows[i,space]
                near(x["DeltaS_"+key],ratio(unit*v if v is not None else None,g))
                reason = ("MISSING_S" if v is None else "MISSING_SCALE" if g is None
                          else "NONPOSITIVE_SCALE" if g<=0 else "CONDITIONAL")
                require(x["status_"+key]==reason)
        ratios = [None]*6
        if n>=3:
            require(s is not None and s>0)
            low,high = (scalar[i,"shared2",idx] for idx in ("0","1"))
            reference = scalar[i,"pair","0"]
            jr,tr = channel[i,"J","0"],channel[i,"T","0"]
            for record,delta in ((low,s),(high,s),(jr,jj),(tr,tt)):
                near(record["gap"],delta)
                near(record["r_over_gap"],ratio(width(record),delta))
            near(low["E"],vac)
            near(high["E"],vac+s)
            near(reference["E"],base)
            for record,energy in ((jr,j),(tr,t)):
                if energy is not None:
                    near(record["E"],energy)
                near(record["pair_vacuum"],base)
            ratios = [ratio(width(low),s),ratio(width(high),s),ratio(width(jr),jj),
                      ratio(width(tr),tt),ratio(width(reference),jj),ratio(width(reference),tt)]
        deeper = [""]*6
        if 3<=n<=7:
            c = ctrl[i,]
            require(c["verified_low_modes"]==str(not c["flags"]))
            ss,g1,g2 = (Q(c[k]) if c[k] else None for k in ("s","j","t"))
            near(c["DeltaS_J"],ratio(2*ss if ss is not None else None,g1))
            near(c["DeltaS_T"],ratio(3*ss if ss is not None else None,g2))
            near(c["scale_ratio"],ratio(2*g2,3*g1) if g1 and g2 and min(g1,g2)>0 else None)
            deeper = [c[k] for k in ("DeltaS_J","DeltaS_T","scale_ratio","verified_low_modes",
                                      "depth2_matches","flags")]
        line = [i,*[main[k] for k in ("DeltaS_J2","DeltaS_T2","scale_T2_over_J2","s","J2","T2",
                    "DeltaS_Jblock","DeltaS_Tblock")],rows[i,"pair"]["DeltaS_J2"],
                rows[i,"all2"]["DeltaS_J2"],*["" if x is None else format(float(x),".16g") for x in ratios],
                *deeper,*[main["status_"+v] for v in ("J2","T2","Jblock","Tblock")],
                rows[i,"pair"]["status_J2"],rows[i,"all2"]["status_J2"]]
        require(len(line)==len(HEAD))
        combined.append(line)
    b = io.StringIO(newline="")
    csv.writer(b,lineterminator="\n").writerows([HEAD,*combined])
    return b.getvalue().encode("utf-8-sig")


def main():
    folder = Path(__file__).resolve().parent
    manifest = json.loads((folder/"sources.json").read_bytes())
    data = {}
    require(manifest["schema"]=="so3-publication/2")
    expected = {x+"-results.zip" for x in ORDER}
    require(set(manifest["files"])==expected | {"so3-spectrum-2.0.0.zip","DeltaS.csv",
            "DeltaS.png","DeltaS.pdf","DeltaS-points.json","README.md","readback.py"})
    for name,h in manifest["files"].items():
        require(Path(name).name==name and name not in (".",".."))
        path = folder/name
        require(path.is_file() and not path.is_symlink() and path.resolve().parent==folder)
        raw = path.read_bytes()
        require(sha(raw)==h)
        if name.endswith("-results.zip"):
            data[name] = raw
    require(set(data)==expected)
    result = make(data)
    require((folder/"DeltaS.csv").read_bytes()==result)
    print("PASS archives=4 sizes=11",sha(result))


if __name__=="__main__":
    try:
        main()
    except BaseException as exc:
        tb,line = exc.__traceback__,0
        while tb:
            if tb.tb_frame.f_globals is globals():
                line = tb.tb_lineno
            tb = tb.tb_next
        print(type(exc).__name__,line)
        sys.exit(1)
