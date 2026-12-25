"""Manufactured data only. Test all public columns and missing/flagged branches."""
from copy import deepcopy
from decimal import Decimal as D, localcontext
from pathlib import Path
import csv
import io
import json
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from artifacts import bundle, csv_data, digest, need, pretty
import subprocess
import tempfile

REJECTIONS = 0


def refuse(call,*args):
    global REJECTIONS
    try:
        call(*args)
    except (ValueError,ArithmeticError,KeyError):
        REJECTIONS += 1
        return
    raise AssertionError("accepted alteration")


def test_columns():
    import publish_block as m
    rows = []
    with localcontext() as ctx:
        ctx.prec = 70
        for n in range(2,13):
            gaps = dict(zip(m.MARKS,[n-5,None if n<=3 else n*2,n+2,n+9,n-3,6*n]))
            outputs = {}
            for i,name in enumerate(m.SPACES):
                x = None if n==2 or n==4 and i==2 else 100*n+i
                dims,flags = {},{}
                for k,d in gaps.items():
                    flags[k] = ("MISSING_S" if x is None else "MISSING_SCALE" if d is None
                                else "NONPOSITIVE_SCALE" if d<=0 else "CONDITIONAL")
                    dims[k] = (str(D(x)/D(d)*(2 if k[0]=="J" else 3))
                               if flags[k]=="CONDITIONAL" else None)
                outputs[name] = dict(vacuum="50",s=str(x) if x else None,
                    gaps={k:str(g) if g is not None else None for k,g in gaps.items()},
                    dimensions=dims,flags=flags)
            scales = {}
            for tag in ("1","2"):
                t,j = gaps["T"+tag],gaps["J"+tag]
                scales["T"+tag+"_over_J"+tag] = str(D(2*t)/(3*j)) if t and j>0 else None
            rows.append(dict(n=n,spaces=outputs,scales=scales))
    raw = m.table(rows)
    m.validate(raw,rows)
    exported = list(csv.reader(io.StringIO(raw.decode("utf-8-sig"))))
    for j in range(len(exported[0])):
        bad = deepcopy(exported)
        bad[-1][j] = "INVALID"
        refuse(m.validate,csv_data(bad),rows)
    refuse(m.validate,csv_data(exported[:-1]),rows)
    refuse(m.validate,csv_data(exported+[exported[-1]]),rows)
    need(len(m.report(rows))>100)
    return m.figures(rows)


def test_paths():
    sys.path.insert(0,str(HERE/"control"))
    import publish_control as m
    rows,blocks = [],{}
    for n in range(3,8):
        valid = n%2==0
        flags = [] if valid else ["SYNTHETIC"]
        q = dict(n=n,basis=5,verified_low_modes=valid,flags=flags,path=[],termination={},
                 trial_paths={k:[] for k in m.SECTORS},pre_rotation=[0]*5,replica=[0]*5,
                 replay={},dipole=dict(status="UNCOVERED",dimension=None),crosscheck={},
                 connected={},diagnostics={})
        limits = dict(S=8,J=4,T=12)
        for k in m.SECTORS:
            q["termination"][k] = dict(completed=limits[k],rank=limits[k],termination="numerical_deflation",
                                        closure_residual=0,basis_hash="fabricated")
            q["replay"][k] = dict(blocks=list(range(1,limits[k]+1)),basis_hash="fabricated",closure=0,
                                  flags=[],projector_differences=[0]*10)
            q["diagnostics"][k] = dict(closed=True,residual=0,drift=1,discrepancy=0,connected=.5,
                                        drift_depths=[4,8] if k=="S" else [2,4] if k=="J" else [8,12])
            q["connected"][k] = dict(norm=1,weights=[.5])
        q["connected"]["Tpair"] = dict(norm=2,weights=[.25])
        q["quadrupoles"] = dict(initial_defect=0,density_norm=1,dot=-2)
        for d in m.DEPTHS:
            actual = {k:min(d,limits[k]) for k in m.SECTORS}
            j,t = 10+n-actual["J"],9*n-actual["T"]
            s = None if d==1 else 20+n*n-actual["S"]
            if n==7 and d==1:
                j = -2
            row = dict(depth=d,vacuum=0,s=s,j=j,t=t,actual=actual,
                       DS_J=None if not s else 2*s/j,DS_T=None if not s else 3*s/t,
                       ratio=2*t/(3*j) if j>0 else None)
            q["path"].append(row)
            for k,roots in (("S",[0,s] if s else [0]),("T",[t,t+5]),("J",[j,j+1])):
                q["trial_paths"][k].append(dict(actual=actual[k],depth=d,roots=roots[:actual[k]],label_rank=actual[k]))
        for key in ("DS_J","DS_T","ratio"):
            q["crosscheck"][key] = dict(trial=row[key],reference=row[key])
        q["coverage"] = [5,5]
        q["reference"] = dict(modes=[dict(E=v) for v in [0,s,j,t,300]],
              indices=dict(S=[0,1] if valid else [],J=[2],T=[3]),
              probes={k:dict(weights=[0.,0.,0.,v,0.]) for k,v in (("T",.5),("Tpair",.25))} if valid else {})
        rows.append(q)
        second = q["path"][1]
        blocks[n] = {"anchor":{"roots":{"J2":[second["j"],second["j"]+1]}},
                     "pole":{"levels":{"stress2":{"roots":[second["t"],second["t"]+5]},
                                       "shared2":{"roots":[0,second["s"]+(1 if n==5 else 0)]}}}}
    files,primary,detail = m.tables(rows,blocks)
    files["quadrupoles.csv"] = m.quadrupoles(rows)
    need([i[4] for i in primary[1:]]==[True,True,False,True,True])
    need("闭合余量" in m.report(primary,detail).decode("utf-8"))
    def read(name):
        return list(csv.DictReader(io.StringIO(files[name+".csv"].decode("utf-8-sig"))))
    summary,path,detail,cross,quad = map(read,("dimensions","depths","diagnostics","cross-space","quadrupoles"))
    need(list(map(len,(summary,path,detail,cross,quad)))==[5,50,15,20,5])
    for i,q in enumerate(rows):
        n = q["n"]
        need(summary[i]["verified_low_modes"]==str(n%2==0))
        need(summary[i]["depth2_matches"]==str(n!=5))
        need(float(summary[i]["DeltaS_J"])==2*(12+n*n)/(6+n))
        need(float(summary[i]["DeltaS_T"])==3*(12+n*n)/(9*n-12))
        need(quad[i]["reference_full"]==("0.5" if n%2==0 else ""))
        need(quad[i]["reference_pair"]==("0.25" if n%2==0 else ""))
        need(float(quad[i]["cosine"])==-1.)
        need([r["sector"] for r in detail[3*i:3*i+3]]==["S","J","T"])
        need([int(r["completed"]) for r in detail[3*i:3*i+3]]==[8,4,12])
        need([r["consistent"] for r in cross[4*i:4*i+4]]==["True",str(n!=5),"True","True"])
        for line,step in zip(path[10*i:10*i+10],q["path"]):
            need(line["requested"]==str(step["depth"]))
            need(all(line["actual_"+k]==str(step["actual"][k]) for k in m.SECTORS))
            for name,key in (("DeltaS_J","DS_J"),("DeltaS_T","DS_T"),("scale_ratio","ratio")):
                need(line[name]==("" if step[key] is None else str(step[key])))
    for key in ("DS_J","DS_T","ratio","s","t","j","depth"):
        broken = deepcopy(rows[0])
        broken["path"][-1][key] += 2
        refuse(m.validate,broken)
    broken = deepcopy(rows[0])
    broken["verified_low_modes"] = True
    refuse(m.validate,broken)
    broken = deepcopy(rows[1])
    broken["trial_paths"]["J"][1]["actual"] += 1
    refuse(m.validate,broken)
    broken = deepcopy(rows[1])
    broken["crosscheck"]["DS_J"] = dict(trial=70,reference=70)
    refuse(m.validate,broken)
    broken = deepcopy(rows[1])
    broken["reference"]["modes"][1]["E"] += 1
    refuse(m.validate,broken)
    broken = deepcopy(rows[0])
    broken["quadrupoles"]["density_norm"] = 0
    refuse(m.quadrupoles,[broken])
    fig = m.figures(rows)
    points = json.loads(fig["control-points.json"])
    for pane,key in ((2,"DS_J"),(3,"DS_T")):
        for series,index in zip(points[pane]["series"],(-1,3,2,1)):
            need(series["points"]==[[r["n"],r["path"][index][key]] for r in rows])
    return fig


def run(mode,ticket):
    need(mode in ("block","control") and ticket.isdigit() and 0<int(ticket)<100)
    target = HERE.parent.parent/"scratch/so3_deep"/("synthetic"+mode+ticket)
    need(not target.exists())
    target.mkdir()
    # These images are never used as physical output.
    import artifacts
    original = artifacts.chart
    def marked(prefix,panels,heading,subtitle,note):
        return original(prefix,panels,"Synthetic test    /    "+prefix,"Manufactured coordinates only. No physical results.",note)
    artifacts.chart = marked
    fig = test_columns() if mode=="block" else test_paths()
    need(fig[mode+".pdf"].startswith(b"%PDF-") and fig[mode+".png"].startswith(b"\x89PNG"))
    planes = json.loads(fig[mode+"-points.json"])
    need(len(planes)==4 and all(p["series"] for p in planes))
    for name,data in fig.items():
        with (target/name).open("xb") as out:
            out.write(data)
    with tempfile.TemporaryDirectory(dir=target) as path:
        dest = Path(path)/"test"
        args = (dest,Path(path)/"test.json","synthetic.zip",{},fig,[])
        need(bundle(*args)==digest((dest/"synthetic.zip").read_bytes()))
        refuse(bundle,*args)
    count = REJECTIONS
    names = ["test_publication.py","artifacts.py","publish_block.py","control/publish_control.py"]
    commit = subprocess.check_output(["git","rev-parse","HEAD"],cwd=HERE).decode().strip()
    pins = {}
    for name in names:
        data = (HERE/name).read_bytes()
        need(data==subprocess.check_output(["git","cat-file","blob",
            commit+":experiments/so3_deep/"+name],cwd=HERE))
        pins[name] = digest(data)
    technical = dict(schema="manufactured-artifacts/2",name=mode,rejected=count,
                      commit=commit,source_hashes=pins,
                      hashes={k:digest(v) for k,v in fig.items()})
    with (target/"receipt.json").open("xb") as out:
        out.write(pretty(technical))
    print("SYNTHETIC",mode,count,digest(pretty(technical)))


if __name__=="__main__":
    run(*sys.argv[1:])
