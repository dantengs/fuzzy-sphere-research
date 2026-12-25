"""Only the reviewed Julia commands can execute. No observables enter the receipt."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time

def guard(test):
    if not test:
        raise ValueError("control check failed")

root=Path(__file__).resolve().parents[1]/"ed"
sector,mode,julia,prev=sys.argv[1:]
julia=Path(julia)
script,pin={
    "boundary":("onegap.jl","4b38d211788554bb598158ecfc089fcd439865bc"),
    "vector":("vector.jl","d138b4d0245e42770053b0930b866b59e44241ef")
}[sector]
guard(len(os.sched_getaffinity(0))==1)
src=root/sector/script
here=Path.cwd()
cmd=[julia/"runtime/julia-1.11.7/bin/julia","--startup-file=no","--history-file=no",
     "--compiled-modules=no","--threads=1","--project="+str(julia/"project-r4")]
if mode=="precheck":
    cmd.extend([root/"timing.jl","--check",src,here/"pre"])
elif mode=="verify":
    cmd.extend([src,here/"cold",pin,"2"])
elif mode=="timing":
    guard(Path(prev).is_absolute() and Path(prev).is_dir())
    cmd.extend([root/"timing.jl",src,Path(prev),here/"ready"])
else:
    raise ValueError("mode")
def write(path,d):
    with Path(path).open("x",encoding="utf8") as f:
        f.write(json.dumps(d,sort_keys=True,separators=(",",":"))+"\n")
write("argv",list(map(str,cmd)))
with open("launch.out","xb") as out, open("launch.err","xb") as err:
    start=time.perf_counter_ns()
    child=subprocess.run(cmd,stdin=subprocess.DEVNULL,stdout=out,stderr=err)
    elapsed=time.perf_counter_ns()-start
write("launch.exit",child.returncode)
guard(child.returncode==0 and not Path("launch.out").stat().st_size and not Path("launch.err").stat().st_size)
def check_reference(directory,check=False):
    v=sector=="vector"
    name="check.csv" if v and check else "reference.csv"
    guard(directory.is_dir() and not directory.is_symlink() and {p.name for p in directory.iterdir()}=={name})
    f=directory/name
    guard(f.is_file() and not f.is_symlink())
    a="A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A"
    b="E6DBCDB4DF1CF654E14CCC5CA366E7A9E2942D1682D4D0E8ED5737FFB4927D86"
    meta=["meta",pin,b if v else a,"1.11.7","2.0.1","check" if check else "2",
          "5","5","3.160" if v else "3.16","9.5","2.0","absolute_total"]
    meta+=["sum_mi_Di_over_sqrt10","half_beta","1","0","-1","4b38d211788554bb598158ecfc089fcd439865bc",a] if v else ["D","sum_Di_over_sqrt5","half_beta"]
    rows=["meta","assembly"]+(["trial","restriction"] if v else [])
    rows+=["check"] if check else (["vector"] if v else ["global","odd","gap"])+["finite","complete"]
    data=f.read_bytes()
    table=list(csv.reader(data.decode("ascii").splitlines()))
    guard([row[0] for row in table]==rows and table[0]==meta)
    guard(data.endswith(b"check,pass\n" if check else b"complete\n"))
    return data
def parse(name,keys):
    with (here/"ready"/name).open(encoding="ascii",newline="") as f:
        rows=list(csv.reader(f))
    guard(rows and rows[0]==["workload","repeat","elapsed_ns"] and len(rows)==1+4*len(keys))
    values={key:[] for key in keys}
    for i,(key,number,ns) in enumerate(rows[1:]):
        guard(key==keys[i%len(keys)] and number==str(1+i//len(keys)) and ns.isdecimal() and 0<int(ns)<2**63)
        values[key].append(int(ns))
    return values
record=dict(mode=mode,sector=sector,stage="fine",status="ok")
if mode=="precheck":
    check_reference(here/"pre"/"check",True)
elif mode=="verify":
    check_reference(here/"cold")
    guard(0<elapsed<2**63)
    write("cold_ns",elapsed)
else:
    cold=json.loads((Path(prev).parent/"cold_ns").read_text())
    guard(type(cold) is int and 0<cold<2**63)
    previous=check_reference(Path(prev))
    for directory in ["warmup","run1","run2","run3","run4"]:
        guard(check_reference(here/"ready"/directory)==previous)
    t={"fresh_wall":[cold],"warm_wall":parse("timing.csv",["reference"])["reference"]}
    if sector=="boundary":
        ready=here/"ready"
        record["optional"]="failed"
        try:
            guard((ready/"spectrum.status").read_bytes()==b"PASS\n")
            guard(not (ready/"spectrum_error.txt").exists())
            for k in ("warmup","run1","run2","run3","run4"):
                path=ready/("global_"+k+".f64")
                guard(path.is_file() and not path.is_symlink() and path.stat().st_size==8*252*253)
            t.update(parse("spectrum_timing.csv",["global_assembly","global_diagonalize","global_write","global_validate"]))
            record["optional"]="ok"
        except (OSError,ValueError,csv.Error):
            pass
    record["timings_ns"]=t
write("receipt.json",record)
