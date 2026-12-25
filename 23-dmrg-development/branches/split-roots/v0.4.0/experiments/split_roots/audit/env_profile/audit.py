"""Rebuild the two-root timings and check the published small-N receipts."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from env_reuse.table import digest, read, verify_receipts


def check(ok, path):
    if not ok:
        raise ValueError(f"inconsistent cold-pair control: {path}")


def smoke(root,log):
    manifest = root.parent/"package-01"/"bundle.sha256"
    inputs = (root/"inputs.sha256").read_text()
    observed = [json.loads(line.split(" ",1)[1]) for line in log.splitlines()
                if line.startswith("WRAPPER_OK ")]
    plugins = [json.loads(line.split(" ",1)[1]) for line in log.splitlines()
               if line.startswith("PAIR_EXTENSION ")]
    check(len(plugins)==len(observed)==2 and observed[0]["rows"]==observed[1]["rows"] and
          "RuntimeError: extension identity differs" in log and "ValueError: usage: worker.py" in log,root)
    for src,budget,row,plugin in zip(("s14","s12"),(32,96),observed,plugins):
        check(row["provider"]==src and row["budget"]==budget<<20 and plugin["coupling_mib"]==budget and
              plugin["bundle"]==digest(manifest) and row["channels"]==plugin["channels_sha256"] and
              row["channels"]+"  "+src+"/v0.4.0/spin_dmrg/channels.py" in inputs and
              len(row["rows"])==2 and max(item["error"] for item in row["rows"])<1e-8,src)


def collect(folder):
    cfg = read(folder/"config.json")
    r = read(folder/"result.json")
    n = cfg["N"]
    history = []
    for gen,direction in enumerate(("right","left"),1):
        folder2 = folder/"checkpoints"/f"generation_{gen:08d}"
        check(digest(folder2/"manifest.json")== (folder2/"COMPLETE").read_text(),folder2)
        m = read(folder2/"manifest.json")
        check(m["identity"]==cfg and m["history"][:-1]==history and len(m["history"])==gen,folder2)
        history = m["history"]
        one = history[-1]
        edge = r["edges"][gen-1]
        check(one["direction"]==direction and one["cap"]==cfg["cap"] and
              len(one["records"])==n-1 and edge["energy"][0]<edge["energy"][1],folder2)
        check(max(abs(e+8*l-a) for e,l,a in zip(edge["energy"],edge["L2"],one["aux"]))<1e-8,folder2)
    rows = [row for one in history for row in one["records"]]
    check([x["aux"] for x in rows]==r["aux"] and sum(x["napply"] for x in rows)==r["actions"] and
          max(max(x["residual"]) for x in rows)==r["max_local"]<=1e-9,folder)
    for key in ("env","setup","solve"):
        check(math.isclose(sum(x[key] for x in rows),r["totals"][key],abs_tol=1e-8),folder)
    if n<=8:
        for key in ("direct","transfer"):
            check(len(r["checks"][key])==3 and max(r["checks"][key])<1e-8,folder)
    timings = r["totals"]
    check(len(r["profile"])==2 and timings["pre_calls"]==2*(n-3)
          and timings["aux_calls"]==4*(n-1) and timings["rect_calls"]==4*(n-3),folder)
    return cfg,r


def rows(root):
    verify_receipts(root,"receipts.sha256")
    version = (root/"commit").read_text().strip()
    source = digest(root/"inputs.sha256")
    for job in (root/"jobs").read_text().splitlines():
        status = (root/"logs"/(job+".final")).read_text()
        log = (root/"logs"/f"env-{job}.out").read_text()
        if "JobState=COMPLETED " not in status:
            print("Incomplete job, see original log",job,file=sys.stderr)
            continue
        if "FINISHED smoke" in log:
            check(source in log,job)
            smoke(root,log)
            print("Verified original providers and wrapper guards",job,file=sys.stderr)
            continue
        check(source in log and "PASS " in log and "FINISHED profile " in log,job)
        _,_,size,*modes = next(line for line in log.splitlines() if line.startswith("FINISHED ")).split()
        ref = next((key for key in ("frozen","batch","combined") if key in modes),modes[0])
        cfg0,r0 = collect(root/f"N{size}-{job}-{ref}")
        for mode in modes:
            folder = root/f"N{size}-{job}-{mode}"
            cfg,r = collect(folder)
            check(cfg["mode"]==r["mode"]==mode and str(cfg["N"])==size and cfg["source"]==version and
                  all(cfg[k]==cfg0[k] for k in ("N","g","threads","seed","init","extra","space","tol","cap")),folder)
            if mode in ("frozen","attached","wide"):
                check(cfg["frozen_source"]==(root/"edge.commit").read_text().strip(),folder)
            if mode in ("attached","wide"):
                inputs = (root/"inputs.sha256").read_text()
                check(len(cfg["hashes"])==8 and all(f"{sha}  overlay/{name}" in inputs
                      for name,sha in cfg["hashes"].items()),folder)
                check(cfg["options"]["coupling_bytes"]==(96 if mode=="wide" else 32)<<20,folder)
            def delta(x,y):
                check(len(x)==len(y),folder)
                diff = [abs(a-b) for a,b in zip(x,y)]
                check(all(math.isfinite(d) for d in diff),folder)
                return max(diff)
            differences = dict(slope=delta(r["slope"],r0["slope"]),
                aux=max(delta(u,v) for u,v in zip(r["aux"],r0["aux"])))
            for k in ("energy","L2"):
                differences[k] = max(delta(a[k],b[k]) for a,b in zip(r["edges"],r0["edges"]))
            check(max(differences.values())<1e-8,folder)
            if mode=="wide" and ref=="attached":
                check(max(differences.values())==0 and r["actions"]==r0["actions"],folder)
            t = r["totals"]
            record = dict(job=job,mode=mode,N=size,threads=cfg["threads"],g=cfg["g"],cap=cfg["cap"],
                          init=r["init"]["init_s"],sweep=t["sweep_s"],readout=r["readout_s"],
                          MiB=r["peak_kib"]/1024,final_MiB=r["final_peak_kib"]/1024,
                          cores=t["sweep_cpu"]/t["sweep_s"],actions=r["actions"],residual=r["max_local"])
            record.update({k:t.get(k,0) for k in ("env","pre_s","rect_s","image_s","preselect_s","aux_s",
                          "physical_s","setup","solve","tiles","coupling_misses","recoupling_misses",
                          "memo_hits","memo_evictions","map_hits","map_evictions")})
            record.update({k+"_cores":t[k+"_cpu"]/t[k+"_s"] for k in
                           ("pre","rect","image","aux","physical","solver","flush")})
            record.update(reference=ref,**{"delta_"+k:v for k,v in differences.items()})
            yield record


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("roots",nargs="+",type=Path)
    writer = None
    for root in parser.parse_args().roots:
        for row in rows(root):
            if writer is None:
                writer = csv.DictWriter(sys.stdout,fieldnames=list(row),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
