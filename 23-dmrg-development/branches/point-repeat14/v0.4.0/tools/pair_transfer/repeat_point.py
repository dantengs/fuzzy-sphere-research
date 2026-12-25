"""Frozen control vs native rectangular transfer with one loose return."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import anchor
from anchor import need,sha

BASE=anchor.ROOT+"pair-repeat14-1223"
CAMPAIGN=Path(anchor.ROOT)/"v0.4.0/calibration-n14-01"
SOURCE=CAMPAIGN/"hi/pair"
G0=1.090370622536859
G=1.081747608217717
RAW={
    "hi/pair/result.json":"c15af9c6294618edf56501bf7510950a06fe55914891772194d237d3436c0dc6",
    "hi/pair/input.json":"32619662f89f7e4e16ffdcc0854b58ee3b873a11a8e8cf30a3bbd490545859f7",
    "priorp/plan.json":"525c3d976cfe286b1aac6f2f4d03f4ed539b5cd5115664ad8d9ee216982e7773",
    "priors/N14.json":"4ad3a14aae5dfc534e313ab26ff0d3ed03628250be5fc025c1546c1c1b972162",
}
MANIFEST="95fbaacf8d7c353fc33a9ba8e222332cb5885cae430f0c769ff5194c69f10b00"
TENSOR="fb0225688a9c35f5fb680b5f9370a3a8c89a8a05eedc8e9b1995793eea3e8019"
BUNDLES={"a1":"e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac",
         "b2":"49e817a1533fc4caeeaf8be897dec6eb9706d7d7ff78e8fe68a99c0e1a3c1a38"}
SVD="103de242323a2d9e78f0f09de9a7acffa2a69685361d4577c9475f9743cef720"


def validate14(raw,manifest):
    need({k:sha(v) for k,v in raw.items()}==RAW and sha(manifest)==MANIFEST,
         "changed N14 parent or plan")
    src=json.loads(raw["hi/pair/result.json"])
    plan=json.loads(raw["priorp/plan.json"])
    parent=json.loads(manifest)
    cfg=src["identity"]
    last=src["rows"][-1]
    need(src["manifest"]==MANIFEST and parent["sha256"]==TENSOR
         and parent["schema"]=="spin-dmrg-v0.4.0/1"
         and parent["generation"]=="generation_00000008" and not parent["rev"]
         and cfg==parent["identity"] and src["records"]==parent["history"]
         and len(src["records"])==8 and src["records"][-1]["direction"]=="left"
         and cfg["plan"]==RAW["hi/pair/input.json"] and cfg["job"]=="44473"
         and cfg["phase"]==plan["parent"]=="hi" and cfg["role"]=="pair"
         and cfg["threads"]==16 and cfg["M"]==[1800,3000] and cfg["penalty"]==8
         and (cfg["init"],cfg["extra"],cfg["seed"])==(1280,1600,1340702)
         and cfg["g"]==last["g"]==G0 and cfg["N"]==plan["N"]==14
         and plan["g"]==G and plan["caps"]["pair"]==[6000] and plan["pair_threads"]==32
         and plan["proof_sha"]==RAW["priors/N14.json"]
         and plan["parent_hashes"]["pair"]==RAW["hi/pair/result.json"]
         and plan["extension"]==BUNDLES["a1"] and plan["local_tolerance"]==1.e-9
         and plan["readout"]=="boundary" and plan["cache_mib"]==96,"unexpected parent settings")
    return dict(N=14,g=G,generation=8,job="44473",origin=str(SOURCE),manifest=MANIFEST,tensor=TENSOR,
                old={k:last[k] for k in ("g","energy","slope","L2")})


def prepare():
    info=json.loads(Path("revision.json").read_bytes())
    need(info["transfer"] and info["repeat"] and info["library"]==anchor.LIB
         and info["order"]=="ab","unexpected trial")
    if info["N"] in anchor.TASKS:
        return anchor.prepare()
    need(info["N"]==14,"unsupported size")
    folder=SOURCE/"checkpoints/generation_00000008"
    raw={k:(CAMPAIGN/k).read_bytes() for k in RAW}
    manifest=(folder/"manifest.json").read_bytes()
    spec=validate14(raw,manifest)
    for name,data in raw.items():
        with Path("logs",name.replace("/","-")).open("xb") as f:
            f.write(data)
    anchor.freeze(folder,manifest,spec)


def select(spec,info,prior,mode):
    from spin_dmrg import truncate
    from svd_retry import checked_svd,svd
    from trial import source,digest
    import svd_retry
    need(digest(source(mode)/"bundle.sha256")==BUNDLES[mode] and digest(svd_retry.__file__)==SVD
         and info["order"]=="ab" and truncate.svd is svd,"wrong provider")
    truncate.svd=checked_svd
    if spec["N"]==14:
        need(spec["manifest"]==MANIFEST and spec["tensor"]==TENSOR and prior["job"]=="44473"
             and spec["g"]==G and prior["g"]==G0,"wrong N14 anchor")
        return 6000,32
    return prior["cap"],prior["threads"]


def assess(a,b):
    from compare import distance
    x,y=a["identity"],b["identity"]
    keys=("parent","N","g","cap","job","threads","seed","init","extra","tol","budget","source","inputs")
    need(all(x[k]==y[k] for k in keys) and (x["mode"],y["mode"])==("a1","b2")
         and (x["bundle"],y["bundle"])==tuple(BUNDLES.values())
         and "first_tol" not in x and y["first_tol"]==1.e-6,"unmatched inputs")
    limits=dict(energy=1.e-6,L2=1.e-6,slope=1.e-5)
    delta={k:distance(a["rows"][-1][k],b["rows"][-1][k]) for k in limits}
    ratio=b["peak_kib"]/a["peak_kib"]
    need(all(delta[k]<=v for k,v in limits.items()) and ratio<=1.05,"precision or RSS gate")
    return dict(delta,peak_ratio=ratio)


def extras(n):
    files=anchor.files(n) if n!=14 else [k for k in anchor.files(6) if k.startswith(anchor.HERE)]
    return files+[anchor.HERE+k for k in ("repeat_point.py","REPEAT.md","TOLERANCE.md")]+[
        "v0.4.0/scripts/cal14/svd_retry.py"]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag",nargs="?")
    p.add_argument("--sha")
    p.add_argument("--n",type=int,choices=(6,8,10,14))
    group=p.add_mutually_exclusive_group()
    group.add_argument("--prepare",action="store_true")
    group.add_argument("--submit",action="store_true")
    group.add_argument("--collect")
    args=p.parse_args()
    if args.prepare:
        prepare()
    else:
        sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"env_path"))
        import cluster
        need(args.tag,"missing tag")
        if args.collect:
            cluster.submit.ROOT=BASE
            cluster.collect.fetch(args.tag,args.collect,cluster.ROOT/"v0.4.0/results_cluster/pair_repeat14",False)
        else:
            need(args.n and args.sha,"missing size or commit")
            args.edge=False
            args.order="ab"
            args.build="build01"
            args.library=anchor.LIB
            cluster.stage(args,base=BASE,extra=extras(args.n),transfer=True,repeat=True)
