"""Pin public parents by their original result, manifest and tensor digests."""
from hashlib import sha256
import io
import json
from pathlib import Path
import shutil
import tarfile

HERE="v0.4.0/tools/pair_transfer/"
BASE="/work/example/dqcp_dmrg/pair-transfer-1223"
SUPPORT_BASE="/work/example/dqcp_dmrg/pair-support-1224"
COMBINED_BASE="/work/example/dqcp_dmrg/pair-combined-1224"
COMBINED_NODE="example-node-384-1"
SUPPORT_NODE="example-node-384-4"
NODES={"c":SUPPORT_NODE,"d":"example-node-384-1","e":"example-node-384-2"}


def combined_inputs(n):
    need(n in TASKS,"unknown size")
    return ("azza" if n==10 else "az"),[HERE+"COMBINED.md"]


def support_inputs(n,trial="c"):
    need(trial in NODES,"unknown enrichment policy")
    proof=[HERE+"SUPPORT.md",HERE+"pair_support.py"]
    if trial!="c":
        proof.append(HERE+{"d":"OUTBOUND.md","e":"PARTIAL.md"}[trial])
    return ("a"+2*trial+"a" if n==10 else "a"+trial),proof


def restricted(mode,sweep_index):
    """Zero-based sweep index, always starting on the left of a verified parent."""
    return 0<=sweep_index<{"c":2,"d":1}.get(mode[0],0)


def directions_budget(mode,sweep_index,full):
    need(type(full) is int and full>0 and sweep_index>=0,"invalid expansion schedule")
    return (full+3)//4 if mode[0]=="e" and sweep_index<2 else full


ROOT="/work/example/dqcp_dmrg/"
LIB="d8fd49aed1650cf7097dfad38bc5d46fd21c1f60127f2f574ae86cb335b28423"
DMRG="v0.4.0/results_cluster/calibration_n10/dmrg/lo/"
PUBLIC={6:"v0.4.0/results_cluster/env_path/a1-44755.tar.gz",
        8:"v0.4.0/results_cluster/env_path/a2-44756.tar.gz"}
TASKS={
    6:(1.050370622536859,1.051370622536859,128,256,256,4,"44755",2,"env-path-1223/a1/states/a1"),
    8:(1.050370622536859,1.051370622536859,480,1600,1800,8,"44756",2,"env-path-1223/a2/states/a1"),
    10:(.9431,.9441,640,2100,3000,16,"44299",6,"v0.4.0/calibration-n10-01/lo/pair")
}


def need(ok,reason):
    if not ok:
        raise ValueError(reason)


def sha(data):
    return sha256(data).hexdigest()


def files(n):
    source=[PUBLIC[n]] if n in PUBLIC else [DMRG+k for k in ("pair.json","pair/input.json","pair/result.json")]
    return [HERE+k for k in ("PLAN.md","anchor.py","stage.py","transfer.py","compare.py")]+source


def validate(n,source,manifest):
    g0,g,init,extra,cap,nt,job,gen,folder=TASKS[n]
    key=f"generation_{gen:08d}"
    doc=json.loads(manifest)
    if n in PUBLIC:
        with tarfile.open(fileobj=io.BytesIO(source[PUBLIC[n]])) as tar:
            def unpack(name):
                return tar.extractfile("logs/a1/"+name+".json").read()
            cfg=json.loads(unpack("config"))
            obs=json.loads(unpack("result"))["measured"]
            need(cfg["job"]==job and cfg["mode"]=="a1" and cfg["tol"]==1.e-9
                 and unpack(key)==manifest,"wrong small-N receipt")
    else:
        cfg=json.loads(source[DMRG+"pair/input.json"])
        old=json.loads(source[DMRG+"pair.json"])
        result=json.loads(source[DMRG+"pair/result.json"])
        need(cfg["penalty"]==8 and cfg["threshold"]==1.e-9 and cfg["strategy"]=="expand"
             and cfg["krylov"] and old["job"]==old["target_job"]==job and old["point"]=="lo"
             and old["role"]=="pair" and old["N"]==n and old["g"]==g0 and old["passed"]
             and old["fingerprint"]==sha(manifest) and old["generation"]==gen
             and result["identity"]==cfg and result["records"]==doc["history"]
             and cfg["source"]==old["source"],"wrong N10 parent")
        obs=dict(energy=old["energy"],slope=old["slope"],L2=old["angular"])
    need(doc["schema"]=="spin-dmrg-v0.4.0/1" and doc["identity"]==cfg and doc["generation"]==key
         and not doc["rev"] and len(doc["history"])==gen and doc["history"][-1]["direction"]=="left"
         and cfg["N"]==n and cfg["g"]==g0!=g and cfg["seed"]==1200702+10000*n and cfg["space"]==32
         and (cfg["init"],cfg["extra"],cfg["cap"],cfg["threads"])==(init,extra,cap,nt),"incorrect parent")
    need(obs["energy"][0]<obs["energy"][1] and max(map(abs,obs["L2"]))<.01 and
         max(abs(a-e-8*l) for a,e,l in zip(doc["history"][-1]["aux"],obs["energy"],obs["L2"]))<1.e-8,
         "parent boundary")
    return dict(N=n,g=g,generation=gen,job=job,origin=ROOT+folder,manifest=sha(manifest),
                tensor=doc["sha256"],old=dict(g=g0,**obs))


def prepare():
    info=json.loads(Path("revision.json").read_bytes())
    n=info["N"]
    need(info["transfer"] and n in TASKS and info["library"]==LIB,"unexpected invocation")
    gen=TASKS[n][-2]
    folder=Path(ROOT+TASKS[n][-1])/"checkpoints"/f"generation_{gen:08d}"
    source={name:Path(name).read_bytes() for name in files(n)}
    raw=(folder/"manifest.json").read_bytes()
    spec=validate(n,source,raw)
    target=Path("parent/checkpoints")/folder.name
    target.mkdir(parents=True)
    for name in ("COMPLETE","manifest.json","state.npz"):
        with (folder/name).open("rb") as inp,(target/name).open("xb") as out:
            shutil.copyfileobj(inp,out)
    need((target/"manifest.json").read_bytes()==raw and (target/"COMPLETE").read_text()==spec["manifest"]
         and sha((target/"state.npz").read_bytes())==spec["tensor"],"changed parent copy")
    evidence=Path("logs/parent.json")
    with evidence.open("xb") as f:
        f.write(raw)
    path=Path("logs/anchor.json")
    with path.open("x") as f:
        json.dump(spec,f,indent=1,allow_nan=False)
    with Path("parent.sha256").open("x") as f:
        for name in [evidence,path,*sorted(target.iterdir())]:
            print(sha(name.read_bytes()),name.as_posix(),sep="  ",file=f)
    print("PARENT",spec["job"],spec["manifest"],spec["tensor"])


if __name__=="__main__":
    prepare()
