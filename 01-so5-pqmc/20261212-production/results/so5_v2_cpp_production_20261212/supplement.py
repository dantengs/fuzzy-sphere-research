"""Match archived Numba data and direct MP checks to the new complete runs."""
from pathlib import Path
from hashlib import sha256
import json
import sys
import tarfile

import numpy as np

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parents[1]))
from dqcp_v2.verify_compute import digest, TOL, EXACT, CONFIG, read

old = root.parent/'so5_v2_native_cluster_20261211'/'release'/'full'
lib = 'ff57343b9cea55e9e773220359469c3bd05387b438328db5fef1d9b101e0c853'
layer = '3f160b21a4478f9b607aea362b0a9bf833d4ae58ac732b73743228eca082b4c7'


def js(path):
    return json.loads(path.read_text())


def raw_check(a,b,strict=False):
    values = {}
    assert set(a.files)==set(b.files)
    for k in a.files:
        x,y = a[k],b[k]
        assert x.shape==y.shape and x.dtype==y.dtype and np.isfinite(x).all() and np.isfinite(y).all()
        if k.startswith("worst_") and not strict:
            continue
        if strict or k in EXACT or k=="final_collective_step" or x.dtype.kind in "iub":
            np.testing.assert_array_equal(x,y,err_msg=k)
        gap = 0. if np.array_equal(x,y) else float((abs(x-y)/np.maximum(1.,np.maximum(abs(x),abs(y)))).max())
        values[k]=gap
    assert max(values.values()) <= TOL, max((v,k) for k,v in values.items())
    return values


def provenance(record, repeat):
    revision = "release" if repeat else "candidate"
    if record["stage"]=="frozen":
        revision="frozen"
    with tarfile.open(root/(revision+".tar.gz")) as files:
        def filehash(name):
            return sha256(files.extractfile("dqcp_v2/"+name).read()).hexdigest()
        for name,h in record["source_sha256"].items():
            assert filehash(name)==h
        driver = digest(root/'benchmark_compute.py') if revision=='frozen' else filehash("benchmark_compute.py")
        assert driver==record["execution"]["driver_sha256"]
    assert record["library_sha256"]==layer
    if record["execution"]["sampling"]=="cpp":
        assert record["execution"]["compute"]["compute_library_sha256"]==lib


def current(n):
    all_raw, results = {},{}
    for mode in ("numba","python","auto","cpp"):
        sub = root/"current"/mode/"points"/f"N{n}_g1.0"
        doc = js(sub/f"N{n}_g1.0_main.json")
        assert doc["status"]=="COMPLETED_CURRENT_ARM" and doc["completed_chain_ids"]==[0,1]
        for entry in doc["checkpoint_files"]:
            cid,=entry["chain_ids"]
            info=entry["execution_backend"]
            effective="cpp" if mode in ("auto","cpp") else "python"
            assert info["layer_backend"]==("numba" if mode=="numba" else "cpp")
            assert info["sampler_backend"]==info["measurement_backend"]==effective
            if effective=="cpp":
                assert info["compute_library_sha256"]==lib
            f = sub/f"N{n}_g1.0_main_raw"/Path(entry["path"]).name
            assert digest(f)==entry["sha256"]
            all_raw[mode,cid]=f
    for a,b in (("numba","python"),("python","cpp"),("auto","cpp")):
        for c in (0,1):
            with np.load(all_raw[a,c]) as x, np.load(all_raw[b,c]) as y:
                results[f"{a}_{b}_c{c}"]=raw_check(x,y,strict=a=="auto")
    return results


def verify_previous(case):
    ref=old/case/"baseline"
    prior=js(ref/"timing.json")
    dest=root/"releasecheck"/case/"guarded"
    latest=read(dest)
    assert prior["backend"]=="numba"
    for key in CONFIG:
        if key not in ("backend","bridge","green","library_sha256"):
            assert latest[key]==prior[key]
    comparison={}
    for kind in ("trace","checkpoint"):
        file=kind+".npz"
        assert digest(ref/file)==prior[kind+"_sha256"]
        with np.load(ref/file) as x, np.load(dest/file) as y:
            comparison[kind]=raw_check(x,y)
    return comparison


def audit(i):
    n=(8,12)[i%2]
    case=f"N{n}_r{i//2}"
    folder=root/"full"/case
    report=js(folder/"comparison.json")
    assert report["passed"]
    records=report["records"]
    for k,rec in records.items():
        provenance(rec,k.endswith("_repeat"))
    previous=verify_previous(case)
    # The earlier saved high-condition fields must also be the current frozen inputs.
    with np.load(folder/"frozen"/"checkpoint.npz") as data:
        for ci,cid in enumerate(data["chain_ids"]):
            entry=js(root/("precision_%d.json"%(cid if n==8 else cid+4)))
            assert entry["passed"] and entry["compute"]["compute_library_sha256"]==lib
            assert entry["field_sha256"]==sha256(data["worst_max_condition_fields"][ci].tobytes()).hexdigest()
            assert entry["sweep"]==data["worst_max_condition_sweeps"][ci]
    direct={}
    for label in ("worst","absolute"):
        evidence=js(root/f"{label}_{i}.json")
        assert evidence["passed"] and evidence["exact_trajectory_replay"] and evidence["guard_sha256"]==lib
        point=(evidence["measurement_zero_based"],records["frozen"]["chain_ids"].index(evidence["chain"]),
               evidence["pair_index"])
        for stage,name in (("frozen","python"),("spin","spin"),("guarded","guarded")):
            with np.load(folder/stage/"trace.npz") as t:
                assert t["pair_"+evidence["channel"]][point]==complex(*evidence["results"][name]["value"])
        direct[label]={k:v["vs80"]["max_scaled"] for k,v in evidence["results"].items()}
    return dict(case=case, numba=previous, direct=direct, events=records["guarded_repeat"]["execution"]["events"],
                elapsed={k:r["elapsed_s"] for k,r in records.items()})


if __name__=="__main__":
    if sys.flags.optimize:
        raise ValueError("run without -O")
    saved=js(root/"precision_6.json")
    assert saved["passed"] and saved["cpp"]["dd"]==[0]
    result=dict(cases=[audit(i) for i in range(4)],current={n:current(n) for n in (8,12)})
    (root/"supplement.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("Verified all stages, historical checkpoints, direct products and CLI cases.")
