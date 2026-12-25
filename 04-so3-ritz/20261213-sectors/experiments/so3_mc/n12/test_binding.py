"""Nonphysical fault injection for scheduler identity and input pairing."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import engine


def tests(root):
    results = {}
    files = {"experiments/so3_mc/n12/"+k: engine.digest(k.encode())
             for k in ("direct.py","direct_verify.py","direct.json")}
    inputs, jobs, proofs = {}, {}, {}
    for i, label in enumerate(("dmain","drep")):
        node = "fake"+str(i)
        src = dict(label=label, receipt="source"+label, node=node, slurm=str(100+i))
        job = dict(entry="direct_verify", inputs={label: src.copy()}, files=files.copy(), nodes=node)
        proof = dict(slurm_job_id=str(200+i), node=node+".local", slurm_node=node, status="PASS",
                     phase="COMPLETE", label=label, verification_only=True, certifies_physical_spectrum=False,
                     validator_sha256=files["experiments/so3_mc/n12/direct_verify.py"],
                     replayed={k:64 for k in ("f1","f2","j1","j2")})
        path = root/"scratch"/"so3_blind"/label/"freeze.json"
        path.parent.mkdir(parents=True)
        data = json.dumps(dict(job=job)).encode()
        path.write_bytes(data)
        inputs[label] = src
        inputs["proof_"+label] = dict(label=label, root=str(root), freeze=engine.digest(data),
                                      receipt="audit"+label, node=node, slurm=str(200+i))
        jobs[label], proofs[label] = job, proof
    base = dict(entry="direct_join",inputs=inputs,files=files)
    engine.direct_links(base,"directjoin")
    results["valid_dual_inputs"] = "ACCEPT"

    def reject(name, check):
        try:
            check()
        except ValueError:
            results[name] = "REJECT"
            return
        raise AssertionError(name)

    for i, label in enumerate(("dmain","drep")):
        job, proof = jobs[label], proofs[label]
        node, number = "fake"+str(i), str(200+i)
        engine.direct_links(job,label)
        engine.direct_pair(job,label,node,number,proof,inputs[label])
        results[label+"_valid"] = "ACCEPT"
        for key, value in dict(node="elsewhere", slurm_job_id="600", label="foreign", phase="STARTED",
                               verification_only=False, certifies_physical_spectrum=True,
                               status="FAILED", slurm_node="fake-other", validator_sha256="different",
                               replayed={"f1":64}).items():
            broken = {**proof, key:value}
            reject(label+"_"+key, lambda: engine.direct_pair(job,label,node,number,broken,inputs[label]))
        reject(label+"_wrong_source",lambda: engine.direct_pair(
            job,label,node,number,proof,dict(inputs[label],receipt="tampered")))
        reject(label+"_wrong_requested_node",lambda: engine.direct_links(dict(job,nodes="other"),label))
        for key, value in dict(slurm="100",node="different",receipt="sourcedmain",freeze="broken").items():
            broken = deepcopy(base)
            broken["inputs"]["proof_"+label][key] = value
            reject(label+"_pair_"+key,lambda: engine.direct_links(broken,"directjoin"))
        broken = deepcopy(base)
        broken["inputs"][label]["receipt"] = "new_lookalike"
        reject(label+"_switched",lambda: engine.direct_links(broken,"directjoin"))
    broken = deepcopy(base)
    broken["files"]["experiments/so3_mc/n12/direct.py"] = "altered"
    reject("source_drift",lambda: engine.direct_links(broken,"directjoin"))
    assert len(results) == 38
    return results


if __name__ == "__main__":
    assert __debug__ and sys.flags.isolated
    base = engine.ROOT/"scratch"/"so3_n12"
    with tempfile.TemporaryDirectory(dir=base, prefix="mock_nodes_") as temp:
        verdicts = tests(Path(temp))
    print(json.dumps(dict(synthetic=True, engine=engine.digest(Path(engine.__file__).read_bytes()),
                          script=engine.digest(Path(__file__).read_bytes()), cases=verdicts), indent=2))
