"""Authenticated join of the four raw streams and the four independent audit records."""
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
import af
import af_verify


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def run(label, inputs, out):
    assert label == "afjoin" and set(af.JOBS) == set(af_verify.JOBS)
    assert set(inputs) == set(af.JOBS) | {"proof_"+k for k in af.JOBS}
    reviewed = {}
    streams = {}
    for k in af.JOBS:
        src = inputs[k]
        proof = inputs["proof_"+k]/"audit.json"
        audit = json.loads(proof.read_bytes())
        assert audit["schema"] == "so3-n12-af-independent-audit/1"
        assert audit["label"] == k and audit["ok"] is True and audit["phase"] == "complete"
        assert audit["raw_sha256"] == sha(src/"raw.npz")
        assert audit["summary_sha256"] == sha(src/"summary.json")
        assert audit["config_sha256"] == sha(Path(af.__file__).with_name("af.json"))
        assert audit["replayed_groups"] == len(audit["groups"]) == af.G
        with np.load(src/"raw.npz", allow_pickle=False) as z:
            data, diag, keys = z["data"], z["diag"], z["keys"]
            for j, row in enumerate(audit["groups"]):
                assert j == row["group"] and row["key"] == keys[j].tolist()
                assert row["bounds_verified"] and row["byte_replay_verified"]
                for name, array in (("data", data), ("diag", diag)):
                    tag = name+"_sha256"
                    assert sha256(array[j].tobytes()).hexdigest() == row[tag] == row["replay_"+tag]
        streams[k] = src
        reviewed[k] = dict(raw=audit["raw_sha256"], summary=audit["summary_sha256"],
                           proof=sha(proof), groups=af.G)
    result = af.aggregate({k: src/"raw.npz" for k, src in streams.items()})
    af_verify.check_combined(streams, result)
    with (out/"af.json").open("x") as f:
        json.dump(result, f, allow_nan=False, sort_keys=True)
    with (out/"audit.json").open("x") as f:
        json.dump(dict(verified=True, streams=reviewed, sha256=sha(out/"af.json")), f)
