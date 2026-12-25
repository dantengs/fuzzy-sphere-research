"""One locked N=5 confirmation. Called one stage at a time by fresh5.sh."""
import hashlib
import json
from pathlib import Path
import sys

out = Path("score/fresh01")
old = Path("pq01")
parts = [13, 13, 13, 13, 12]


def require(ok):
    if not ok:
        raise ValueError("confirmation contract violated")


def read(path):
    return json.loads(Path(path).read_text())


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, allow_nan=False, sort_keys=True, separators=(",", ":"))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare():
    release = read("score/go5.json")
    require(release["code_sha256"] == digest("score/fresh5.lock")
            and release["primary"] == "E" and release["independent_review"] is True
            and release["approved"] is True and release["reviewer"] == "equalreview"
            and release["authorizer"] == "root")
    sel = read("score/selection.json")
    gate = []
    for name in sel["methods_in_fixed_order"]:
        r = read("score/sealed-old-"+name+"/review.json")
        require(r["route"] == name and r["scope"] == "old" and r["raw_passed"] is True
                and r["exact_passed"] is True and set(r["channels"]) == {"S", "J", "ratio"}
                and r["passed"] is all(x["passed"] for x in r["channels"].values()))
        gate.append(name+("_pass" if r["passed"] else "_fail"))
    decision = sel["decision"]["_".join(gate)]
    require(decision == {"primary": "E", "supplementary": None})
    cfg = read("p03/plan.json")
    s = sel["fresh"]
    require(cfg["chains"] == s["chains"] == 64 and cfg["blocks"] == s["blocks"] == 3
            and cfg["mc"]["block_length"] == s["block_length"] == 96
            and cfg["trace2_chains"] == s["trace2_chains"] == [0]
            and s["measurements_per_chain"] == 288 and s["node_parts"] == parts
            and s["root_seed"] == 202612211800 and s["task_id"] == "so5_confirm_5g1_d1")
    cfg["mc"].update(root_seed=s["root_seed"], task_id=s["task_id"])
    cfg["fit"] = dict(method="E", protocol_sha256=digest("routeE/protocol.sha256"),
                      fields=["conn.real", "j.real"], deletions=64)
    save(out/"plan.json", cfg)
    save(out/"decision.json", dict(**decision, release_sha256=digest("score/go5.json"),
         selection_sha256=digest("score/selection.json"), code_sha256=digest("score/fresh5.lock")))


def inputs():
    a, b = read(old/"inputs.json"), read(out/"inputs.json")
    require(set(a) == set(b) == set(map(str, range(64))))
    for k in ("run_id", "input_sha256", "seed_hash"):
        require(len({x[k] for group in (a, b) for x in group.values()}) == 128)
    cfg = read(out/"plan.json")["mc"]
    for i in range(64):
        require(b[str(i)]["cfg"] == dict(cfg, chain_id=i, trace=1 if i else 2))
    save(out/"inputs.review.json", dict(chains=64, disjoint=True))


def fields(base, i):
    from frontend import archive
    receipt, data = archive.generation(base/"chains"/str(i))
    x = data["field_sha256"]
    require(receipt["generation"] == 2 and receipt["measurements"] == 288
            and x.shape == (288, 32) and x.dtype.name == "uint8")
    return receipt, {v.tobytes() for v in x}


def check():
    before, after = set(), set()
    a, b = read(old/"inputs.json"), read(out/"inputs.json")
    require({p.name for p in (out/"chains").iterdir()} == set(b))
    jobs = set()
    for part, n in enumerate(parts):
        run = read(out/f"part{part}.json")
        host = f"example-node-384-{part}"
        require(run["node"].split(".")[0] == host and run["workers"] == n
                and run["ids"] == list(range(part, 64, 5)))
        jobs.add(run["job"])
        for i in run["ids"]:
            chain = out/"chains"/str(i)
            logs = list((chain/"logs").glob("*.json"))
            require(len(logs) == 1 and not (chain/"failure_dumps").exists())
            log = read(logs[0])
            require(log["status"] == "COMPLETE" and log["exit_code"] == 0
                    and log["solver"]["resumed"] == 0 and log["node"] == run["node"]
                    and log["slurm"]["JOB_ID"] == run["job"])
            for base, info, seen in ((old, a, before), (out, b, after)):
                rec, hashes = fields(base, i)
                require(all(rec[k] == info[str(i)][k] for k in ("run_id", "input_sha256")))
                seen.update(hashes)
    require(len(jobs) == 5 and before.isdisjoint(after))
    save(out/"chains.review.json", dict(jobs=sorted(jobs), parts=parts, complete=64,
         measurements_per_batch=64*288, attempts=64, no_resume=True, fields_disjoint=True,
         unique_old=len(before), unique_fresh=len(after)))


def predict():
    import numpy as np
    from moments import extract_mc
    path = out/"aggregate/blind/mc.npz"
    with np.load(path, allow_pickle=False) as f:
        require(set(f.files) == {"c", "j", "loo_c", "loo_j"})
        result = extract_mc(**dict(f))
    require([(d["index"], d["source_row"]) for d in result["deletions"]] ==
            [(i, i+1) for i in range(64)])
    save(out/"pred-E/mc.json", result)
    save(out/"pred-E/receipt.json", dict(source_sha256=digest(path),
         code_sha256=digest("routeE/protocol.sha256"), samples=64, mode="fresh"))


def raw():
    from match import matrix, save as store
    p = read(out/"plan.json")
    r = matrix(p, Path("ed01"), out/"aggregate", out/"raw")
    require(r["tests"] == 602 and type(r["passed"]) is bool)
    store(out/"raw/quality.json", r)
    save(out/"raw/review.json", dict(tests=602, passed=r["passed"]))


if __name__ == "__main__":
    {"prepare": prepare, "inputs": inputs, "check": check, "predict": predict, "raw": raw}[sys.argv[1]]()
