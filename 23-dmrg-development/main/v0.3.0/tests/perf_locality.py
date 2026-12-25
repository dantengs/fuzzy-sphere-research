"""Locality of X on the final sweeps of a released two-root run only."""
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

from fsdmrg.checkpoint import _digest
from perf_central import observe
from perf_run import atomic_json, check, config, paired, read


def replay(n, src):
    if n not in (7, 8) or not src.match("open-*-core32"):
        raise ValueError("expected released pair run")
    cfg, scratch = config(n, "core32")
    old = read(src/"result.json")
    if (scratch != "local" or old["config"] != cfg or old["target"] != "pair"
            or old["freeze_id"] != "open-performance" or old["resumed"]
            or len(old["records"]) != 3 or not check(old["records"], "pair")["local_checks"]):
        raise ValueError("ineligible parent")
    job = os.environ["SLURM_JOB_ID"]
    out = Path(f"probe-{job}")
    gen = "checkpoints/generation_00000002"
    shutil.copytree(src/gen, out/gen)
    xcheck = os.environ.get("PERF_CENTRAL") == "xcheck"
    with tempfile.TemporaryDirectory(dir="/tmp", prefix="reuse-") as tmp, \
            observe(cfg, out, "xcheck" if xcheck else "reuse", final_replay=True):
        paired.solve(cfg, "pair", out, Path(tmp), "open-performance", "resume")
    new = read(out/"result.json")
    q = check(new["records"], "pair")
    delta = max(abs(a-b) for a,b in zip(q["energies"], old["records"][-1]["energies"]))
    rows = [json.loads(line) for line in (out/"central.jsonl").read_text().splitlines()]
    if xcheck:
        samples = [r for r in rows if "variants" in r]
        variants = [s for r in samples for s in r["variants"]]
        local = max(max(s["residual"]) for s in variants)
        valid = ([(r["sweep"],r["bond"]) for r in samples] ==
                 [(i,b) for i in (16,17) for b in range(n-2,n+1)[::1 if i==16 else -1]]
                 and all(s["gram"] <= 1e-7 and max(s["relative"]) <= 1e-10 for s in variants)
                 and all(sum(s["plan"]["swaps"] for s in variants if s["flag"]==f)>0
                         for f in (2,3)))
    else:
        samples = [r for r in rows if "samples" in r]
        local = max(max(r["residual"]) for r in rows if "residual" in r)
        variants = [s for r in samples for s in r["samples"]+r["order"]]
        for r in samples:
            r.pop("by_worker")
        valid = ([(r["sweep"],r["bond"]) for r in samples] == [(17,i) for i in (n,n-1,n-2)]
                 and max(max(s["rel"]) for s in variants) <= 1e-10)
    passed = (new["resumed"] and new["records"][:-1] == old["records"][:-1]
              and q["local_checks"] and delta <= 1e-8 and local <= 1e-9
              and abs(q["parity"][0]*q["parity"][1]-1) <= 1e-7
              and valid
              and len(rows) == 2*(2*n-1) and len(variants) == 18
              and max(max(s["residual"]) for s in variants) <= 1e-9)
    result = dict(N=n, job=job, source=src.name, host=os.uname().nodename,
                  source_sha256=_digest(src/"result.json"), inputs_sha256=_digest(Path("inputs.sha256")),
                  stage_sha256=_digest(out/gen/"manifest.json"), resumed_sha256=_digest(out/"result.json"),
                  max_local=local, dE=delta, checks=q, samples=samples, passed=passed,
                  rss_kib=new["records"][-1]["rss_kib"], sweep_s=new["records"][-1]["dmrg_s"])
    json.dumps(result, allow_nan=False)
    name = "xcheck" if xcheck else "locality"
    atomic_json(f"{name}-N{n}-{job}.json", result)
    if not passed:
        raise ValueError("replay failed")


if __name__ == "__main__":
    replay(int(sys.argv[1]), Path(sys.argv[2]))
