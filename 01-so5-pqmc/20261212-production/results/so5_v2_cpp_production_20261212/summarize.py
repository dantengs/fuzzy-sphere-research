"""Produce summary tables from the verified raw comparisons."""
from pathlib import Path
import json
from statistics import mean
from supplement import root, js

cases = {k.parent.name:js(k) for k in sorted((root/"full").glob("*/comparison.json"))}
assert len(cases)==4 and all(r["passed"] for r in cases.values())
pairs = ("frozen_to_python","python_to_sampler","sampler_to_green","green_to_spin",
         "spin_to_guarded","guarded_to_replay","frozen_to_guarded_repeat","guarded_to_guarded_repeat",
         "replay_to_replay_repeat","guarded_repeat_to_replay_repeat")
modes=("frozen","python","sampler","green","spin","guarded","guarded_repeat","replay_repeat")
summary={}
for n in (8,12):
    runs=[cases[f"N{n}_r{i}"] for i in range(2)]
    times={s:mean(r["records"][s]["elapsed_s"] for r in runs) for s in modes}
    errors={p:max(r["checks"][p]["max_scaled"] for r in runs) for p in pairs}
    totals={k:sum(r[k] for r in runs) for k in ("local","collective","components")}
    extras={k:sum(r["records"]["guarded_repeat"]["execution"]["events"][k] for r in runs)
            for k in ("tensor_refinements","reference_replays","near_replays")}
    extras["forced"]=sum(r["records"]["replay_repeat"]["execution"]["events"]["near_replays"] for r in runs)
    extras["dd"]=sum(r["records"]["guarded_repeat"]["dd_chain_measurements"] for r in runs)
    for r in runs:
        for k,arr in r["checks"].items():
            assert arr["values"]["trace/accepted_bits"]["flips"]==0
            assert arr["values"]["extra/collective_accept"]["flips"]==0
            assert arr["values"]["extra/rng_sha256"]["exact"]
        for k in ("frozen_to_python","guarded_to_guarded_repeat","replay_to_replay_repeat"):
            assert r["checks"][k]["exact"] == r["checks"][k]["arrays"] == 111
    summary[n]=dict(times=times,speedup=times["frozen"]/times["guarded_repeat"],
                    retained_speedup=times["python"]/times["guarded_repeat"],
                    sampler_speedup=times["frozen"]/times["sampler"],
                    measurement_speedup=times["sampler"]/times["guarded_repeat"],
                    totals=totals,events=extras,errors=errors)
(root/"summary.json").write_text(json.dumps(summary,allow_nan=False,indent=2)+"\n")
print(json.dumps(summary,allow_nan=False))
