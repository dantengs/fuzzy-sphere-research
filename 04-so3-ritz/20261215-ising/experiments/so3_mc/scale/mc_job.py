"""One predeclared MC stream. Launched only within the guarded worker."""
from functools import partial
import json
from pathlib import Path
import sys
import numpy as np
import analyse
import sample
import states


def need(ok):
    if not ok:
        raise ValueError("invalid stream")


def save(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, allow_nan=False, sort_keys=True)


def importance(out, plan, cfg):
    import walk
    walk.PLAN = sample.PLAN
    walk.CACHE = plan["cache"]
    walk.Local = sample.Local
    walk.ROOT = plan["walk"]["seed"]
    walk.RUNS = plan["walk"]["runs"]
    model = walk.Local(5, plan["g"])
    proposal = walk.Proposal(5, plan["walk"]["steps"])
    need(walk.RUNS == 1 and walk.ROOT == 3154782602)
    need(model.row.cache_info().maxsize == model.shell.cache_info().maxsize ==
         proposal.neighbors.cache_info().maxsize == proposal.q.cache_info().maxsize == 8192)
    need(model.power.cache_info().maxsize == proposal.prob.cache_info().maxsize == 49152)
    groups = []
    try:
        for j in range(cfg["groups"]):
            groups.append(walk.group(model, proposal, cfg, j))
            need(np.isfinite(groups[-1]).all())
        need(np.array_equal(groups[0], walk.group(model, proposal, cfg, 0)))
    except Exception:
        np.savez_compressed(out/"failed.npz", data=groups, group=j)
        raise
    path = out/"walk_n5.npz"
    np.savez_compressed(path, data=np.stack(groups), diag=np.empty((len(groups), 0)))
    return dict(file=path.name, sha256=sample.sha(path), method="walk", n=5, dt=0,
                channels=states.CHANNELS, replay=True, seed=walk.ROOT,
                row_cache_capacity=walk.CACHE, row_misses=model.row.cache_info().misses)


def contributions(data):
    rows = {}
    for name, channel in zip(states.CHANNELS, data.transpose(1, 0, 2, 3)):
        rows[name] = []
        for column in np.diagonal(channel, axis1=1, axis2=2).T:
            if column.sum() <= 0:
                rows[name].append(None)
            else:
                w = column/column.sum()
                rows[name].append(dict(ess=float(1/(w@w)), max_share=float(w.max())))
    return rows


def main(out, label):
    out.mkdir()
    plan = json.loads(Path(__file__).with_name('round.json').read_bytes())
    need(sample.PLAN == analyse.PLAN == {k: v for k, v in plan.items() if k not in ('walk', 'cache')} and plan["n"] == [5] and plan["g"] == 1)
    cfg = plan["vmc"]
    states.CACHE = sample.CACHE = plan["cache"]
    sample.Local = partial(states.Local, cache=states.CACHE)
    need(states.CACHE == 8192 and cfg["depth"] == 4 and cfg["groups"] == 128)
    sources = {f.name: sample.sha(f) for f in sample.SOURCES}
    save(out/"inputs.json", dict(label=label, config=plan, sources=sources))
    if label == "walk":
        entry = importance(out, plan, cfg)
    elif label == "vmc":
        entry = sample.measure(5, "vmc", 0, out)
        need(entry["row_cache_capacity"] == 8192)
    else:
        dt = {"af04": 0.04, "af02": 0.02}[label]
        need(dt in plan["fields"]["steps"])
        entry = sample.measure(5, "fields", dt, out)
    path = out/entry["file"]
    need(entry["replay"] and sample.sha(path) == entry["sha256"])
    with np.load(path, allow_pickle=False) as f:
        data, diag = f["data"], f["diag"]
    need(np.isfinite(data).all() and np.isfinite(diag).all())
    need(sources == {f.name: sample.sha(f) for f in sample.SOURCES})
    save(out/"complete.json", dict(plan=sample.PLAN, sources=sources, runs=[entry]))
    if entry["method"] == "fields":
        need(data.shape == (128, 4, 3, 5) and diag.shape == (128, 4, 3))
        result = dict(slopes=analyse.slopes(data, sample.fields.NAMES),
                      max_metric_error=float(diag[:, :, 2].max()))
    else:
        need(data.shape == (128, 4, 5, 5) and diag.shape == (128, 0))
        rows = analyse.vmc(data, 5, states.CHANNELS)
        for row in rows:
            row["unreportable"] = sorted(set(("E0", "J", "phi", "T", "S"))-row["estimates"].keys())
        result = dict(depths=rows, contributions=contributions(data))
    save(out/("walk.json" if label == "walk" else "estimates.json"), result)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
