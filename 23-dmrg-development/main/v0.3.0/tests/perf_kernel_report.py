"""Audit open (N=7,8) matched contractions. Run as N JOB kernel|blas|band|xsmm."""
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from perf_central_report import audit, digest, read
from perf_kernel import registry_budget


def symbols(rows):
    lib = Path(sys.prefix)/"lib/libmkl_def.so.2"
    def run(*args):
        return subprocess.check_output([*args, str(lib)], text=True)
    exe, = [l.split() for l in run("readelf", "-lW").splitlines()
            if l.strip().startswith("LOAD") and " E " in l]
    shift = int(exe[2],16)-int(exe[1],16)
    counts, hot = Counter(), Counter()
    for r in rows:
        for name, samples in r["mkl"].items():
            counts[name] += samples["count"]
            if name == lib.name:
                for p, hits in samples["hot"]:
                    hot[int(p,16)+shift] += hits
    funcs = {}
    for l in run("nm","-D","-S","-n").splitlines():
        f = l.split()
        if len(f)!=4 or f[2]!="T":
            continue
        start, size = int(f[0],16), int(f[1],16)
        pcs = [p for p in hot if start <= p < start+size]
        if not pcs or size > 1<<18:
            continue
        ins = {}
        for line in run("objdump","-d","--no-show-raw-insn","--start-address="+hex(start),
                        "--stop-address="+hex(start+size)).splitlines():
            m = re.match(r"\s*([a-f0-9]+):\s+(.*)", line)
            if m:
                ins[int(m[1],16)] = m[2].strip()
        # A glibc profil bin spans two bytes. Static FMA sites are not event counts.
        matched = {hex(p):ins.get(p,ins.get(p+1)) for p in pcs}
        widths = Counter(w for v in ins.values() if "fmadd" in v
                         for w in ("xmm","ymm","zmm") if w in v)
        funcs[f[3]] = dict(hot_bin_asm=matched, fma_sites_in_function=dict(widths))
    return dict(mkl_hits=dict(counts), dso=lib.name, sha256=digest(lib), symbols=funcs)


def summarize(part, key):
    out = {}
    for flag in (False,True):
        p = [s for row in part for s in row["samples"] if s[key]==flag]
        wall = sum(s["seconds"] for s in p)
        rate = sum(s["flops"] for s in p)/wall/1e9
        out[key if flag else "tasked_mkl"] = dict(ms=wall*1000/len(p), gflops=rate,
              nominal_fraction=rate/(32*2.7*32), setup_ms=np.mean([s["setup"] for s in p])*1000)
    out["speedup"]=out["tasked_mkl"]["ms"]/out[key]["ms"]
    if key in ("openblas","band","xsmm","packed"):
        batches = [np.array(r["by_worker"],dtype=np.int64) for r in part]
        work = [np.sum(b[:,4:],axis=1) for b in batches]
        if any(len(w)!=32 or w.sum()!=r["samples"][0]["flops"] for w,r in zip(work,part)):
            raise ValueError("check workers and DGEMM coverage")
        total = np.vstack(batches).sum(axis=0)
        if key in ("band","xsmm","packed"):
            for r,b in zip(part,batches):
                eligible = b[:,[2,6]].sum(axis=0).tolist()
                c,f = r["selected"]
                if (key == "band" and r["selected"] != eligible or
                        not (0 <= c <= eligible[0] and 0 <= f <= eligible[1]) or
                        (c == 0) != (f == 0)):
                    raise ValueError("band coverage mismatch")
            hits, flops = np.sum([r["selected"] for r in part],axis=0)
            if key == "packed":
                entries = [r["reuse"] for r in part]
                for info in entries:
                    if not (0 <= info["bytes"] <= info["budget"] and
                            info["unique_first"] <= info["first"] and
                            0 <= info["repeated_flops"] <= info["first_flops"]):
                        raise ValueError("invalid cache plan")
                out["reuse"] = {k:sum(x[k] for x in entries) for k in entries[0]}
                out["max_pack_bytes"] = max(x["bytes"] for x in entries)
                out["max_all_bytes"] = max(x["all_bytes"] for x in entries)
                if "lookup_control_s" in part[0]:
                    times = [r["lookup_control_s"] for r in part]
                    if any(len(t)!=2 or min(t)<=0 for t in times):
                        raise ValueError("lookup timing coverage")
                    out["lookup_ms"] = float(np.mean(times)*1000)
                if "order" in part[0]:
                    times = []
                    for r in part:
                        expected = r["samples"][0]["flops"]-r["reuse"]["alternative_saving"]
                        if len(r["order"])!=2 or any(s["seconds"]<=0 or s["flops"]!=expected
                                                     for s in r["order"]):
                            raise ValueError("order timing or work mismatch")
                        times.append(sum(s["seconds"] for s in r["order"])/2)
                    out["order_ms"] = float(np.mean(times)*1000)
                    out["order_wins"] = sum(t < sum(s["seconds"] for s in r["samples"]
                                                      if not s[key])/2 for t,r in zip(times,part))
            if key == "xsmm" and any("fallback_flops" in r for r in part):
                left = Counter()
                for r in part:
                    left.update(r["fallback_flops"])
                if sum(left.values()) + flops != total[6]:
                    raise ValueError("JIT accounting")
                out["fallback_flops"] = dict(left)
            out.update(paired_wins=sum(sum(s["seconds"]*(1 if s[key] else -1)
                                            for s in r["samples"])<0 for r in part),
                       routed_calls=int(hits), routed_flops=int(flops),
                       band_fraction=float(total[6]/total[4:].sum()),
                       selected_fraction=float(flops/total[4:].sum()))
        out.update(calls=total[:4].tolist(), flops=total[4:].tolist(),
                   mean_peak_over_mean=np.mean([w.max()/w.mean() for w in work]))
    return out


def report(n, job, mode):
    if n not in (7,8) or mode not in ("kernel","blas","band","xsmm","reuse"):
        raise ValueError("only the open pair controls")
    ref = read(Path(f"../../v0.3.0/N0{n}-01/pair/result.json"))
    trajectory = audit(n,job,16,mode,ref)
    root = Path(f"open-{job}-core32")
    data = [json.loads(s) for s in (root/"central.jsonl").read_text().splitlines()]
    mid = [r for r in data if abs(r["bond"]-n+1)<=1]
    rows = [r for r in mid if "samples" in r]
    key = {"kernel":"direct", "blas":"openblas", "band":"band", "xsmm":"xsmm","reuse":"packed"}[mode]
    if len(mid)!=54 or {(r["sweep"],r["bond"]) for r in rows} != {
            (s,b) for s in (0,7,8,12,17) for b in range(n-2,n+1)}:
        raise ValueError("probe coverage")
    for r in rows:
        arr = r["samples"]
        if ([s[key] for s in arr] not in ([True,False,False,True],[False,True,True,False])
                or len({s["flops"] for s in arr})!=1 or arr[0]["flops"]<=0
                or any(s["seconds"]<=0 for s in arr)):
            raise ValueError("mismatched work")
    replays = [s for r in rows for s in r["samples"]+r.get("order",[])]
    worst = max(max(r["residual"]) for r in mid+replays)
    diff = max(max(s["rel"]) for s in replays)
    high = [r for r in rows if r["sweep"]>=8]
    result = dict(N=n, trajectory=trajectory, max_local_residual=worst, max_relative_action=diff,
                  passed=bool(trajectory["passed"] and worst<=1e-9 and diff<=1e-10),
                  inputs=digest(Path("inputs.sha256")), report=digest(Path(__file__)),
                  low=summarize([r for r in rows if r["sweep"]<8],key), high=summarize(high,key),
                  high_by_bond={b:summarize([r for r in high if r["bond"]==b],key)
                                for b in range(n-2,n+1)}, samples=rows)
    if mode=="kernel":
        result["profil"] = symbols([r for r in rows if r["sweep"]==17])
    if mode=="reuse":
        if not result["high"]["routed_calls"]:
            raise ValueError("no packed GEMMs")
        result.update(strategy="MKL_Domatcopy",bridge=digest(Path("gemm.so")),
                      source={f:digest(Path("tests")/f) for f in
                              ("perf_gemm.c","perf_reuse.h","perf_reuse.py")})
    if mode=="xsmm":
        size = max(r["registry_bytes"] for r in rows)
        if size > registry_budget(n) or not result["high"]["routed_calls"]:
            raise ValueError("check JIT memory or empty routing")
        result.update(registry_bytes=size, kernels=max(r["kernels"] for r in rows))
    return result


if __name__ == "__main__":
    n, job, mode = sys.argv[1:]
    result = report(int(n), int(job), mode)
    print(json.dumps(result, allow_nan=False, indent=2))
    if not result["passed"]:
        sys.exit(2)
