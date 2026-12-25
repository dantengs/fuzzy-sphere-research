"""Run once on the compute node following independent sign-off."""
import hashlib
import json
import math
import re
import sys
from pathlib import Path

from fsdmrg.summarize import current_dimension
from fsdmrg.profile_scan import summarize


def read(path):
    return json.loads(Path(path).read_text())


def stats(role):
    path = Path(role)
    logs = "\n".join(p.read_text(errors="replace") for p in sorted(path.glob("*.log")))
    times = [read(p) for p in path.glob("*.time")]
    data = dict(peak_kib=max(t["peak_kib"] for t in times), wall_s=sum(t["wall_s"] for t in times))
    if role != "reference":
        iterations = list(map(int, re.findall(r"Ndav\s*=\s*(-?\d+)", logs)))
        data.update(bonds=len(iterations), max_ndav=max(iterations, default=-1),
                    min_ndav=min(iterations, default=-1))
        data["timers_s"] = {k: sum(map(float, re.findall(k+r"\s*=\s*([\d.]+)", logs)))
                            for k in ("Teig", "Tprt", "Torth", "Tdm", "Tsplt", "Tmve", "Tblk")}
    return data


def observables(energies):
    e0, es, ej = energies
    return dict(energies=energies, F=2*es-3*ej+e0,
                delta=current_dimension(dict(vacuum=e0, S=es, current=ej)) if ej > e0 else None)


def compare(config, freeze):
    cfg = read(config)
    failures = []
    report = dict(config=cfg, freeze_id=freeze, failures=failures, runs={})

    def require(test, name):
        if not test:
            failures.append(name)

    def close(x, y, tol, name):
        require(math.isfinite(x) and math.isfinite(y) and abs(x-y) <= tol, name)

    ref = read("reference/result.json")
    paper = cfg["N"] >= 8
    if paper:
        require(ref.get("solver") == "paper" and ref.get("L_source") == "exact_SO3_block",
                "paper reference")
    elif cfg["N"] >= 7:
        require(ref.get("solver") == "sparse" and ref.get("low_roots") == 24, "ref window")
    report["reference"] = dict(**observables(ref["energies"]), stats=stats("reference"))
    if paper:
        report["reference"].update({k:ref[k] for k in ("provenance", "L_source", "solver",
            "residuals", "C2_residuals", "PH_residuals", "Delta_S")})
        close(report["reference"]["delta"], ref["Delta_S"], 1e-12, "reference calibration")
    require((ref["N"], ref["g"]) == (cfg["N"], cfg["g"]) and ref["order"] == ["E0","Es","EJ"]
            and ref["P"] == [1,1,1] and ref["L"] == [0,0,1] and ref["C2"] == [0,0,3], "ref identity")
    for k in ("residuals", "PH_residuals" if paper else "L2_residuals", "C2_residuals"):
        require(len(ref[k]) == 3 and all(0 <= r < 1e-8 for r in ref[k]), "ref "+k)
    for suffix in ("", "_resume"):
        energies, rows = [], []
        for target, sector in (("pair", [0,0,0]), ("current", [2,0,2])):
            role = target+suffix
            r = read(role+"/result.json")
            j = int(target == "current")
            nr = 2-j
            require((r["freeze_id"], r["config"], r["sector"], r["target"], r["resumed"], r["seed"])
                    == (freeze, cfg, sector, target, bool(suffix), cfg["seed"]+j), role+" identity")
            records = r["records"]
            require([s["M"] for s in records] == cfg["dims"]+[cfg["dims"][-1]]
                    and [len(s["aux_sweeps"]) for s in records] == [cfg["sweeps"]]*len(cfg["dims"])+[2],
                    role+" schedule")
            for gate in r["gates"].values():
                close(gate["gate_residual"], 0., 1e-11, role+" "+gate["name"])
            prev, last = records[-2:]
            timing = stats(role)
            if cfg["N"] > 8:
                audit = Path("verify_"+role)
                verified = read(audit/"result.json")
                source_hash = hashlib.sha256((Path(role)/"result.json").read_bytes()).hexdigest()
                if (r.get("verification_pending") is not True or "checks" in last
                        or cfg.get("verification") != "sealed_checkpoint"
                        or (verified["freeze_id"], verified["role"], verified["method"],
                            verified["prediction_sha256"]) != (freeze, role, "reduced_qr", source_hash)):
                    raise RuntimeError("missing or mismatched validation")
                last = dict(last, checks=verified["checks"])
                timing["verification"] = read(audit/"reduced.time")
                require(timing["verification"]["exit"] == 0, role+" checkpoint replay")
            elif r.get("verification_pending"):
                raise RuntimeError("unexpected deferred validation")
            if "phase_marks" in last:
                timing["stages"] = summarize(Path(role), records)
            expected = (2*cfg["N"]-1)*(len(cfg["dims"])*cfg["sweeps"]+2)
            require(timing["bonds"] == expected and 0 < timing["min_ndav"] <= timing["max_ndav"] < 4000,
                    role+" Davidson")
            require(len(last["energies"]) == len(last["checks"]) == nr, role+" count")
            close(last["gram_error"], 0, 1e-7, role+" Gram")
            close(last["skew"], 0, 1e-8, role+" symmetry")
            if not j:
                require(last["max_aux_ritz"] < last["sector_floor"], role+" separation")
            for i, row in enumerate(last["checks"]):
                name = role+str(i)+" "
                e = last["energies"][i]
                close(e, prev["energies"][i], 1e-9, name+"drift")
                close(e, row["energy"], 1e-8, name+"energy reconstruction")
                close(row["norm"], 1, 1e-8, name+"norm")
                for k, goal in (("L2", 2*j), ("C2", 3*j)):
                    close(last[k][i], goal, 1e-7, name+k)
                    close(row[k], last[k][i], 1e-8, name+k+" reconstruction")
                for k in ("H", "L2", "C2", "parity"):
                    close(row[k+"_residual"], 0, 1e-6, name+k+" residual")
                rows.append(row)
                energies.append(e)
            report["runs"][role] = dict(**timing, final=last["checks"], gram=last["gram_error"],
                dmrg_s=sum(s["dmrg_s"] for s in records), measure_s=sum(s["measure_s"] for s in records),
                drift=[x-y for x,y in zip(last["energies"],prev["energies"])],
                used=[s["used"] for s in records], discarded=last["discarded"])
        obs = observables(energies)
        report["restart" if suffix else "prediction"] = obs
        require(energies[1] > energies[0] and energies[2] > energies[0], suffix+" gaps")
        for i, row in enumerate(rows):
            close(row["parity"]*rows[0]["parity"], 1, 1e-7, suffix+str(i)+" PH")
            close(energies[i], ref["energies"][i], 1e-8, suffix+str(i)+" vs reference")
            if suffix:
                close(energies[i], report["prediction"]["energies"][i], 1e-8, str(i)+" restart")
        if obs["delta"] is None or report["reference"]["delta"] is None:
            failures.append(suffix+" nonpositive current gap")
        else:
            close(obs["delta"], report["reference"]["delta"], 1e-8, suffix+" delta")
    report["passed"] = not failures
    return report


if __name__ == "__main__":
    print(json.dumps(compare(*sys.argv[1:]), indent=2, allow_nan=False))
