"""Read-only resource scenarios, not benchmarks or allocation guarantees.

Inputs: exact character-count dimensions and measured N12 Job3083 eigensolves.
No cluster calls, basis generation, Hamiltonian construction or job submission.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DIMS = {
    12: dict(L0=10806640, J=55612834, stress=53036905),
    13: dict(L0=95850400, J=512217028, stress=472478020),
    14: dict(L0=885906283, J=4890818213, stress=4379927059),
}
# N12 final small-window tuning evaluation: per-target wall time on 48 cores.
BASE_SECONDS = dict(L0=422.026503256, J=5511.385207068,
                    stress=6816.944857269001)
# Observed peak includes process history; memory below is a linear scaling
# scenario only. It does not claim an isolated N12 block peak or a new-code peak.
BASE_CURRENT_WORKER_PEAK_GIB = 247.0282974243164
BASE_00_WORKER_PEAK_GIB = 137.10567092895508


def build():
    out = {
        "status": "scenario_estimates_not_N13_N14_measurements",
        "scope": "lowest v/S/T candidates; no KK/OPE/full spectrum",
        "physical_cores": 96,
        "layout": "two workers of 48 physical cores; scalar/stress serial on 00 worker, current on 01",
        "time_scaling": "t_N=t_12*(D_N/D_12)**q with q=1 and 1.5; same matvec count assumed",
        "time_exclusions": ["first construction of new segment bases", "queue delay", "initial compilation", "checkpoint I/O", "extra Krylov iterations or increased nev"],
        "memory_scaling": "247.028 GiB*(D_J(N)/D_J(12)); historical-process linear scenario, not a certified peak",
        "rows": [],
    }
    for n in (13, 14):
        ratios = {b: DIMS[n][b]/DIMS[12][b] for b in BASE_SECONDS}
        row = {"N": n, "full_block_dimensions": DIMS[n], "dimension_ratios": ratios,
               "current_krylov_vectors_only_GiB": {
                   str(m): 8*DIMS[n]["J"]*m/2**30 for m in (18, 24, 32, 48)},
               "historical_linear_current_worker_memory_scenario_TiB": BASE_CURRENT_WORKER_PEAK_GIB*ratios["J"]/1024,
               "historical_linear_two_worker_peak_sum_scenario_TiB": (
                   BASE_CURRENT_WORKER_PEAK_GIB*ratios["J"]+
                   BASE_00_WORKER_PEAK_GIB*max(ratios["L0"], ratios["stress"]))/1024,
               "timing_scenarios": []}
        for q in (1.0, 1.5):
            times = {b: BASE_SECONDS[b]*ratios[b]**q for b in BASE_SECONDS}
            fixed = max(times["L0"], times["J"])
            tuned = max(times["L0"]+times["stress"], times["J"])
            row["timing_scenarios"].append({"q": q,
                "target_eigensolve_hours_per_48core_worker": {b: t/3600 for b,t in times.items()},
                "fixed_g_calibrated_dimensions_hours": fixed/3600,
                "one_tuning_evaluation_hours": tuned/3600,
                "serial_48core_fixed_g_hours": (times["L0"]+times["J"])/3600,
                "serial_48core_one_tuning_evaluation_hours": sum(times.values())/3600,
                "ten_tuning_evaluations_days": 10*tuned/86400})
        out["rows"].append(row)
    (ROOT / "resource_scenarios.json").write_text(json.dumps(out, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    print(json.dumps(build(), ensure_ascii=False, indent=2))
