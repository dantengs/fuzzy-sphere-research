"""Deterministic focus-nine production design; planning performs no native calls.

The time coefficient is a window-design heuristic, never an energy velocity.
Memory numbers are source-based reservation bounds, not RSS measurements.
"""
from __future__ import annotations

import hashlib
import math

CAMPAIGN = "delta_s_focus9"
SIZES = (8, 12, 16, 20, 24, 28, 32)
COUPLINGS = (.3, .7, .8, .9, 1., 1.1, 1.2, 1.5, 3., 4.)
FOCUS9 = ("singlet_S", "current_J", "phi_perp", "dphi", "ddphi", "dJ",
          "tensor_T", "dT", "phi_para")
SWEEP_STAGES = (800, 1600, 2400)
N_ANCHORS = 6
TIME_ALPHA_COEFFICIENT = .20
POOLS = (
    {"pool": "epyc9755", "nodes": 5, "workers": 256, "arch": "v4",
     "constraint": "epyc9755", "available_after_hours": 0., "relative_speed_penalty": 1.},
    {"pool": "epyc7j13", "nodes": 3, "workers": 128, "arch": "v3",
     "constraint": "epyc7j13", "available_after_hours": 5., "relative_speed_penalty": 1.6},
    {"pool": "xeon84xx", "nodes": 3, "workers": 96, "arch": "v4",
     "constraint": "xeon8474c|xeon8488c", "available_after_hours": 5.,
     "relative_speed_penalty": 1.8},
)


def operators(n):
    """Existing normalized operators, with the N-dependent V0/V2/V4 block."""
    from cpp_cpu.operators import standard_operators
    if type(n) is not int or n < 3:
        raise ValueError("focus-nine operators require integer N >= 3")
    available = {op.name: op for op in standard_operators(n, avg_spatial=True)}
    return [available[name] for name in FOCUS9]


def geometry(n, g):
    from so5_sphere_qmc.correlators import build_time_pairs
    if type(n) is not int or n < 3 or not math.isfinite(g) or not 0 < g <= 4:
        raise ValueError("invalid N or coupling")
    dt = .04 if g <= 1.2 else .02 if g < 4 else .01
    root_n = math.sqrt(n)
    alpha = TIME_ALPHA_COEFFICIENT * root_n / g
    target = .95 * alpha
    stride = max(1, math.ceil(target / (24 * dt))) if g <= 1.2 else 1
    # Historical refinement C_theta reaches its 2.40 floor at g=1.04..1.45.
    # Apply that floor to the EXTERIOR depth, leaving the correlator span extra.
    depth = max(3 * root_n / g, 2.4 * root_n if .7 <= g <= 1.5 else 0.)
    buffer = math.ceil(depth / (2 * dt * stride)) * stride
    intervals = max(12, math.ceil(target / (dt * stride)))
    lags = list(range(0, (intervals + 1) * stride, stride))
    slices = math.ceil((2 * buffer + lags[-1] + N_ANCHORS * stride) / (2 * stride)) * 2 * stride
    theta = round(slices * dt, 12)
    pairs, mapping = build_time_pairs(slices, lags, n_anchors=N_ANCHORS,
                                     min_buffer=buffer, anchor_grid_step=stride)
    for lag, anchors in mapping.items():
        if len(anchors) != N_ANCHORS or any((slices-b, slices-a) not in anchors for a, b in anchors):
            raise ValueError("anchor count or reflection violation")
        if any(a < buffer or b > slices-buffer or b-a != lag for a, b in anchors):
            raise ValueError("clipped or invalid insertion")
    if g*theta > 23 or g*dt > .06+1e-14 or g*2*buffer*dt/root_n < 2.8:
        raise ValueError("projection design gate failed")
    return {"dt": dt, "slices": slices, "theta": theta, "min_buffer": buffer,
            "correlator_tau_steps": lags, "anchor_grid_step": stride,
            "n_anchors": N_ANCHORS, "lag_intervals": intervals,
            "time_alpha_heuristic": alpha, "target_tau_max": target,
            "actual_tau_max": lags[-1]*dt, "requested_exterior_depth": depth,
            "actual_exterior_depth": 2*buffer*dt, "g_theta": g*theta,
            "g_dt": g*dt, "scaled_exterior_depth": g*2*buffer*dt/root_n,
            "pair_count": len(pairs), "endpoint_count": len({t for p in pairs for t in p}),
            "n_fields": (5 if g == 4 else 7)*n*n,
            "historical_floor_source": "run_cpp_fss_refine_n16_32.py:C_THETA_MAP (read only)",
            "time_scale_interpretation": "design heuristic; not a calibrated energy velocity"}


def memory_bound(task, workers):
    """Account for all live chains and one shared JointMeasurement per worker.

    Exact entries count dense payloads, not allocator/object overhead. Reserves
    cover bounded workspaces, copies, Python tables, reduction limbs and runtime.
    Chain has TWO full bare stacks and TWO half bridge stacks; JointMeasurement
    adds TWO full opposite-valley stacks. No replay-noise tape is allocated by
    the production streaming API. A full tape would invalidate this estimate.
    """
    cfg, geo = task["cfg"], task["geometry"]
    n, length, chains = cfg["n"], cfg["slices"], cfg["chains"]
    active = min(workers, chains)
    complex_bytes = 16
    square = n*n
    endpoints, pairs = geo["endpoint_count"], geo["pair_count"]
    modes = (2*n-1) + (2*n-5 if n >= 3 else 0) + (2*n-9 if n >= 5 else 0)
    singlets = 1 + int(n >= 3) + int(n >= 5)
    columns = 3 * (8 + singlets*singlets) * pairs
    components = {
        "python_fields_one_copy_exact": chains*length*geo["n_fields"]*8,
        "python_old_fields_and_serialization_reserve": 2*chains*length*geo["n_fields"]*8,
        "native_layers_exact": chains*length*4*square*complex_bytes,
        "native_chain_upper_exact": chains*length*square*complex_bytes,
        "native_four_cut_stack_payloads_exact": chains*(2*(length+1)+2*(length//2+1))*2*square*complex_bytes,
        "joint_two_extra_cut_stacks_exact": active*2*(length+1)*2*square*complex_bytes,
        "joint_upper_exact": active*length*square*complex_bytes,
        "joint_endpoint_densities_exact": active*endpoints*4*square*complex_bytes,
        "legacy_endpoint_effective_matrices_exact": active*endpoints*4*2*4*square*complex_bytes,
        "legacy_pair_work_matrices_exact": active*(2*square*modes+2*modes*modes+11*4*square)*complex_bytes,
        "joint_greens_and_coordinates_exact": active*(8*4*square+2*2*square)*complex_bytes,
        "chain_workspaces_binary128_strang_blas_reserve": chains*1024*square*complex_bytes,
        "operator_plan_tables_python_construction_reserve": active*(128*square*complex_bytes+64*n**3),
        # 68-word positive/negative wide banks plus compact limbs per column;
        # 1280 includes alignment and reduction metadata, including wide pages.
        "exact_reduction_wide_limb_reserve": active*(columns+32)*1280,
        "python_batch_outputs_and_accumulators_reserve": chains*columns*8*max(12, cfg["batch_sweeps"]*2),
        "worker_runtime_reserve": active*128*1024**2,
        "parent_runtime_and_merge_reserve": 2*1024**3,
    }
    subtotal = sum(components.values())
    bound = math.ceil(subtotal*1.35)
    return {"kind": "source_based_reservation_bound_not_measured_rss",
            "components_bytes": components, "subtotal_bytes": subtotal,
            "allocator_headroom_factor": 1.35, "bound_bytes": bound,
            "bound_gib": bound/1024**3, "slurm_mem": "%dG" % (8*math.ceil(bound/1024**3/8)),
            "active_workers": active, "chains_per_worker_max": math.ceil(chains/active),
            "native_chain_count": chains, "joint_measurement_count": active,
            "n_fields": geo["n_fields"], "measured_peak_rss_bytes": None,
            "sources": ["cpp_cpu/sampler.hpp:Chain", "cpp_cpu/correlators.hpp:PropagatorCache,CorrelatorEstimator",
                        "cpp_cpu/engine.cpp:JointMeasurement,LiveReduction", "cpp_cpu/xf_reduce.hpp",
                        "cpp_cpu/wrapper.py:run_chains_raw", "so5_sphere_qmc/parallel.py:_run_chunk"],
            "limits": "Reservation model, not a proven allocator-level peak; validate RSS in first production batches."}


def time_estimate(task, pool):
    cfg = task["cfg"]
    base = (115/60) * (cfg["n"]/32)**3 * (cfg["slices"]/340) * ((cfg["warmup"]+cfg["sweeps"])/4200)
    base *= cfg["chains"]/pool["workers"] * pool["relative_speed_penalty"]
    return {"baseline_hours": base, "nominal_hours": base*3., "range_hours": [base*1.5, base*8.],
            "anchor": "User reported 115 min: N32, L340, 4200 total sweeps, equal-time, 256 chains/workers",
            "measurement_factor_nominal": 3., "measurement_factor_range": [1.5, 8.],
            "status": "uncalibrated extrapolation; singlet/pair and hardware factors require timing",
            "not_a_completion_promise": True}


def resource_plan(tasks):
    """LPT with deterministic earliest-finish placement across eleven node slots.

    The +5 hour releases are planning assumptions, not scheduler reservations.
    N>=28 and N>=24,g=.3 are confined to the immediate EPYC pool.
    """
    smoke = bool(tasks) and all(t["cfg"]["suite"].endswith("_smoke") for t in tasks)
    pools = ([dict(POOLS[0], nodes=1, workers=1)] if smoke else [dict(p) for p in POOLS])
    slots = [(p, index) for p in pools for index in range(p["nodes"])]
    loads = {(p["pool"], i): p["available_after_hours"] for p, i in slots}
    allocations = []
    for task in sorted(tasks, key=lambda t: (-time_estimate(t, pools[0])["nominal_hours"], t["task_id"])):
        heavy = task["n"] >= 28 or (task["n"] >= 24 and task["g"] == .3)
        allowed = [(p, i) for p, i in slots if not heavy or p["pool"] == "epyc9755"]
        pool, node = min(allowed, key=lambda slot: (
            loads[(slot[0]["pool"], slot[1])] + time_estimate(task, slot[0])["nominal_hours"],
            next(j for j,p in enumerate(pools) if p["pool"] == slot[0]["pool"]), slot[1]))
        key = (pool["pool"], node)
        timing = time_estimate(task, pool)
        start = loads[key]
        loads[key] += timing["nominal_hours"]
        mem = memory_bound(task, pool["workers"])
        allocations.append({"task_id": task["task_id"], "pool": pool["pool"], "node_slot": node,
                            "workers": pool["workers"], "arch": pool["arch"], "constraint": pool["constraint"],
                            "planned_start_hours": start, "planned_finish_hours": loads[key],
                            "available_after_hours": pool["available_after_hours"], "heavy_epyc_only": heavy,
                            "time": timing, "memory": mem, "slurm_mem": mem["slurm_mem"],
                            "slurm_time": "00:30:00" if smoke else "%02d:00:00" % max(2, math.ceil(timing["range_hours"][1]*1.2))})
    return {"schema": 1, "method": "LPT, earliest nominal finish, deterministic tie breaks",
            "pools": pools, "allocations": allocations, "nominal_makespan_hours": max(loads.values()),
            "node_finish_hours": {p["pool"]: [loads[(p["pool"],i)] for i in range(p["nodes"])] for p in pools},
            "limits": "Timing ranges and +5h availability are assumptions; queueing and RSS remain unmeasured."}


def build_tasks(smoke=False):
    tasks = []
    for n in ((3,) if smoke else SIZES):
        for g in ((1., 4.) if smoke else COUPLINGS):
            geo = geometry(n, g)
            tid = ("ds_smoke" if smoke else "ds") + "_N%02d_g%.2f" % (n, g)
            seed = 100000 + int(hashlib.sha256((CAMPAIGN+":v1:"+tid).encode()).hexdigest()[:12],16)
            stages = [2,4,6] if smoke else list(SWEEP_STAGES)
            cfg = {key: geo[key] for key in ("dt", "theta", "slices", "min_buffer", "correlator_tau_steps", "n_anchors", "anchor_grid_step")}
            cfg.update(task_id=tid, suite=CAMPAIGN+("_smoke" if smoke else ""), n=n, g=g, seed=seed,
                       workers=1, chains=4 if smoke else 256, sweeps=stages[-1],
                       warmup=2 if smoke else 1000 if n<=12 else 1200 if n<=20 else 1500,
                       batch_sweeps=2 if smoke else 50, method="pcn", backend="banded", engine="cpp",
                       step=min(.95,max(.15,1.35*n**(-.38)*(.05/geo["dt"])**.25)),
                       propagator="strang4", fss_lmax=2, bridge_weight=.25, bridge_theta0=.9,
                       auto_tune_step=True, measure_every=1, angular=False, multipoles=False, avg_spatial=True)
            tasks.append({"task_id": tid, "n": n, "g": g, "seed": seed, "cfg": cfg,
                          "geometry": geo, "sweep_stages": stages, "operator_names": list(FOCUS9)})
    allocation = {a["task_id"]: a for a in resource_plan(tasks)["allocations"]}
    for task in tasks:
        resource = allocation[task["task_id"]]
        task["resource"] = resource
        task["cfg"]["workers"] = resource["workers"]
        task.update({key: resource[key] for key in ("pool", "arch", "constraint", "slurm_mem", "slurm_time")})
        task["slurm_cpus"] = resource["workers"]
    return tasks
