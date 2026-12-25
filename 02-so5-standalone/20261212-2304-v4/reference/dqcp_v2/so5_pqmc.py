"""Targeted fail-closed SO(5) DQCP v2 PQMC runner, resumable checkpointer, and spectroscopy analyzer.

Addresses all structural issues identified in the fixed-g Delta_S(g, N) audit
and v2 refactoring roadmap:
  1. True second-order O(dt^2) sign-free LLL quadrature HS propagator (`QuadratureStrang2`).
  2. Adaptive 106-bit complex Double-Double Green stabilization + raw-field 50/70-digit spotchecks.
  3. Extended IR Haldane pair basis V_{2m} (`relatives='ir_auto'`), isolating V0 pedestal separately.
  4. Physical conformal-time planning x = tau * E_J / 2 (no index-based windows, no hidden 1/g fallback).
  5. Disjoint train/validation whole-chain delete-one retrained GEVP, paired Delta_S^(J) = 2 E_S / E_J,
     strict descendant GLS p-value gating (never emitting misfitting Delta_S_desc), and fixed-weight B3-B2 drift.
  6. Matched dt/2 and multi-Theta control gates + SHA-256 verified batch checkpointing.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import time
import numpy as np

from . import (
    analysis,
    correlators,
    geometry,
    high_precision,
    model,
    operators,
    parallel,
    propagator,
    sampler,
    validate_ed,
)


CHANNEL_NAMES = ("phi_perp", "dphi", "ddphi", "current_J", "dJ", "tensor_T", "dT", "phi_para")
SPECTRAL_FIT_CHANNELS = ("phi_perp", "dphi", "ddphi", "current_J", "dJ", "tensor_T", "dT")


def _to_jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _to_jsonable(obj.tolist())
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if np.isfinite(v) else None
    if isinstance(obj, (np.integer, int)) and not isinstance(obj, bool):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def sokal_initial_positive_autocorrelation(series):
    """Pooled within-chain Geyer initial-positive / Sokal c=5 autocorrelation with valid fast-mixing termination."""
    x = np.asarray(series)
    if x.ndim != 2 or x.shape[0] < 3 or x.shape[1] < 12 or not np.isfinite(x).all():
        return {"status": "UNRESOLVED_INSUFFICIENT_SERIES", "tau_int": None}
    y = x.real - x.real.mean(axis=1, keepdims=True)
    n = x.shape[1]
    var = float(np.mean(y * y))
    if var <= 0.0:
        return {"status": "UNRESOLVED_ZERO_VARIANCE", "tau_int": None}
    tau = 0.5
    window = 0
    terminated = False
    termination_reason = "series_half_limit"
    for lag in range(1, n // 2):
        rho = float(np.mean(y[:, :-lag] * y[:, lag:]) / var)
        if rho <= 0.0:
            terminated = True
            termination_reason = "zero_crossing"
            break
        tau += rho
        window = lag
        if lag >= 5.0 * tau:
            terminated = True
            termination_reason = "sokal_5tau"
            break
    ok = bool(terminated and n >= 50.0 * tau)
    return {
        "status": "CONDITIONAL" if ok else "UNRESOLVED_SERIES_TOO_SHORT",
        "tau_int": float(tau),
        "window": int(window),
        "termination": termination_reason,
        "sweeps_per_chain": int(n),
        "ess_estimate": float(x.shape[0] * n / (2.0 * tau)),
    }


def plan_so5_point(
    n: int,
    g: float,
    *,
    dt: float,
    pilot_ej: float,
    pilot_ej_se: float = 0.0,
    pilot_ephi: float | None = None,
    x_max: float = 1.6,
    extra_x: float = 0.2,
    lag_stride: int = 1,
    n_anchors: int = 4,
    exterior_time: float | None = None,
    target_theta: float | None = None,
    min_damping_product: float = 5.5,
    train_x: tuple[float, float] = (0.20, 0.38),
    fit_x: tuple[float, float] = (0.45, 1.25),
    j_fit_x: tuple[float, float] = (0.50, 1.45),
    current_fit_window: tuple[float, float] | None = None,
    relatives: str | tuple[int, ...] = "ir_auto",
):
    """Build physical-time projection & measurement plan without index-based heuristics."""
    n = model._check_n(n)
    if not (0.0 <= g <= 4.0) or not np.isfinite(g):
        raise ValueError("require 0 <= g <= 4")
    geom_floor = 0.5 * max(
        3.0 * float(np.sqrt(n)) / max(float(g), 0.25),
        2.4 * float(np.sqrt(n)) if 0.7 <= g <= 1.5 else 0.0,
    )
    if pilot_ephi is not None:
        if not np.isfinite(pilot_ephi) or pilot_ephi <= 0:
            raise ValueError("pilot_ephi must be positive when supplied")
        default_ext = max(2.4, geom_floor, min_damping_product / pilot_ephi)
    else:
        # Conservative physical exterior buffer combining gap damping and sqrt(N)/g floor
        default_ext = max(2.4, geom_floor, min_damping_product / max(pilot_ej * 0.28, 0.15))
    ext_t = float(default_ext if exterior_time is None else exterior_time)

    tplan = geometry.plan_times(
        dt,
        pilot_ej,
        pilot_ej_se,
        x_max=x_max,
        lag_stride=lag_stride,
        exterior_time=ext_t,
        n_anchors=n_anchors,
        extra_x=extra_x,
    )
    if target_theta is not None:
        target_slices = int(round(float(target_theta) / float(dt)))
        if target_slices % 2 != 0 or abs(target_slices * dt - target_theta) > 1e-12:
            raise ValueError("target_theta must be an even integer multiple of dt")
        if target_slices < tplan.slices:
            raise ValueError("target_theta is shorter than minimum required slices for requested lags/anchors")
        if target_slices > tplan.slices:
            delta_s = target_slices - tplan.slices
            half_d = delta_s // 2
            shifted_groups = tuple(
                tuple((a + half_d, b + half_d) for a, b in grp) for grp in tplan.anchor_pairs
            )
            tplan = geometry.TimePlan(
                tplan.dt,
                target_slices,
                float(target_theta),
                tplan.pilot_ej,
                tplan.pilot_ej_se,
                tplan.requested_xmax,
                tplan.actual_xmax,
                tplan.lag_steps,
                shifted_groups,
                tplan.exterior_steps + half_d,
            )
    taus = np.asarray(tplan.lag_steps, dtype=np.float64) * tplan.dt
    positive_taus = taus[taus > 0.0]
    if len(positive_taus) < 6:
        raise ValueError("time grid has fewer than 6 positive lags; decrease dt/lag_stride or increase x_max")

    # Snap predeclared physical x coordinates onto nearest available grid lags while enforcing strict ordering
    def snap_tau(target_x):
        target_tau = 2.0 * target_x / pilot_ej
        idx = int(np.argmin(np.abs(positive_taus - target_tau)))
        return float(positive_taus[idx]), idx

    t0_tau, idx0 = snap_tau(train_x[0])
    td_tau, idxd = snap_tau(train_x[1])
    if idxd <= idx0:
        idxd = min(idx0 + 1, len(positive_taus) - 4)
        td_tau = float(positive_taus[idxd])

    fit_lo_target = max(2.0 * fit_x[0] / pilot_ej, td_tau + 0.5 * lag_stride * dt)
    fit_candidates = positive_taus[positive_taus > td_tau + 1e-12]
    if len(fit_candidates) < 4:
        raise ValueError("insufficient post-training lags for GEVP fit and plateau windows")
    lo_idx = int(np.argmin(np.abs(fit_candidates - fit_lo_target)))
    lo_idx = min(lo_idx, len(fit_candidates) - 4)
    hi_target = 2.0 * fit_x[1] / pilot_ej
    hi_idx = int(np.argmin(np.abs(fit_candidates - hi_target)))
    hi_idx = max(hi_idx, lo_idx + 3)
    hi_idx = min(hi_idx, len(fit_candidates) - 1)
    singlet_fit_window = (float(fit_candidates[lo_idx]), float(fit_candidates[hi_idx]))

    j_lo_tau = float(positive_taus[min(int(np.argmin(np.abs(positive_taus - 2.0 * j_fit_x[0] / pilot_ej))), len(positive_taus) - 4)])
    j_hi_idx = max(
        int(np.argmin(np.abs(positive_taus - 2.0 * j_fit_x[1] / pilot_ej))),
        int(np.flatnonzero(np.isclose(positive_taus, j_lo_tau))[0]) + 3,
    )
    j_hi_tau = float(positive_taus[min(j_hi_idx, len(positive_taus) - 1)])
    multiplet_fit_window = (j_lo_tau, j_hi_tau)
    if current_fit_window is None:
        current_fit_window = multiplet_fit_window
    else:
        lo, hi = map(float, current_fit_window)
        selected = (taus >= lo - 1e-12) & (taus <= hi + 1e-12)
        if (not np.isfinite([lo, hi]).all() or lo <= 0 or lo >= hi or hi > taus[-1] + 1e-12
                or np.count_nonzero(selected) < 6):
            raise ValueError("current_fit_window must span at least six measured positive lags inside the grid")
        current_fit_window = (lo, hi)

    flat_pairs = tuple(pair for group in tplan.anchor_pairs for pair in group)
    rels = operators.resolve_singlet_relatives(n, relatives)
    ir_indices = tuple(i for i, k in enumerate(rels) if k >= 2)
    if not ir_indices:
        ir_indices = (0,)

    return {
        "N": int(n),
        "g": float(g),
        "dt": float(tplan.dt),
        "slices": int(tplan.slices),
        "theta": float(tplan.theta),
        "exterior_time": float(tplan.exterior_steps * tplan.dt),
        "g_theta": float(g * tplan.theta),
        "pilot_ej": float(pilot_ej),
        "pilot_ej_se": float(pilot_ej_se),
        "pilot_ephi": None if pilot_ephi is None else float(pilot_ephi),
        "theta_times_ephi": None if pilot_ephi is None else float(tplan.theta * pilot_ephi),
        "two_ext_times_ephi": None if pilot_ephi is None else float(2.0 * tplan.exterior_steps * tplan.dt * pilot_ephi),
        "lags": list(tplan.lag_steps),
        "taus": taus.tolist(),
        "n_anchors": int(n_anchors),
        "pairs": [list(p) for p in flat_pairs],
        "relatives": list(rels),
        "primary_ir_indices": list(ir_indices),
        "primary_ir_relatives": [rels[i] for i in ir_indices],
        "training_t0": t0_tau,
        "training_td": td_tau,
        "singlet_fit_window": list(singlet_fit_window),
        "multiplet_fit_window": list(multiplet_fit_window),
        "current_fit_window": list(current_fit_window),
        "time_plan": asdict(tplan),
    }


def save_batch_checkpoint(run: dict, path: Path) -> str:
    """Atomically write per-chain B1/B2/B3 unnormalized sums to compressed .npz and return SHA-256."""
    chains = run["chains"]
    ids = np.asarray([c["chain_id"] for c in chains], dtype=np.int64)
    arrays = {"chain_ids": ids}
    arrays["final_fields"] = np.stack([c["final_fields"] for c in chains])
    arrays["final_step"] = np.asarray([c["final_step"] for c in chains], dtype=np.float64)
    for block in ("B1", "B2", "B3"):
        for key in ("weight_numerator", "one_numerator", "late_one_numerator", "two_numerator", "count"):
            arrays[f"{block}_{key}"] = np.concatenate([c["blocks"][block][key] for c in chains], axis=0)
        if chains[0]["channel_raw_sums"]:
            for key in chains[0]["channel_raw_sums"][block]:
                arrays[f"{block}_channel_{key}"] = np.concatenate(
                    [c["channel_raw_sums"][block][key] for c in chains], axis=0
                )
    for key in ("energy", "m2", "accept", "weight"):
        arrays[f"series_{key}"] = np.stack([c["series"][key] for c in chains])
    for criterion in ("max_condition", "max_cut_logdet_spread"):
        arrays[f"worst_{criterion}_fields"] = np.stack([c["worst_paths"][criterion]["fields"] for c in chains])
        arrays[f"worst_{criterion}_scores"] = np.asarray(
            [c["worst_paths"][criterion]["score"] for c in chains], dtype=np.float64
        )
        arrays[f"worst_{criterion}_sweeps"] = np.asarray(
            [c["worst_paths"][criterion]["sweep"] for c in chains], dtype=np.int64
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp.npz")
    np.savez_compressed(tmp, **arrays)
    tmp.replace(path)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _execution_backend(layer, library):
    """Describe the selected propagation kernel and QR implementations."""
    green = os.environ.get("DQCP_V2_GREEN_QR", "cached")
    if green not in ("cached", "reference"):
        raise ValueError("DQCP_V2_GREEN_QR must be cached or reference")
    return {
        "layer_backend": layer,
        "layer_compilation": {"cpp": "c++17-shared-library", "numba": "numba-jit", "numpy": "numpy"}[layer],
        "layer_library": str(library) if library is not None else None,
        "layer_library_sha256": hashlib.sha256(library.read_bytes()).hexdigest() if library is not None else None,
        "bridge_qr": sampler._bridge_qr_mode(None),
        "green_qr": green,
    }


def _batch_backend(kind, options):
    """Pin auto selection before spawning local workers, without building the orbital basis."""
    options = dict(options or {})
    if kind != "quadrature_strang2":
        if options.get("backend") not in (None, "auto", "numpy"):
            raise ValueError("C++ and Numba layer selection requires quadrature_strang2")
        return options, _execution_backend("numpy", None)
    requested = options.get("backend")
    legacy = options.pop("use_numba", None)
    if legacy is not None:
        if requested is not None:
            raise ValueError("specify either backend or the legacy use_numba option")
        requested = "numba" if legacy and propagator._HAS_NUMBA else "numpy"
    if requested is None:
        requested = os.environ.get("DQCP_V2_LAYER_BACKEND", "auto")
    selected, library = propagator.resolve_backend(requested, propagator._HAS_NUMBA)
    options["backend"] = selected
    return options, _execution_backend(selected, library)


def load_verified_checkpoints(manifest: dict) -> dict[str, np.ndarray]:
    """Load and merge all batch checkpoints in manifest, enforcing SHA-256 and unique chain IDs."""
    records = manifest.get("checkpoint_files", [])
    if not records:
        raise ValueError("manifest contains no completed checkpoint files")
    merged_parts = []
    seen_ids = set()
    ref_keys = None
    for rec in records:
        p = Path(rec["path"])
        actual_sha = hashlib.sha256(p.read_bytes()).hexdigest()
        if rec.get("sha256") and actual_sha != rec["sha256"]:
            raise ValueError(f"checkpoint SHA-256 mismatch for {p}: expected {rec['sha256']}, got {actual_sha}")
        with np.load(p, allow_pickle=False) as z:
            cids = tuple(int(x) for x in z["chain_ids"])
            if len(cids) != len(set(cids)) or seen_ids.intersection(cids):
                raise ValueError(f"duplicate chain IDs in checkpoint {p}")
            seen_ids.update(cids)
            cur = {k: z[k] for k in z.files}
        if ref_keys is None:
            ref_keys = set(cur.keys())
        elif set(cur.keys()) != ref_keys:
            raise ValueError(f"checkpoint schema mismatch in {p}")
        merged_parts.append(cur)

    merged = {k: np.concatenate([part[k] for part in merged_parts], axis=0) for k in ref_keys}
    order = np.argsort(merged["chain_ids"])
    return {k: v[order] for k, v in merged.items()}


def run_resumable_point(
    plan: dict,
    *,
    n_chains: int,
    warmup: int,
    block_length: int,
    output_json: Path,
    root_seed: int = 20261210,
    task_id: str | None = None,
    propagator_kind: str = "quadrature_strang2",
    propagator_kwargs: dict | None = None,
    sampler_backend: str | None = None,
    measurement_backend: str | None = None,
    step: float = 0.30,
    collective_step: float = 0.25,
    bridge_weight: float = 0.25,
    bridge_theta0: float = 0.9,
    bridge_geometry: str = "orbital_rotating",
    measure_every: int = 1,
    init_mode: str = "gaussian",
    processes: int = 1,
    batch_chains: int | None = None,
    spotcheck_raw_fields: bool = True,
) -> dict:
    """Execute or resume a multi-chain PQMC point with atomic batch checkpointing and analysis."""
    if n_chains < 8:
        raise ValueError("require at least 8 independent chains (4 train + 4 validation)")
    if init_mode not in ("gaussian", "zeros"):
        raise ValueError("init_mode must be 'gaussian' or 'zeros'")
    t_id = task_id or f"so5_v2_N{plan['N']}_g{plan['g']:.3f}_{propagator_kind}_{init_mode}_dt{plan['dt']:.4f}_s{plan['slices']}"
    raw_dir = output_json.parent / (output_json.stem + "_raw")
    raw_dir.mkdir(parents=True, exist_ok=True)

    if output_json.exists():
        doc = json.loads(output_json.read_text(encoding="utf8"))
        # Verify immutable physical configuration matches on resume
        for k_chk in ("N", "g", "dt", "slices", "propagator_kind", "seed", "task_id", "init_mode"):
            expected = {
                "N": plan["N"],
                "g": plan["g"],
                "dt": plan["dt"],
                "slices": plan["slices"],
                "propagator_kind": propagator_kind,
                "seed": root_seed,
                "task_id": t_id,
                "init_mode": init_mode,
            }[k_chk]
            actual = doc.get(k_chk, "gaussian" if k_chk == "init_mode" else None)
            if actual != expected:
                raise ValueError(f"cannot resume mismatched manifest key {k_chk}: {actual} != {expected}")
        if doc["plan"]["pairs"] != _to_jsonable(plan["pairs"]) or doc["plan"]["relatives"] != list(plan["relatives"]):
            raise ValueError("cannot reuse checkpoints with different measured time pairs or operator basis")
    else:
        doc = {
            "schema": "dqcp-v2-so5-targeted-v1",
            "status": "RUNNING",
            "N": plan["N"],
            "g": plan["g"],
            "dt": plan["dt"],
            "slices": plan["slices"],
            "theta": plan["theta"],
            "propagator_kind": propagator_kind,
            "propagator_kwargs": dict(propagator_kwargs or {}),
            "init_mode": init_mode,
            "seed": int(root_seed),
            "task_id": t_id,
            "planned_chain_ids": list(range(n_chains)),
            "completed_chain_ids": [],
            "warmup": int(warmup),
            "block_length": int(block_length),
            "measure_every": int(measure_every),
            "step": float(step),
            "collective_step": float(collective_step),
            "bridge_weight": float(bridge_weight),
            "bridge_theta0": float(bridge_theta0),
            "bridge_geometry": bridge_geometry,
            "plan": plan,
            "checkpoint_files": [],
        }

    done_ids = set(int(x) for x in doc.get("completed_chain_ids", []))
    remaining = [cid for cid in range(n_chains) if cid not in done_ids]
    b_size = n_chains if batch_chains is None else max(1, int(batch_chains))

    def flush_manifest():
        output_json.parent.mkdir(parents=True, exist_ok=True)
        tmp = output_json.with_name(output_json.name + ".tmp")
        tmp.write_text(json.dumps(_to_jsonable(doc), indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf8")
        tmp.replace(output_json)

    flush_manifest()
    t_start = time.perf_counter()
    pairs = tuple(tuple(p) for p in plan["pairs"])
    rels = tuple(plan["relatives"])

    for pos in range(0, len(remaining), b_size):
        batch = tuple(remaining[pos : pos + b_size])
        batch_options, execution_backend = _batch_backend(propagator_kind, propagator_kwargs)
        run = parallel.run_singlet_chains(
            n=plan["N"],
            g=plan["g"],
            dt=plan["dt"],
            slices=plan["slices"],
            chain_ids=batch,
            root_seed=root_seed,
            task_id=t_id,
            pairs=pairs,
            block_length=block_length,
            warmup=warmup,
            step=step,
            processes=min(processes, len(batch)),
            all_channels=True,
            sampler="slice_pcn",
            sampler_backend=sampler_backend,
            measurement_backend=measurement_backend,
            bridge_weight=bridge_weight,
            bridge_theta0=bridge_theta0,
            bridge_geometry=bridge_geometry,
            measure_every=measure_every,
            propagator_kind=propagator_kind,
            propagator_kwargs=batch_options,
            relatives=rels,
            collective_step=collective_step,
            chains_per_worker="auto",
            init_mode=init_mode,
        )
        if "execution_backend" in run:
            execution_backend.update(run["execution_backend"])
        ckpt_path = raw_dir / f"checkpoint_{batch[0]:04d}_{batch[-1]:04d}.npz"
        sha = save_batch_checkpoint(run, ckpt_path)
        doc["checkpoint_files"].append({"path": str(ckpt_path), "chain_ids": list(batch),
                                        "sha256": sha, "execution_backend": execution_backend})
        doc["completed_chain_ids"] = sorted(set(doc["completed_chain_ids"]).union(batch))
        doc["elapsed_wall_s"] = float(doc.get("elapsed_wall_s", 0.0) + (time.perf_counter() - t_start))
        t_start = time.perf_counter()
        flush_manifest()

    merged = load_verified_checkpoints(doc)
    summary = analyze_so5_point(
        merged,
        plan,
        propagator_kind=propagator_kind,
        propagator_kwargs=propagator_kwargs,
        bridge_weight=bridge_weight,
        bridge_theta0=bridge_theta0,
        bridge_geometry=bridge_geometry,
        spotcheck_raw_fields=spotcheck_raw_fields,
    )
    doc["summary"] = summary
    doc["plan"]["current_fit_window"] = list(plan.get("current_fit_window", plan["multiplet_fit_window"]))
    doc["status"] = "COMPLETED_SINGLE_POINT_PENDING_CONTROLS"
    flush_manifest()
    return doc


def analyze_so5_point(
    arr: dict[str, np.ndarray],
    plan: dict,
    *,
    propagator_kind: str = "quadrature_strang2",
    propagator_kwargs: dict | None = None,
    bridge_weight: float = 0.25,
    bridge_theta0: float = 0.9,
    bridge_geometry: str = "orbital_rotating",
    spotcheck_raw_fields: bool = True,
    train_fraction: float = 0.5,
) -> dict:
    """Fail-closed whole-chain spectroscopy, held-out IR GEVP, drift, and precision checks."""
    cids = tuple(int(x) for x in arr["chain_ids"])
    n_chains = len(cids)
    n_orb = int(plan["N"])
    g = float(plan["g"])
    dt = float(plan["dt"])
    pairs = tuple(tuple(p) for p in plan["pairs"])
    rels = tuple(plan["relatives"])
    ir_indices = tuple(plan["primary_ir_indices"])
    singlet_win = tuple(plan["singlet_fit_window"])
    mult_win = tuple(plan["multiplet_fit_window"])
    t0 = float(plan["training_t0"])
    td = float(plan["training_td"])

    # 1. Equal-time observables + reweight ESS + autocorrelation + fixed-weight B3-B2 drift
    w_blocks = {b: arr[f"{b}_weight_numerator"] for b in ("B1", "B2", "B3")}
    w_tot = sum(w_blocks.values())
    den_tot = float(np.sum(w_tot))
    equal_out = {}
    for name in ("energy", "m2", "S_L"):
        num = sum(arr[f"{b}_channel_{name}"] for b in ("B1", "B2", "B3"))
        tot = np.sum(num, axis=0)
        center = tot / den_tot
        dims = (n_chains,) + (1,) * (num.ndim - 1)
        loo = (tot[None, ...] - num) / (den_tot - w_tot).reshape(dims)
        se = np.sqrt((n_chains - 1.0) / n_chains * np.sum((loo.real - loo.real.mean(axis=0)) ** 2, axis=0))
        equal_out[name] = {"value": center.real, "se": se, "imaginary": center.imag}

    sw = arr["series_weight"]
    kish_ess = float(np.sum(sw) ** 2 / (sw.size * np.sum(sw ** 2)))
    accept_mean = float(np.mean(arr["series_accept"]))
    autocorr = {}
    drift = {}
    for k in ("energy", "m2"):
        vals = arr[f"series_{k}"].real
        w_mean = float(np.sum(sw * vals) / np.sum(sw))
        autocorr[k] = sokal_initial_positive_autocorrelation(sw * (vals - w_mean))
        b1_ratio = (arr[f"B1_channel_{k}"].real / w_blocks["B1"])[:, None]
        b2_ratio = (arr[f"B2_channel_{k}"].real / w_blocks["B2"])[:, None]
        b3_ratio = (arr[f"B3_channel_{k}"].real / w_blocks["B3"])[:, None]
        d23 = analysis.paired_drift(b2_ratio, b3_ratio, np.ones(1))
        d13 = analysis.paired_drift(b1_ratio, b3_ratio, np.ones(1))
        drift[k] = {
            "B3_minus_B2": d23.value,
            "se": d23.error,
            "z": float(d23.value / d23.error) if (d23.error and d23.error > 0) else None,
            "B3_minus_B1": d13.value,
            "se_B3_B1": d13.error,
            "z_B3_B1": float(d13.value / d13.error) if (d13.error and d13.error > 0) else None,
        }

    # 2. Multiplet unequal-time channels + strict descendant GLS
    unique_times = tuple(sorted({x for p in pairs for x in p}))
    t_lookup = {t: i for i, t in enumerate(unique_times)}
    pair_idx = tuple((t_lookup[a], t_lookup[b]) for a, b in pairs)
    lags = tuple(sorted({b - a for a, b in pairs}))
    taus = np.asarray(lags, dtype=np.float64) * dt
    lag_masks = [np.asarray([b - a == lag for a, b in pairs], dtype=bool) for lag in lags]

    # Residual trial-state SO(5) -> SO(4) symmetry-breaking anisotropy A_rel at tau = 0
    so5_anisotropy = {"status": "UNRESOLVED_MISSING_CHANNELS"}
    if lags and lags[0] == 0 and "B1_channel_phi_perp" in arr and "B1_channel_phi_para" in arr:
        m0 = lag_masks[0]
        p_perp_c = sum(arr[f"{b}_channel_phi_perp"] for b in ("B1", "B2", "B3")).real[:, m0].mean(axis=1)
        p_para_c = sum(arr[f"{b}_channel_phi_para"] for b in ("B1", "B2", "B3")).real[:, m0].mean(axis=1)
        perp_tot = float(np.sum(p_perp_c))
        para_tot = float(np.sum(p_para_c))
        if perp_tot > 0.0:
            a_rel_val = float(para_tot / (2.0 * perp_tot) - 1.0)
            loo_perp = perp_tot - p_perp_c
            loo_para = para_tot - p_para_c
            a_rel_loo = loo_para / (2.0 * loo_perp) - 1.0
            _, a_rel_se = analysis.jackknife(a_rel_loo)
            a_rel_bound = abs(a_rel_val) + 2.0 * float(a_rel_se)
            so5_anisotropy = {
                "status": "CONDITIONAL_PASS" if a_rel_bound < 0.01 else "UNRESOLVED_SO5_ANISOTROPY",
                "A_rel": a_rel_val,
                "se": float(a_rel_se),
                "bound": float(a_rel_bound),
                "budget": 0.01,
            }

    def group_lags(mat):
        return np.stack([mat[..., mask, :, :].mean(axis=-3) for mask in lag_masks], axis=-3)

    multiplet_fits = {}
    multiplet_loo = {}
    multiplet_curves = {}
    for name in SPECTRAL_FIT_CHANNELS:
        key = f"B1_channel_{name}"
        if key not in arr:
            continue
        num = sum(arr[f"{b}_channel_{name}"] for b in ("B1", "B2", "B3")).real
        grouped = np.stack([num[:, m].mean(axis=1) for m in lag_masks], axis=1)
        tot = np.sum(grouped, axis=0)
        central_curve = tot / den_tot
        loo_curve = (tot[None, :] - grouped) / (den_tot - w_tot)[:, None]
        _, curve_se = analysis.jackknife(loo_curve)
        multiplet_curves[name] = {"taus": taus, "values": central_curve, "se": curve_se}
        window = tuple(plan.get("current_fit_window", mult_win)) if name == "current_J" else mult_win
        try:
            if name == "current_J":
                plateau = analysis.current_gap_plateau(taus, central_curve, loo_curve, window)
                passed = plateau["status"] == "CONDITIONAL_PASS"
                multiplet_fits[name] = {
                    "status": plateau["status"], "value": plateau["value"] if passed else None,
                    "se": plateau["se"] if passed else None, "window": list(window),
                    "snr": plateau["snr"], "plateau": plateau,
                }
                if passed:
                    reps = [analysis.fit_connected(taus, v, window).value for v in loo_curve]
                    multiplet_loo[name] = np.asarray(reps, dtype=np.float64)
                continue
            fit_c = analysis.fit_connected(taus, central_curve, window)
            reps = [analysis.fit_connected(taus, v, window).value for v in loo_curve]
            snr_info = analysis.signal_to_noise_gate(taus, central_curve, loo_curve, window, min_snr=2.0)
            if fit_c.value is None or any(v is None for v in reps):
                raise ValueError("channel fit unresolved in multiplet_fit_window")
            reps_arr = np.asarray(reps, dtype=np.float64)
            _, fit_se = analysis.jackknife(reps_arr)
            multiplet_fits[name] = {
                "status": "CONDITIONAL",
                "value": float(fit_c.value),
                "se": float(fit_se),
                "window": list(window),
                "snr": snr_info,
            }
            multiplet_loo[name] = reps_arr
        except Exception as exc:
            multiplet_fits[name] = {"status": "UNRESOLVED_FIT", "reason": str(exc), "window": list(window)}

    gls_out = {"status": "UNRESOLVED_MISSING_CHANNELS", "DeltaS_desc": None, "DeltaS_desc_status": "UNRESOLVED"}
    if all(ch in multiplet_loo for ch in SPECTRAL_FIT_CHANNELS):
        spacings = np.array([
            multiplet_fits["dphi"]["value"] - multiplet_fits["phi_perp"]["value"],
            multiplet_fits["ddphi"]["value"] - multiplet_fits["phi_perp"]["value"],
            multiplet_fits["dJ"]["value"] - multiplet_fits["current_J"]["value"],
            multiplet_fits["dT"]["value"] - multiplet_fits["tensor_T"]["value"],
        ])
        l_mat = np.column_stack([
            multiplet_loo["dphi"] - multiplet_loo["phi_perp"],
            multiplet_loo["ddphi"] - multiplet_loo["phi_perp"],
            multiplet_loo["dJ"] - multiplet_loo["current_J"],
            multiplet_loo["dT"] - multiplet_loo["tensor_T"],
        ])
        centered = l_mat - l_mat.mean(axis=0, keepdims=True)
        cov = (n_chains - 1.0) / n_chains * (centered.T @ centered)
        gls_est = analysis.descendant_gls(spacings, cov)
        gls_out = {
            "status": gls_est.status,
            "alpha_eff": gls_est.value,
            "alpha_eff_se": gls_est.error,
            "diagnostics": gls_est.diagnostics,
            "DeltaS_desc": None,
            "DeltaS_desc_status": "GATED_OFF_MODEL_MISMATCH" if gls_est.value is None else "AVAILABLE_WHEN_ES_RESOLVED",
        }

    # 3. Singlet connected matrix (full + disjoint train/validation held-out IR GEVP + V0 pedestal check)
    sing_raw = {
        k: sum(arr[f"{b}_{k}"] for b in ("B1", "B2", "B3"))
        for k in ("weight_numerator", "one_numerator", "late_one_numerator", "two_numerator")
    }
    full_conn = correlators.connected_whole_chain(
        sing_raw["two_numerator"],
        sing_raw["one_numerator"],
        sing_raw["weight_numerator"],
        pair_idx,
        late_one_numerator=sing_raw["late_one_numerator"],
        deterministic_weights=(bridge_weight == 0.0),
    )
    cmat_full = group_lags(full_conn["connected"])
    cmat_loo = group_lags(full_conn["loo"])

    # Single-operator diagnostics (including V0 exp+c pedestal diagnostic!)
    single_op_fits = {}
    for op_i, k_rel in enumerate(rels):
        label = f"V{k_rel}"
        op_entry = {}
        for mdl in ("raw", "exp+c"):
            try:
                fc = analysis.fit_connected(taus, cmat_full[:, op_i, op_i], singlet_win, model=mdl)
                reps = [analysis.fit_connected(taus, x[:, op_i, op_i], singlet_win, model=mdl).value for x in cmat_loo]
                if fc.value is not None and all(v is not None for v in reps):
                    reps_a = np.asarray(reps, dtype=np.float64)
                    _, se_v = analysis.jackknife(reps_a)
                    op_entry[mdl] = {
                        "status": "CONDITIONAL",
                        "E_S": float(fc.value),
                        "se": float(se_v),
                        "diagnostics": fc.diagnostics,
                    }
                    if mdl == "raw" and "current_J" in multiplet_loo:
                        ratios = 2.0 * reps_a / multiplet_loo["current_J"]
                        _, r_se = analysis.jackknife(ratios)
                        op_entry[mdl]["DeltaS_J"] = float(2.0 * fc.value / multiplet_fits["current_J"]["value"])
                        op_entry[mdl]["DeltaS_J_se"] = float(r_se)
                else:
                    op_entry[mdl] = {"status": "UNRESOLVED_FIT_OR_JACKKNIFE"}
            except Exception as exc:
                op_entry[mdl] = {"status": "UNRESOLVED_FIT", "reason": str(exc)}
        single_op_fits[label] = op_entry

    # Disjoint train/validation split for held-out GEVP on IR subspace (excluding V0!)
    split = max(4, min(n_chains - 4, int(round(n_chains * train_fraction))))
    train_ix = np.arange(split)
    valid_ix = np.arange(split, n_chains)
    train_ids = tuple(cids[i] for i in train_ix)
    valid_ids = tuple(cids[i] for i in valid_ix)

    def eval_subspace_gevp(sub_indices: tuple[int, ...], win: tuple[float, float]):
        sel = lambda m: np.take(np.take(m, sub_indices, axis=-2), sub_indices, axis=-1)
        sub_dict = lambda ix: {k: v[ix] for k, v in sing_raw.items()}
        tc = correlators.connected_whole_chain(
            **{
                "two_numerator": sub_dict(train_ix)["two_numerator"],
                "one_numerator": sub_dict(train_ix)["one_numerator"],
                "weights": sub_dict(train_ix)["weight_numerator"],
                "pairs": pair_idx,
                "late_one_numerator": sub_dict(train_ix)["late_one_numerator"],
                "deterministic_weights": (bridge_weight == 0.0),
            }
        )
        vc = correlators.connected_whole_chain(
            **{
                "two_numerator": sub_dict(valid_ix)["two_numerator"],
                "one_numerator": sub_dict(valid_ix)["one_numerator"],
                "weights": sub_dict(valid_ix)["weight_numerator"],
                "pairs": pair_idx,
                "late_one_numerator": sub_dict(valid_ix)["late_one_numerator"],
                "deterministic_weights": (bridge_weight == 0.0),
            }
        )
        tr_m = sel(group_lags(tc["connected"]))
        va_m = sel(group_lags(vc["connected"]))
        central = analysis.heldout_gevp(
            taus, tr_m, va_m, train_ids=train_ids, validation_ids=valid_ids, t0=t0, td=td, fit_window=win
        )
        rank = central.diagnostics.get("rank")
        if central.value is None or not rank:
            return {"status": central.status, "subspace_relatives": [rels[i] for i in sub_indices]}

        vec = np.asarray(central.diagnostics["vector_real"]) + 1j * np.asarray(central.diagnostics["vector_imag"])
        proj_curve = np.einsum("i,tij,j->t", vec.conj(), va_m, vec)
        va_loo_m = sel(group_lags(vc["loo"]))
        proj_loo = np.einsum("i,ctij,j->ct", vec.conj(), va_loo_m, vec)
        snr_gate = analysis.signal_to_noise_gate(taus, proj_curve, proj_loo, win, min_snr=2.0)

        tr_reps = []
        for k_i, l_mat in enumerate(tc["loo"]):
            r_k = analysis.heldout_gevp(
                taus,
                sel(group_lags(l_mat)),
                va_m,
                train_ids=train_ids[:k_i] + train_ids[k_i + 1 :],
                validation_ids=valid_ids,
                t0=t0,
                td=td,
                fit_window=win,
            )
            if r_k.value is None or r_k.diagnostics.get("rank") != rank:
                return {"status": "UNRESOLVED_TRAIN_JACKKNIFE", "subspace_relatives": [rels[i] for i in sub_indices]}
            tr_reps.append(r_k.value)
        va_reps = []
        for k_i, l_mat in enumerate(vc["loo"]):
            r_k = analysis.heldout_gevp(
                taus,
                tr_m,
                sel(group_lags(l_mat)),
                train_ids=train_ids,
                validation_ids=valid_ids[:k_i] + valid_ids[k_i + 1 :],
                t0=t0,
                td=td,
                fit_window=win,
            )
            if r_k.value is None or r_k.diagnostics.get("rank") != rank:
                return {"status": "UNRESOLVED_VALIDATION_JACKKNIFE", "subspace_relatives": [rels[i] for i in sub_indices]}
            va_reps.append(r_k.value)

        tr_a = np.asarray(tr_reps, dtype=np.float64)
        va_a = np.asarray(va_reps, dtype=np.float64)
        var_es = (len(tr_a) - 1.0) / len(tr_a) * np.sum((tr_a - tr_a.mean()) ** 2) + (
            (len(va_a) - 1.0) / len(va_a) * np.sum((va_a - va_a.mean()) ** 2)
        )
        res = {
            "status": "CONDITIONAL",
            "subspace_relatives": [rels[i] for i in sub_indices],
            "E_S": float(central.value),
            "se": float(np.sqrt(var_es)),
            "rank": int(rank),
            "snr": snr_gate,
            "train_loo": tr_a,
            "validation_loo": va_a,
            "diagnostics": central.diagnostics,
        }
        if "current_J" in multiplet_loo:
            j_val = multiplet_fits["current_J"]["value"]
            j_tr = multiplet_loo["current_J"][train_ix]
            j_va = multiplet_loo["current_J"][valid_ix]
            r_tr = 2.0 * tr_a / j_tr
            r_va = 2.0 * va_a / j_va
            var_ds = (len(r_tr) - 1.0) / len(r_tr) * np.sum((r_tr - r_tr.mean()) ** 2) + (
                (len(r_va) - 1.0) / len(r_va) * np.sum((r_va - r_va.mean()) ** 2)
            )
            res["E_J"] = float(j_val)
            res["DeltaS_J"] = float(2.0 * central.value / j_val)
            res["DeltaS_J_se"] = float(np.sqrt(var_ds))
        return res

    if len(ir_indices) == 1:
        op_label = f"V{rels[ir_indices[0]]}"
        raw_est = single_op_fits[op_label].get("raw", {"status": "UNRESOLVED"})
        primary_singlet = {
            "estimator": f"single_ir_{op_label}_raw",
            **raw_est,
        }
    else:
        primary_singlet = {
            "estimator": "heldout_ir_gevp",
            **eval_subspace_gevp(ir_indices, singlet_win),
        }

    # Paired early-vs-late subwindow plateau check on primary singlet estimator
    fit_mask_idx = np.flatnonzero((taus >= singlet_win[0] - 1e-12) & (taus <= singlet_win[1] + 1e-12))
    plateau_out = {"status": "UNRESOLVED_WINDOW_TOO_SHORT"}
    if len(fit_mask_idx) >= 5:
        w_early = (float(taus[fit_mask_idx[0]]), float(taus[fit_mask_idx[2]]))
        w_late = (float(taus[fit_mask_idx[-3]]), float(taus[fit_mask_idx[-1]]))
        if len(ir_indices) > 1:
            ge = eval_subspace_gevp(ir_indices, w_early)
            gl = eval_subspace_gevp(ir_indices, w_late)
            if ge.get("status") == "CONDITIONAL" and gl.get("status") == "CONDITIONAL":
                d_tr = gl["train_loo"] - ge["train_loo"]
                d_va = gl["validation_loo"] - ge["validation_loo"]
                var_d = (len(d_tr) - 1.0) / len(d_tr) * np.sum((d_tr - d_tr.mean()) ** 2) + (
                    (len(d_va) - 1.0) / len(d_va) * np.sum((d_va - d_va.mean()) ** 2)
                )
                se_d = float(np.sqrt(var_d))
                diff_v = float(gl["E_S"] - ge["E_S"])
                budget_v = 0.25 * float(plan["pilot_ej"])
                bound_v = abs(diff_v) + 2.0 * se_d
                plateau_out = {
                    "status": "CONDITIONAL_PASS" if bound_v <= budget_v else "UNRESOLVED_WINDOW_DEPENDENCE",
                    "early_window": list(w_early),
                    "late_window": list(w_late),
                    "early_E_S": ge["E_S"],
                    "late_E_S": gl["E_S"],
                    "difference": diff_v,
                    "se": se_d,
                    "bound": bound_v,
                    "budget": budget_v,
                }
        else:
            op_i = ir_indices[0]
            fe = analysis.fit_connected(taus, cmat_full[:, op_i, op_i], w_early)
            fl = analysis.fit_connected(taus, cmat_full[:, op_i, op_i], w_late)
            re = [analysis.fit_connected(taus, x[:, op_i, op_i], w_early).value for x in cmat_loo]
            rl = [analysis.fit_connected(taus, x[:, op_i, op_i], w_late).value for x in cmat_loo]
            if fe.value is not None and fl.value is not None and all(v is not None for v in re + rl):
                d_loo = np.asarray(rl) - np.asarray(re)
                _, se_d = analysis.jackknife(d_loo)
                diff_v = float(fl.value - fe.value)
                budget_v = 0.25 * float(plan["pilot_ej"])
                bound_v = abs(diff_v) + 2.0 * float(se_d)
                plateau_out = {
                    "status": "CONDITIONAL_PASS" if bound_v <= budget_v else "UNRESOLVED_WINDOW_DEPENDENCE",
                    "early_window": list(w_early),
                    "late_window": list(w_late),
                    "early_E_S": float(fe.value),
                    "late_E_S": float(fl.value),
                    "difference": diff_v,
                    "se": float(se_d),
                    "bound": bound_v,
                    "budget": budget_v,
                }

    # Remove bulky LOO arrays from JSON summary dict after computing plateau
    for k_rm in ("train_loo", "validation_loo"):
        primary_singlet.pop(k_rm, None)

    # 4. Worst-path end-to-end raw-field 50/70-digit verification + bridge check
    precision_out = {"status": "SKIPPED"}
    if spotcheck_raw_fields:
        eng = propagator.make_propagator(propagator_kind, n_orb, g, dt, **(propagator_kwargs or {}))
        trial0 = model.trial_frames(n_orb)[0]
        rep_pair = max(pairs, key=lambda p: p[1] - p[0])
        checks = []
        for source, f_w in _spotcheck_paths(arr):
            e2e = high_precision.end_to_end_field_check(
                f_w, eng, trial0, int(rep_pair[0]), int(rep_pair[1])
            )
            layers_w = np.stack([eng.layer(f_w[s_i : s_i + 1])[0] for s_i in range(len(f_w))])
            br_chk = (
                high_precision.bridge_decimal_check(
                    layers_w, trial0, bridge_weight=bridge_weight, theta0=bridge_theta0, geometry=bridge_geometry
                )
                if bridge_weight > 0
                else {"status": "EMPIRICALLY_VERIFIED_HIGH_PREC", "scope": "bridge_weight==0"}
            )
            checks.append({
                **source,
                "pair": list(rep_pair),
                "end_to_end_raw_field": e2e,
                "bridge": br_chk,
            })
        ok_prec = all(
            c["end_to_end_raw_field"]["status"] == "EMPIRICALLY_VERIFIED_HIGH_PREC"
            and c["bridge"]["status"] == "EMPIRICALLY_VERIFIED_HIGH_PREC"
            for c in checks
        )
        precision_out = {
            "status": "EMPIRICALLY_VERIFIED_HIGH_PREC" if ok_prec else "UNRESOLVED_HIGH_PREC",
            "checked": checks,
        }

    return {
        "n_chains": n_chains,
        "train_chain_count": len(train_ids),
        "validation_chain_count": len(valid_ids),
        "equal_time": equal_out,
        "so5_anisotropy": so5_anisotropy,
        "reweight_ess_fraction": kish_ess,
        "acceptance_rate": accept_mean,
        "autocorrelation": autocorr,
        "drift": drift,
        "multiplet_fits": multiplet_fits,
        "multiplet_curves": multiplet_curves,
        "descendant_gls": gls_out,
        "single_operator_diagnostics": single_op_fits,
        "primary_singlet": primary_singlet,
        "singlet_window_plateau": plateau_out,
        "singlet_connected_curves": {
            "taus": taus,
            "relatives": list(rels),
            "matrix_real": cmat_full.real,
            "matrix_se": np.sqrt(
                (n_chains - 1.0) / n_chains * np.sum((cmat_loo.real - cmat_loo.real.mean(axis=0)) ** 2, axis=0)
            ),
        },
        "high_precision": precision_out,
    }


def _spotcheck_paths(arr):
    """Select each diagnostic's saved path, even when both maxima occur on one chain."""
    for criterion in ("max_condition", "max_cut_logdet_spread"):
        prefix = f"worst_{criterion}_"
        scores = arr[prefix + "scores"]
        idx = int(np.argmax(scores))
        # Old checkpoints without sweep metadata still carry the actual fields.
        # The parallel sampler numbers measured sweeps from 1 after warmup.
        sweeps = arr.get(prefix + "sweeps")
        source = {"criterion": criterion, "chain_id": int(arr["chain_ids"][idx]),
                  "score": float(scores[idx]), "sweep": None if sweeps is None else int(sweeps[idx])}
        yield source, arr[prefix + "fields"][idx]


def evaluate_point_gates(
    main_summary: dict,
    *,
    dt_control_summary: dict | None = None,
    theta_control_summary: dict | None = None,
    thermal_control_summary: dict | None = None,
    require_thermal_control: bool = False,
    ed_reference: dict | None = None,
    energy_budget: float = 0.20,
    m2_budget: float = 0.08,
    gap_rel_budget: float = 0.15,
    so5_anisotropy_budget: float = 0.01,
) -> dict:
    """Fail-closed evaluation of all physical, statistical, and numerical gates.

    Note: descendant_gls is tracked independently for DeltaS_desc gating and does NOT
    invalidate conserved-current DeltaS_J = 2 E_S / E_J at finite N where 1/N conformal
    symmetry breaking makes descendant spacings genuinely unequal.
    """
    ps = main_summary["primary_singlet"]
    snr_ok = (
        ps.get("snr", {}).get("status") == "CONDITIONAL_PASS"
        if "snr" in ps
        else (ps.get("status") == "CONDITIONAL" and ps.get("se", 1e9) > 0 and ps.get("E_S", 0) / ps.get("se", 1e9) >= 2.0)
    )
    j_fit = main_summary.get("multiplet_fits", {}).get("current_J", {})
    j_plateau = j_fit.get("plateau", {})
    current_ok = j_plateau.get("status") == "CONDITIONAL_PASS" and j_fit.get("value") is not None
    flags = {
        "primary_singlet_resolved": ps.get("status") == "CONDITIONAL" and ps.get("E_S") is not None,
        "current_window_plateau": current_ok,
        "current_normalized_singlet": current_ok and ps.get("DeltaS_J") is not None,
        "singlet_snr": bool(snr_ok),
        "window_plateau": main_summary["singlet_window_plateau"].get("status") == "CONDITIONAL_PASS",
        "reweight_ess": main_summary["reweight_ess_fraction"] >= 0.85,
        "thermal_drift": all(
            v.get("z") is not None
            and abs(v["z"]) < 2.5
            and (v.get("z_B3_B1") is None or abs(v["z_B3_B1"]) < 2.5)
            for v in main_summary["drift"].values()
        ),
        "autocorrelation": all(
            v.get("status") == "CONDITIONAL" for v in main_summary["autocorrelation"].values()
        ),
        "end_to_end_high_precision": main_summary["high_precision"].get("status") == "EMPIRICALLY_VERIFIED_HIGH_PREC",
    }
    if "so5_anisotropy" in main_summary and main_summary["so5_anisotropy"].get("bound") is not None:
        flags["so5_anisotropy"] = bool(main_summary["so5_anisotropy"]["bound"] < so5_anisotropy_budget)

    controls = {}
    control_arms = [("dt_control", dt_control_summary), ("theta_control", theta_control_summary)]
    if thermal_control_summary is not None or require_thermal_control:
        control_arms.append(("thermal_control", thermal_control_summary))
    for label, ctrl in control_arms:
        if ctrl is None:
            flags[label] = False
            controls[label] = {"status": "UNRESOLVED_MISSING_CONTROL_RUN"}
            continue
        e_main = main_summary["equal_time"]["energy"]
        e_ctrl = ctrl["equal_time"]["energy"]
        m_main = main_summary["equal_time"]["m2"]
        m_ctrl = ctrl["equal_time"]["m2"]
        c_e = analysis.compare_control(
            float(e_main["value"]), float(e_ctrl["value"]), float(e_main["se"]), float(e_ctrl["se"]), budget=energy_budget
        )
        c_m = analysis.compare_control(
            float(m_main["value"]), float(m_ctrl["value"]), float(m_main["se"]), float(m_ctrl["se"]), budget=m2_budget
        )
        s_main = main_summary["primary_singlet"]
        s_ctrl = ctrl["primary_singlet"]
        j_ctrl = ctrl.get("multiplet_fits", {}).get("current_J", {})
        ctrl_current_ok = j_ctrl.get("plateau", {}).get("status") == "CONDITIONAL_PASS" and j_ctrl.get("value") is not None
        compatible_currents = current_ok and ctrl_current_ok and np.allclose(
            j_fit["window"], j_ctrl["window"], rtol=0, atol=1e-12
        )
        if compatible_currents:
            c_j = analysis.compare_control(
                j_fit["value"], j_ctrl["value"], j_fit["se"], j_ctrl["se"],
                budget=analysis.CURRENT_RELATIVE_BUDGET * j_fit["value"],
            )
            c_j["statistically_consistent"] = abs(c_j["difference"]) <= 2.5 * c_j["se_difference"]
            c_j["within_precision_budget"] = c_j["bound"] <= c_j["budget"]
            if not c_j["statistically_consistent"]:
                c_j["status"] = "UNRESOLVED_CURRENT_DIFFERENCE"
        else:
            c_j = {"status": "UNRESOLVED_CURRENT_WINDOW_OR_PLATEAU",
                   "main_plateau_passed": current_ok, "control_plateau_passed": ctrl_current_ok}
        if compatible_currents and s_main.get("DeltaS_J") is not None and s_ctrl.get("DeltaS_J") is not None:
            c_ds = analysis.compare_control(
                float(s_main["DeltaS_J"]),
                float(s_ctrl["DeltaS_J"]),
                float(s_main["DeltaS_J_se"]),
                float(s_ctrl["DeltaS_J_se"]),
                budget=max(0.25, gap_rel_budget * float(s_main["DeltaS_J"])),
            )
        else:
            c_ds = {"status": "UNRESOLVED_SINGLET"}
        ok_c = all(x["status"] == "CONDITIONAL_PASS" for x in (c_e, c_m, c_j, c_ds))
        flags[label] = ok_c
        controls[label] = {"status": "CONDITIONAL_PASS" if ok_c else "UNRESOLVED",
                           "energy": c_e, "m2": c_m, "E_J": c_j, "DeltaS_J": c_ds}

    ed_comp = {}
    if ed_reference is not None:
        ed_ok = True
        for key, qmc_val, qmc_se, ed_val, b_abs in (
            (
                "energy",
                main_summary["equal_time"]["energy"]["value"],
                main_summary["equal_time"]["energy"]["se"],
                ed_reference.get("E0"),
                energy_budget,
            ),
            (
                "m2",
                main_summary["equal_time"]["m2"]["value"],
                main_summary["equal_time"]["m2"]["se"],
                ed_reference.get("m2"),
                m2_budget,
            ),
            (
                "E_phi",
                main_summary["multiplet_fits"].get("phi_perp", {}).get("value"),
                main_summary["multiplet_fits"].get("phi_perp", {}).get("se"),
                ed_reference.get("E_phi"),
                None,
            ),
            (
                "E_J",
                j_plateau.get("value", j_fit.get("value")),
                j_plateau.get("se", j_fit.get("se")),
                ed_reference.get("E_J"),
                None,
            ),
            (
                "E_T",
                main_summary["multiplet_fits"].get("tensor_T", {}).get("value"),
                main_summary["multiplet_fits"].get("tensor_T", {}).get("se"),
                ed_reference.get("E_T"),
                None,
            ),
            (
                "E_S",
                ps.get("E_S"),
                ps.get("se"),
                ed_reference.get("E_S"),
                None,
            ),
            (
                "DeltaS_J",
                ps.get("DeltaS_J"),
                ps.get("DeltaS_J_se"),
                ed_reference.get("DeltaS_J"),
                None,
            ),
        ):
            if ed_val is None:
                if key == "E_J":
                    ed_comp[key] = {"status": "UNRESOLVED_MISSING_ED"}
                    ed_ok = False
                continue
            if qmc_val is None or qmc_se is None or qmc_se <= 0:
                ed_comp[key] = {"status": "UNRESOLVED_QMC", "ED": float(ed_val)}
                ed_ok = False
                continue
            diff = float(qmc_val) - float(ed_val)
            z = diff / float(qmc_se)
            b_lim = float(b_abs if b_abs is not None else max(0.15, gap_rel_budget * abs(float(ed_val))))
            if key == "E_J":
                b_lim = analysis.CURRENT_RELATIVE_BUDGET * abs(float(ed_val))
            bound = abs(diff) + 2.0 * float(qmc_se)
            compatible = abs(z) <= 2.5
            precise = bound <= b_lim
            qualified = key not in ("E_J", "DeltaS_J") or current_ok
            if key in ("E_J", "DeltaS_J"):
                item_ok = qualified and compatible and precise
            else:
                item_ok = (compatible and abs(diff) <= b_lim) or precise
            ed_comp[key] = {
                "status": "PASS" if item_ok else "UNRESOLVED_ED_DEVIATION",
                "estimate_qualified": qualified,
                "statistically_consistent": compatible,
                "within_precision_budget": precise,
                "QMC": float(qmc_val),
                "se": float(qmc_se),
                "ED": float(ed_val),
                "difference": diff,
                "z": z,
                "bound": bound,
                "budget": b_lim,
            }
            if not item_ok:
                ed_ok = False
        flags["ed_benchmark"] = ed_ok

    failed = [k for k, v in flags.items() if not v]
    return {
        "status": "PASS" if not failed else "UNRESOLVED_REQUIRED_GATES",
        "flags": flags,
        "failed_gates": failed,
        "controls": controls,
        "ed_comparison": ed_comp,
        "descendant_gls_diagnostic": main_summary["descendant_gls"]["status"],
    }


def _add_backend_arguments(ap):
    ap.add_argument("--layer-backend", choices=("auto", "cpp", "numba", "numpy"),
                    help="quadrature propagation backend (default: DQCP_V2_LAYER_BACKEND or auto)")
    ap.add_argument("--sampler-backend", choices=("auto", "python", "cpp"),
                    help="slice pCN backend (overrides DQCP_V2_SAMPLER_BACKEND)")
    ap.add_argument("--measurement-backend", choices=("auto", "python", "cpp"),
                    help="spin measurement backend (overrides DQCP_V2_MEASUREMENT_BACKEND)")


def main():  # pragma: no cover
    ap = argparse.ArgumentParser(description="Fail-closed SO(5) DQCP v2 PQMC runner")
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--g", type=float, required=True)
    ap.add_argument("--dt", type=float, default=0.04)
    ap.add_argument("--pilot-ej", type=float, required=True)
    ap.add_argument("--pilot-ephi", type=float, default=None)
    ap.add_argument("--current-fit-window", type=float, nargs=2, metavar=("TAU_MIN", "TAU_MAX"),
                    help="predeclared physical-time window for the current gap")
    ap.add_argument("--chains", type=int, default=64)
    ap.add_argument("--warmup", type=int, default=150)
    ap.add_argument("--block-length", type=int, default=80)
    ap.add_argument("--processes", type=int, default=8)
    ap.add_argument("--batch-chains", type=int, default=None)
    ap.add_argument("--propagator", default="quadrature_strang2", choices=("quadrature_strang2", "mode_strang2", "strang2_sym"))
    _add_backend_arguments(ap)
    ap.add_argument("--seed", type=int, default=20261210)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if args.layer_backend is not None and args.propagator != "quadrature_strang2":
        ap.error("--layer-backend applies to --propagator quadrature_strang2")

    plan = plan_so5_point(
        args.n,
        args.g,
        dt=args.dt,
        pilot_ej=args.pilot_ej,
        pilot_ephi=args.pilot_ephi,
        current_fit_window=args.current_fit_window,
    )
    doc = run_resumable_point(
        plan,
        n_chains=args.chains,
        warmup=args.warmup,
        block_length=args.block_length,
        output_json=args.output,
        root_seed=args.seed,
        propagator_kind=args.propagator,
        propagator_kwargs=None if args.layer_backend is None else {"backend": args.layer_backend},
        sampler_backend=args.sampler_backend,
        measurement_backend=args.measurement_backend,
        processes=args.processes,
        batch_chains=args.batch_chains,
    )
    ps = doc["summary"]["primary_singlet"]
    print(
        f"Completed N={args.n} g={args.g} [{args.propagator}]: "
        f"E_S={ps.get('E_S')} +- {ps.get('se')}, DeltaS_J={ps.get('DeltaS_J')} +- {ps.get('DeltaS_J_se')}",
        flush=True,
    )


if __name__ == "__main__":
    main()
