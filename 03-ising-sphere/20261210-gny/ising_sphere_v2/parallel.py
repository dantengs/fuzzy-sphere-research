"""Deterministic multi-process chain execution, autocorrelation, and drift diagnostics."""

from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
import numpy as np
from .model import get_cached_model
from .propagator import CenteredDensityPropagator
from .sampler import JointLayerMALASampler, JointLayerSlicePCNSampler
from .observables import measure_midpoint, reweight_chains


def integrated_autocorrelation(series_by_chain):
    """Pooled within-chain initial-positive integrated autocorrelation time tau_int."""
    arr = np.asarray(series_by_chain, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] < 8 or not np.isfinite(arr).all():
        return {"tau_int": float("nan"), "window": 0, "status": "SERIES_TOO_SHORT"}
    n_chains, n_steps = arr.shape
    centered = arr - np.mean(arr, axis=1, keepdims=True)
    c0 = float(np.mean(centered * centered))
    if c0 <= 0.0:
        return {"tau_int": 0.5, "window": 0, "status": "CONSTANT_SERIES"}
    tau = 0.5
    max_lag = min(n_steps // 3, 200)
    win = 0
    for lag in range(1, max_lag + 1):
        c_lag = float(np.mean(centered[:, :-lag] * centered[:, lag:]))
        rho_lag = c_lag / c0
        if rho_lag <= 0.0:
            break
        tau += rho_lag
        win = lag
    ess = (n_chains * n_steps) / max(2.0 * tau, 1.0)
    return {
        "tau_int": float(tau),
        "window": int(win),
        "ess_estimate": float(ess),
        "status": "OK" if n_steps >= 20 * tau else "SHORT_RELATIVE_TO_TAU",
    }


def _run_single_chain(job):
    from contextlib import nullcontext
    try:
        from threadpoolctl import threadpool_limits
        ctx_mgr = threadpool_limits(limits=1)
    except ImportError:
        ctx_mgr = nullcontext()

    with ctx_mgr:
        model = get_cached_model(job["n_cut"])
        prop = CenteredDensityPropagator(model, job["g"], job["dt"])
        if job["sampler"] == "mala":
            sampler = JointLayerMALASampler(
                prop,
                job["slices"],
                job["root_seed"],
                job["task_id"],
                job["chain_id"],
                step=job["step"],
                warmup_pairs=job["warmup_pairs"],
            )
        elif job["sampler"] == "slice_pcn":
            sampler = JointLayerSlicePCNSampler(
                prop,
                job["slices"],
                job["root_seed"],
                job["task_id"],
                job["chain_id"],
                step=job["step"],
                warmup_pairs=job["warmup_pairs"],
            )
        else:
            raise ValueError(f"unknown sampler: {job['sampler']}")

        for _ in range(job["warmup_pairs"]):
            sampler.sweep_pair()

        n_meas = int(job["measurements"])
        meas_every = int(job["measure_every"])
        check_fierz = bool(job["check_density_energy"])

        # Track 3 sequential blocks B1, B2, B3 for equilibration drift check (as in dqcp_v2)
        b_len = max(1, n_meas // 3)
        phase_sum = 0.0j
        energy_sum = 0.0j
        s_ell_sum = np.zeros(2 * model.n_cut, dtype=np.complex128)
        z_k_sum = np.zeros(model.n_cut, dtype=np.complex128)

        block_sums = [
            {"count": 0, "phase": 0.0j, "energy": 0.0j, "s0": 0.0j, "s1": 0.0j}
            for _ in range(3)
        ]
        s0_series = np.empty(n_meas, dtype=np.float64)
        s0_unsigned_series = np.empty(n_meas, dtype=np.float64)
        e_series = np.empty(n_meas, dtype=np.float64)
        phase_series = np.empty(n_meas, dtype=np.float64)
        acc_rates = np.empty(n_meas, dtype=np.float64)
        max_fierz_diff = 0.0
        worst_mid = {"overlap_condition": 0.0, "fields": None}

        for m_idx in range(n_meas):
            acc_acc = 0.0
            for _ in range(meas_every):
                acc_acc += sampler.sweep_pair()
            acc_rates[m_idx] = acc_acc / meas_every

            mid = sampler.midpoint_state()
            ph = mid["phase"]
            obs = measure_midpoint(
                model,
                mid["rho"],
                job["g"],
                check_density_energy=check_fierz,
            )
            max_fierz_diff = max(max_fierz_diff, obs["fierz_energy_diff"])

            phase_sum += ph
            energy_sum += ph * obs["energy"]
            s_ell_sum += ph * obs["S_ell"]
            z_k_sum += ph * obs["Z_k"]

            s0_series[m_idx] = (ph * obs["S_ell"][0]).real
            s0_unsigned_series[m_idx] = obs["S_ell"][0].real
            e_series[m_idx] = (ph * obs["energy"]).real
            phase_series[m_idx] = ph.real

            b_idx = min(2, m_idx // b_len)
            block_sums[b_idx]["count"] += 1
            block_sums[b_idx]["phase"] += ph
            block_sums[b_idx]["energy"] += ph * obs["energy"]
            block_sums[b_idx]["s0"] += ph * obs["S_ell"][0]
            block_sums[b_idx]["s1"] += ph * obs["S_ell"][1]

            if job["track_worst_path"] and mid["overlap_condition"] > worst_mid["overlap_condition"]:
                worst_mid = {
                    "overlap_condition": mid["overlap_condition"],
                    "fields": sampler.fields.copy(),
                }

        return {
            "chain_id": job["chain_id"],
            "count": n_meas,
            "phase_sum": phase_sum,
            "energy_sum": energy_sum,
            "S_ell_sum": s_ell_sum,
            "Z_k_sum": z_k_sum,
            "final_step": sampler.step,
            "mean_accept": float(np.mean(acc_rates)),
            "worst_condition": sampler.worst_condition,
            "worst_qr_residual": sampler.worst_qr_residual,
            "max_fierz_diff": max_fierz_diff,
            "blocks": block_sums,
            "s0_series": s0_series,
            "s0_unsigned_series": s0_unsigned_series,
            "e_series": e_series,
            "phase_series": phase_series,
            "worst_mid": worst_mid if job["track_worst_path"] else None,
        }


def default_slices_for_tproj(n_cut, *, t_proj=0.6, max_dt=0.1):
    """Choose smallest even L_tau >= 2 with dt = (t_proj * R) / L_tau <= max_dt."""
    n0 = int(n_cut) * (int(n_cut) + 1)
    r = float(np.sqrt(n0 / 2.0))
    theta = float(t_proj * r)
    slices = max(2, int(np.ceil(theta / float(max_dt) - 1e-12)))
    if slices % 2 == 1:
        slices += 1
    return slices, theta / slices, theta, r


def run_ising_chains(
    *,
    n_cut,
    g,
    slices,
    dt,
    chain_ids,
    root_seed,
    task_id,
    warmup_pairs=100,
    measurements=150,
    measure_every=1,
    sampler="mala",
    step=None,
    processes=1,
    executor=None,
    check_density_energy=False,
    track_worst_path=False,
    theta_deg_grid=None,
):
    """Run independent chains in parallel (process-count invariant) and reweight."""
    ids = tuple(int(c) for c in chain_ids)
    if len(ids) < 3 or len(set(ids)) != len(ids):
        raise ValueError("need >= 3 unique chain_ids")
    default_step = 0.25 if sampler == "mala" else 0.30
    init_step = float(default_step if step is None else step)

    jobs = [
        {
            "n_cut": int(n_cut),
            "g": float(g),
            "slices": int(slices),
            "dt": float(dt),
            "chain_id": cid,
            "root_seed": int(root_seed),
            "task_id": str(task_id),
            "warmup_pairs": int(warmup_pairs),
            "measurements": int(measurements),
            "measure_every": int(measure_every),
            "sampler": str(sampler),
            "step": init_step,
            "check_density_energy": bool(check_density_energy),
            "track_worst_path": bool(track_worst_path),
        }
        for cid in ids
    ]

    envkeys = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
    before = {k: os.environ.get(k) for k in envkeys}
    try:
        for k in envkeys:
            os.environ[k] = "1"
        if executor is not None:
            raw = list(executor.map(_run_single_chain, jobs))
        elif processes <= 1:
            raw = [_run_single_chain(j) for j in jobs]
        else:
            ctx = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(max_workers=int(processes), mp_context=ctx) as pool:
                raw = list(pool.map(_run_single_chain, jobs))
    finally:
        for k, v in before.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

    by_id = {r["chain_id"]: r for r in raw}
    ordered = [by_id[c] for c in ids]

    n0 = int(n_cut) * (int(n_cut) + 1)
    radius = float(np.sqrt(n0 / 2.0))
    summary = reweight_chains(ordered, radius=radius, theta_deg_grid=theta_deg_grid)

    # Whole-ensemble complex-reweighted B3 - B2 block drift check with delete-one-chain jackknife SE
    # (sums complex numerators/denominators across all chains before dividing, avoiding small-block division blowup)
    b2_ph = np.array([r["blocks"][1]["phase"] for r in ordered], dtype=np.complex128)
    b3_ph = np.array([r["blocks"][2]["phase"] for r in ordered], dtype=np.complex128)
    b2_num = np.array([r["blocks"][1]["s0"] for r in ordered], dtype=np.complex128)
    b3_num = np.array([r["blocks"][2]["s0"] for r in ordered], dtype=np.complex128)
    tot_b2_ph, tot_b3_ph = np.sum(b2_ph), np.sum(b3_ph)
    tot_b2_num, tot_b3_num = np.sum(b2_num), np.sum(b3_num)
    drift_z = float("nan")
    if abs(tot_b2_ph) > 1e-12 and abs(tot_b3_ph) > 1e-12:
        loo_b2_ph = tot_b2_ph - b2_ph
        loo_b3_ph = tot_b3_ph - b3_ph
        if np.all(np.abs(loo_b2_ph) > 1e-12) and np.all(np.abs(loo_b3_ph) > 1e-12):
            central_drift = float((tot_b3_num / tot_b3_ph).real - (tot_b2_num / tot_b2_ph).real)
            loo_drift = ((tot_b3_num - b3_num) / loo_b3_ph).real - ((tot_b2_num - b2_num) / loo_b2_ph).real
            nc = len(ordered)
            se_drift = float(np.sqrt(((nc - 1.0) / nc) * np.sum((loo_drift - np.mean(loo_drift)) ** 2)))
            drift_z = float(central_drift / se_drift) if se_drift > 0 else 0.0

    return {
        "n_cut": int(n_cut),
        "N0": n0,
        "R": radius,
        "g": float(g),
        "slices": int(slices),
        "dt": float(dt),
        "Theta": float(slices * dt),
        "t_proj": float(slices * dt / radius),
        "sampler": str(sampler),
        "warmup_pairs": int(warmup_pairs),
        "measurements_per_chain": int(measurements),
        "measure_every": int(measure_every),
        "mean_accept": float(np.mean([r["mean_accept"] for r in ordered])),
        "mean_final_step": float(np.mean([r["final_step"] for r in ordered])),
        "max_condition": float(max(r["worst_condition"] for r in ordered)),
        "max_qr_residual": float(max(r["worst_qr_residual"] for r in ordered)),
        "max_fierz_diff": float(max(r["max_fierz_diff"] for r in ordered)),
        "autocorr_S0": integrated_autocorrelation([r["s0_series"] for r in ordered]),
        "autocorr_S0_unsigned": integrated_autocorrelation([r["s0_unsigned_series"] for r in ordered]),
        "autocorr_phase": integrated_autocorrelation([r["phase_series"] for r in ordered]),
        "autocorr_energy": integrated_autocorrelation([r["e_series"] for r in ordered]),
        "drift_B3_minus_B2_S0_z": drift_z,
        "summary": summary,
        "chains": ordered,
    }
