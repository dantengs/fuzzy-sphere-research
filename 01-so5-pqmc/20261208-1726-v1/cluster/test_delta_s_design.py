"""Pure Python checks of the entire frozen design, without a native library."""
import json
import math

import numpy as np
import pytest

from cluster import delta_s_design as design
from so5_sphere_qmc.correlators import build_time_pairs, _run_gevp


def test_complete_grid_deterministic_and_sampling_contract():
    tasks = design.build_tasks()
    assert len(tasks) == 70
    assert [(t["n"],t["g"]) for t in tasks] == [(n,g) for n in design.SIZES for g in design.COUPLINGS]
    assert len({t["task_id"] for t in tasks}) == len({t["seed"] for t in tasks}) == 70
    assert json.dumps(tasks,sort_keys=True) == json.dumps(design.build_tasks(),sort_keys=True)
    for task in tasks:
        cfg = task["cfg"]
        assert cfg["n"] == task["n"] and cfg["g"] == task["g"] and cfg["seed"] == task["seed"]
        assert cfg["chains"] == 256 and cfg["batch_sweeps"] == 50
        assert task["sweep_stages"] == [800,1600,2400]
        assert cfg["warmup"] == (1000 if task["n"]<=12 else 1200 if task["n"]<=20 else 1500)
        assert (cfg["engine"],cfg["backend"],cfg["method"],cfg["propagator"]) == ("cpp","banded","pcn","strang4")
        assert cfg["fss_lmax"] == 2 and cfg["auto_tune_step"]
        assert (cfg["bridge_weight"],cfg["bridge_theta0"]) == (.25,.9)


@pytest.mark.parametrize("n", design.SIZES)
@pytest.mark.parametrize("g", design.COUPLINGS)
def test_all_geometry_gates_and_minimal_slice_rounding(n,g):
    geo = design.geometry(n,g)
    dt, length, stride = geo["dt"], geo["slices"], geo["anchor_grid_step"]
    lags, buffer = geo["correlator_tau_steps"], geo["min_buffer"]
    assert dt == (.04 if g<=1.2 else .02 if g<4 else .01)
    assert g*geo["theta"] <= 23 and g*dt <= .06+1e-14
    assert g*2*buffer*dt/math.sqrt(n) >= 2.8
    assert len(lags)>=13 and np.all(np.diff(lags)==stride)
    assert length % (2*stride) == 0 and buffer % stride == 0
    minimum = 2*buffer+lags[-1]+6*stride
    assert length >= minimum and length-2*stride < minimum
    assert lags[-1]*dt >= .95*geo["time_alpha_heuristic"]
    if .7<=g<=1.5:
        assert 2*buffer*dt >= 2.4*math.sqrt(n)
    pairs, mapping = build_time_pairs(length,lags,n_anchors=6,min_buffer=buffer,anchor_grid_step=stride)
    for lag, pp in mapping.items():
        assert len(pp)==6
        assert all(a>=buffer and b<=length-buffer and b-a==lag for a,b in pp)
        assert {(length-b,length-a) for a,b in pp} == set(pp)
    assert geo["pair_count"]==len(pairs)


def test_low_coupling_depth_and_field_count_g4():
    assert 1450 <= design.geometry(32,.3)["slices"] <= 1600
    from so5_sphere_qmc.banded import make_channels
    for n in (3,8,32):
        for g in (1.,4.):
            nf = make_channels(n,g,.01,propagator="strang4").n_fields
            assert nf == design.geometry(n,g)["n_fields"] == (5 if g==4 else 7)*n*n


@pytest.mark.parametrize("n", (3,)+design.SIZES)
def test_focus_nine_operator_layout_without_loading_native(n):
    from cpp_cpu.operators import PairSingletBlock
    from cpp_cpu.wrapper import CompiledPlan
    ops = design.operators(n)
    assert tuple(op.name for op in ops)==design.FOCUS9
    assert isinstance(ops[0],PairSingletBlock)
    plan = CompiledPlan(n,ops)
    singlet_dim = 2 if n==3 else 3
    assert plan.width==8+singlet_dim**2
    assert plan.layout[0][3:]==((singlet_dim,singlet_dim),(singlet_dim,))


@pytest.mark.parametrize("g", design.COUPLINGS)
def test_uniform_lags_support_actual_held_out_gevp(g):
    geo = design.geometry(8,g)
    tau = np.array(geo["correlator_tau_steps"])*geo["dt"]
    rates = np.array([1.,1.8,2.7])
    full = np.array([np.diag(np.exp(-rates*t)) for t in tau])
    loo = np.array([[np.diag(np.exp(-rates*(1+delta)*t)) for t in tau]
                    for delta in (-.003,-.001,.001,.003)])
    result = _run_gevp(tau,full,loo,fit_tau_min=0.)
    assert result["gap"] == pytest.approx(1.,rel=1e-8)
    assert result["used_training_point_in_fit"] is False
    assert len(result["fit_window_taus"])>=2
    assert all(t>result["t_d"] for t in result["fit_window_taus"])


def test_three_pool_deterministic_schedule_heavy_pinning_and_memory_components():
    tasks = design.build_tasks()
    plan = design.resource_plan(tasks)
    assert [p["nodes"] for p in plan["pools"]]==[5,3,3]
    assert [p["workers"] for p in plan["pools"]]==[256,128,96]
    assert [p["available_after_hours"] for p in plan["pools"]]==[0,5,5]
    assert plan==design.resource_plan(list(reversed(tasks)))
    assert {a["pool"] for a in plan["allocations"]}=={"epyc9755","epyc7j13","xeon84xx"}
    lookup={t["task_id"]:t for t in tasks}
    for allocation in plan["allocations"]:
        task=lookup[allocation["task_id"]]
        if task["n"]>=28 or (task["n"]>=24 and task["g"]==.3):
            assert allocation["pool"]=="epyc9755"
        assert allocation["planned_start_hours"]>=allocation["available_after_hours"]
        mem=allocation["memory"]
        assert mem["measured_peak_rss_bytes"] is None
        assert mem["native_chain_count"]==256
        assert mem["bound_bytes"]>=sum(mem["components_bytes"].values())
        assert int(mem["slurm_mem"][:-1])*1024**3>=mem["bound_bytes"]
        parts=mem["components_bytes"]
        assert parts["joint_two_extra_cut_stacks_exact"]>0
        assert parts["joint_endpoint_densities_exact"]>0
        assert parts["legacy_endpoint_effective_matrices_exact"]>0
        assert parts["python_fields_one_copy_exact"]==256*task["cfg"]["slices"]*task["geometry"]["n_fields"]*8
        assert allocation["time"]["not_a_completion_promise"]
    for pool in plan["pools"]:
        for slot in range(pool["nodes"]):
            jobs=[a for a in plan["allocations"] if a["pool"]==pool["pool"] and a["node_slot"]==slot]
            assert all(a["planned_finish_hours"]<=b["planned_start_hours"] for a,b in zip(jobs,jobs[1:]))


def test_smoke_is_small_n3_with_g4_branch_and_same_operator_contract():
    tasks=design.build_tasks(smoke=True)
    assert [(t["n"],t["g"]) for t in tasks]==[(3,1.),(3,4.)]
    for t in tasks:
        assert t["cfg"]["workers"]==1 and t["cfg"]["chains"]==4
        assert t["cfg"]["warmup"]==2 and t["sweep_stages"]==[2,4,6]
        assert t["operator_names"]==list(design.FOCUS9)


@pytest.mark.parametrize("n,g", [(8,g) for g in design.COUPLINGS]+[(32,.3)])
def test_full_focus9_summary_pedestal_difference_and_default_held_out_grid(n,g):
    """Use real matrix curves, anchor VEVs and public production summary paths.

    A constant connected pedestal remains after VEV subtraction, so the
    point-split difference really must remove it. No gaps or fit outputs are
    mocked, and the public wrapper retains the default fit_tau_min=0.05.
    """
    from cpp_cpu.wrapper import summarize_plan_correlators
    geo=design.geometry(n,g)
    steps=geo["correlator_tau_steps"]
    tau=np.array(steps)*geo["dt"]
    pairs,mapping=build_time_pairs(geo["slices"],steps,n_anchors=6,
                                 min_buffer=geo["min_buffer"],anchor_grid_step=geo["anchor_grid_step"])
    times=sorted({t for pp in pairs for t in pp})
    chains=12
    variations=np.linspace(-.002,.002,chains)
    rates={"current_J":2.,"phi_perp":.6,"dphi":1.6,"ddphi":2.6,
           "dJ":3.,"tensor_T":1.2,"dT":2.2,"phi_para":.6}
    m2={name:np.exp(-(1+variations[:,None])*rate*tau[None,:]) for name,rate in rates.items()}
    vev=np.array([.5,.2,.3])
    singlet_rates=np.array([3.,1.4,2.3])
    pedestal=np.diag([.07,.04,.03])
    decays=np.array([[np.diag(np.exp(-singlet_rates*(1+d)*t)) for t in tau] for d in variations])
    m2["singlet_S"]=decays+np.outer(vev,vev)+pedestal
    m2["phi_para"]+=.2**2
    endpoint={"singlet_S":np.broadcast_to(vev,(chains,len(tau),3)).copy(),
              "phi_para":np.full((chains,len(tau)),.2)}
    bytime={"singlet_S":np.broadcast_to(vev,(chains,len(times),3)).copy(),
            "phi_para":np.full((chains,len(times)),.2)}
    data={"n":n,"g":g,"theta":geo["theta"],"slices":geo["slices"],"dt":geo["dt"],
          "taus":tau.tolist(),"tau_steps":steps,"anchor_grid_step":geo["anchor_grid_step"],
          "unique_times":times,"step_map":mapping,
          "min_exterior_buffer_tau":geo["min_buffer"]*geo["dt"],
          "singlet_labels":["H_pair","V2_pair","V4_pair"],
          "means_2pt":m2,"means_1pt_t2":endpoint,"means_1pt_t1":endpoint,
          "means_1pt_by_time":bytime}
    result=summarize_plan_correlators(data,design.operators(n),
                                     deterministic_weights=True,calibration_diagnostics=True,
                                     return_jackknife=True)
    singlet=result["channels"]["singlet_S"]
    shift=singlet["diff_shift_indices"]
    # The production code starts at three indices, but can choose two to
    # preserve anchor parity on an integer common grid.
    assert shift in (2,3)
    assert singlet["diff_shift_tau"]==pytest.approx(tau[shift]-tau[0])
    assert singlet["diff_shift_steps"]==steps[shift]-steps[0]
    expected=decays.mean(axis=0)[:-shift]-decays.mean(axis=0)[shift:]
    np.testing.assert_allclose(singlet["diff_C_matrix"],expected,rtol=2e-12,atol=2e-15)
    diff=singlet["gevp_ps_diff"]
    assert diff["gap"] is not None and diff["gap"]>0
    assert diff["gap"]==pytest.approx(1.4,rel=1e-4)
    assert diff["used_training_point_in_fit"] is False
    assert len(diff["fit_window_taus"])>=2
    assert all(t>diff["t_d"] and t>=.05-1e-12 for t in diff["fit_window_taus"])
    assert singlet["gap_method"]=="gevp_ps_diff"
    assert len(result["gap_jackknife"]["replicates"])==chains
    assert set(design.FOCUS9).issubset(result["gap_jackknife"]["channels"])
    assert "singlet_S" in result["self_calibrated"]["dimensions"]
