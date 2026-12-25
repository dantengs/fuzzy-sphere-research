"""Stress variational analysis, common-mesh extrapolation and native persistence."""
from copy import deepcopy
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cpp_cpu.operators import PairStressGEVP, calibration_operators
from cpp_cpu.wrapper import CompiledPlan, summarize_plan_correlators
from so5_sphere_qmc.correlators import build_time_pairs
from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
from so5_sphere_qmc.parallel import merge_shard_files, run_parallel


STRESS = "stress_Tmn_gevp"


def synthetic(dt):
    # Both variational operators overlap with both exponentials. Only the
    # matrix fit can recover the lower gap exactly on this short time grid.
    specs = [op for op in calibration_operators(4) if op.name in (STRESS, "current_J")]
    t = np.arange(11)*.04
    slices = round(2.0/dt)
    stride = round(.04/dt)
    steps = list(range(0, 11*stride, stride))
    _, anchors = build_time_pairs(slices, steps, n_anchors=4, min_buffer=5*stride,
                                  anchor_grid_step=stride)
    mix = np.array([[1., .6], [.4, 1.]])
    stress, current = [], []
    for delta in np.linspace(-.002, .002, 8):
        stress.append(np.einsum('ia,ta,ja->tij', mix,
            np.exp(-t[:, None]*np.array([3.+delta, 6.-delta])), mix))
        current.append(np.exp(-t*(2.-delta)))
    data = dict(n=4, slices=slices, theta=2., dt=dt, n_anchors=4, anchor_grid_step=stride,
                tau_steps=steps, taus=t, step_map=anchors, min_buffer=5*stride,
                singlet_labels=[], means_2pt={STRESS: stress, 'current_J': current},
                block_metadata=CompiledPlan(4, specs).block_metadata)
    return dict(n=4, g=.9, theta=2., dt=dt, correlators=summarize_plan_correlators(data, specs))


class StressAnalysisIntegration(unittest.TestCase):
    def test_fixed_vector_and_joint_richardson(self):
        coarse, fine = synthetic(.04), synthetic(.02)
        channels = coarse['correlators']['channels']
        stress = channels[STRESS]
        self.assertEqual(stress['one_point_policy'], 'symmetry_known_zero')
        self.assertEqual(stress['gevp_raw']['gevp_mode'], 'fixed_vector')
        self.assertTrue(all(t > stress['gevp_ref_td_tau'] for t in stress['fit_window_taus']))
        self.assertAlmostEqual(stress['gap'], 3., places=5)
        for i, name in enumerate(stress['diagonal_channels']):
            np.testing.assert_allclose(channels[name]['C'], np.asarray(stress['C_matrix'])[:, i, i])
            self.assertGreater(channels[name]['gap'], stress['gap'])
        self.assertGreater(stress['window_min_exterior_buffer_tau'], .5)
        self.assertTrue(stress['eff_gap_covariance']['indices'])
        result = richardson_extrapolate_dt(coarse, fine)
        cov = result['dimension_covariance']
        for key in [STRESS, STRESS+'_V0', STRESS+'_V2']:
            dim = result['dimensions'][key]
            self.assertEqual(dim['status'], 'ok')
            index = cov['channels'].index(key)
            self.assertAlmostEqual(cov['matrix'][index][index], dim['se']**2, places=15)
        self.assertAlmostEqual(result['dimensions'][STRESS]['value'], 3., places=5)
        # All data and scalar fits are identical except for this provenance.
        altered = deepcopy(fine)
        altered['correlators']['channels'][STRESS]['magnetic_components'] = [0]
        mismatch = richardson_extrapolate_dt(coarse, altered)
        self.assertEqual(mismatch['dimensions'][STRESS]['status'], 'stress_tensor_definition_mismatch')
        altered = deepcopy(fine)
        altered['correlators']['step_map'][0] = [(50, 50)]
        self.assertEqual(richardson_extrapolate_dt(coarse, altered)['gaps'][STRESS]['status'],
                         'invalid_insertion_geometry')

    def test_native_four_anchor_resume_and_shards(self):
        specs = calibration_operators(4)
        common = dict(n=4, g=.75, theta=.64, slices=16, warmup=2, chains=4, workers=1,
                      method='pcn', step=.23, operators=specs, engine='cpp',
                      n_anchors=4, min_buffer=2, anchor_grid_step=1, measure_every=1,
                      correlator_tau_steps=[0,1,2,3,4], bridge_weight=.25, batch_sweeps=2)
        with tempfile.TemporaryDirectory() as tmp:
            checkpoint = Path(tmp)/'ckpt'
            full = run_parallel(seed=186, sweeps=4, **common)
            run_parallel(seed=186, sweeps=2, checkpoint_dir=checkpoint, **common)
            resume = run_parallel(seed=186, sweeps=4, checkpoint_dir=checkpoint, resume=True, **common)
            self.assertEqual(full['energy'], resume['energy'])
            self.assertEqual(full['correlators']['channels'][STRESS], resume['correlators']['channels'][STRESS])
            self.assertEqual(full['correlators']['anchor_grid_step'], 1)
            self.assertTrue(all(len(p)==4 for p in resume['correlators']['step_map'].values()))
            changed = dict(common, operators=[PairStressGEVP(avg_spatial=False)])
            with self.assertRaises(ValueError):
                run_parallel(seed=186, sweeps=4, checkpoint_dir=checkpoint, resume=True, **changed)
            with self.assertRaises(ValueError):
                run_parallel(seed=186, sweeps=4, checkpoint_dir=checkpoint, resume=True,
                             **dict(common, anchor_grid_step=None))
            shards = [Path(tmp)/('part%d.pkl.gz' % i) for i in range(2)]
            for i, path in enumerate(shards):
                run_parallel(seed=186+i, sweeps=2, shard_export_path=path, **common)
            merged = merge_shard_files(shards, operators=specs)
            self.assertEqual(merged['chains'], 8)
            self.assertEqual(merged['correlators']['channels'][STRESS]['magnetic_components'], list(range(-2,3)))
            self.assertEqual(merged['correlators']['anchor_grid_step'], 1)
            with self.assertRaises(ValueError):
                merge_shard_files(shards, operators=changed['operators'])


if __name__ == '__main__':
    unittest.main()
