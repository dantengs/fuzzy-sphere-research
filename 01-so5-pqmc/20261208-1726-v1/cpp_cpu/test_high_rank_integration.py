"""Linux native integration tests. All checkpoint/shard outputs live in temporary directories.

Finite-Theta checks compare the same energy and correlator quantities. Sampling
uncertainty and a stated finite-dt allowance are retained; a noisy pair is not
claimed to establish asymptotic convergence.
"""
import os
import sys
import tempfile
from pathlib import Path
import unittest

os.environ["OPENBLAS_NUM_THREADS"]="1"
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))


class HighRankIntegration(unittest.TestCase):
    def test_matched_tape_observables_do_not_change_sampling(self):
        import numpy as np
        from cpp_cpu.wrapper import Engine,replay_inputs
        from cpp_cpu.operators import extended_high_rank_operators
        inputs=replay_inputs(6,1.,.04,8,4,5,91841)
        options=dict(warmup=2,step=.25,tau_steps=[0,2],bridge_weight=.25)
        old=Engine(6,1.,.04).run(*inputs,**options)
        for selection in [dict(higher_order=True), dict(operators=extended_high_rank_operators(6))]:
            new = Engine(6, 1., .04, **selection).run(*inputs, **options)
            for key in ("decisions", "accepts", "final_fields", "steps", "weights", "samples",
                        "multipole_samples", "tuned_step_by_chain"):
                np.testing.assert_array_equal(new[key], old[key], err_msg=key)
            for group in ("means_2pt", "means_1pt_t1", "means_1pt_t2", "means_1pt_by_time"):
                for name, expected in old["correlator_data"][group].items():
                    np.testing.assert_array_equal(new["correlator_data"][group][name], expected)
            self.assertIn("t5", new["correlator_data"]["means_2pt"])

    def test_live_replay_and_measurement_partition(self):
        import numpy as np
        from cpp_cpu.wrapper import run_chains_cpp
        from cpp_cpu.operators import extended_high_rank_operators
        # Live uses native RNG, distinct from NumPy replay. Compare unchanged
        # native streams with/without the plan; replay is checked above.
        def run(**selection):
            return run_chains_cpp(6, 1., .32, 8, 2, 4, 4, 771, .25,
                                  correlator_tau_steps=[0, 2], bridge_weight=.25,
                                  multipoles=True, return_state=True, **selection)
        baseline = run()
        for selection in [dict(higher_order=True), dict(operators=extended_high_rank_operators(6))]:
            live = run(**selection)
            for key in ("samples", "multipole_samples", "weights", "accepts", "final_fields",
                        "tuned_step_by_chain"):
                np.testing.assert_array_equal(live[key], baseline[key], err_msg=key)

    def test_parallel_resume_shards_and_plan_mismatch(self):
        import numpy as np
        from cpp_cpu.operators import higher_order_operators,standard_operators
        from so5_sphere_qmc.parallel import run_parallel,merge_shard_files
        specs=higher_order_operators(5)
        common=dict(n=5,g=1.,theta=.32,slices=8,warmup=2,chains=4,step=.25,
                    method="pcn",engine="cpp",workers=2,multipoles=True,
                    correlator_tau_steps=[0,2],bridge_weight=.25,operators=specs)
        with tempfile.TemporaryDirectory() as tmp:
            ckpt=Path(tmp)/"checkpoint"
            full=run_parallel(sweeps=4,seed=991,batch_sweeps=2,**common)
            run_parallel(sweeps=2,seed=991,batch_sweeps=2,checkpoint_dir=ckpt,**common)
            resumed=run_parallel(sweeps=4,seed=991,batch_sweeps=2,checkpoint_dir=ckpt,resume=True,**common)
            self.assertEqual(full["energy"],resumed["energy"])
            for name in ("phi_perp","t3","t5"):
                np.testing.assert_array_equal(full["correlators"]["channels"][name]["C"],
                                              resumed["correlators"]["channels"][name]["C"])
            for incompatible in (None,standard_operators(5)):
                with self.assertRaises(ValueError):
                    run_parallel(sweeps=4,seed=991,batch_sweeps=2,checkpoint_dir=ckpt,resume=True,
                                 **dict(common,operators=incompatible))
            paths=[Path(tmp)/("s%d.pkl.gz"%i) for i in range(2)]
            for i,path in enumerate(paths):
                run_parallel(sweeps=2,seed=881+i,shard_export_path=path,**common)
            merged=merge_shard_files(paths,operators=specs)
            self.assertEqual(merged["chains"],8)
            with self.assertRaises(ValueError):merge_shard_files(paths,operators=standard_operators(5))
            # Default checkpoint -> custom is the inverse mismatch direction.
            default_ckpt=Path(tmp)/"default"
            run_parallel(sweeps=2,seed=22,checkpoint_dir=default_ckpt,**dict(common,operators=None))
            with self.assertRaises(ValueError):
                run_parallel(sweeps=4,seed=22,checkpoint_dir=default_ckpt,resume=True,**common)

    def test_n4_finite_theta_ed_two_mesh_consistency(self):
        import numpy as np
        from so5_sphere_qmc.parallel import run_parallel
        from so5_sphere_qmc.ed_correlators import exact_correlators
        theta=.4
        taus=[0.,.08,.16]
        exact=exact_correlators(4,1.,theta,taus,higher_order=True)
        for index,dt in enumerate((.04,.02)):
            result=run_parallel(n=4,g=1.,theta=theta,slices=round(theta/dt),warmup=40,sweeps=160,
                chains=64,seed=74100+index,step=.5,method="pcn",engine="cpp",workers=2,
                higher_order=True,multipoles=True,bridge_weight=.25,
                correlator_tau_steps=[round(t/dt) for t in taus],auto_tune_step=True)
            err=abs(result["energy"]-exact["energy"])
            # Five-SE sampling interval plus an explicit O(dt) residual budget.
            allowance=5*result["energy_se"]+2*dt
            self.assertLessEqual(err,allowance)
            for name in ("phi_perp","tensor_T","t3","t4"):
                ch=result["correlators"]["channels"][name]
                observed=np.asarray(ch["C"])
                target=np.asarray(exact["channels"][name])
                se=np.asarray(ch["C_se"])
                self.assertTrue(np.all(np.isfinite(observed)))
                self.assertTrue(np.all(abs(observed-target)<=5*se+2*dt*np.maximum(1,abs(target))),name)


if __name__=="__main__":unittest.main()
