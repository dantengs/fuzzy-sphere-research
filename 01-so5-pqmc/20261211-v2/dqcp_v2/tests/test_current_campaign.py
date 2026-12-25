import tempfile
from pathlib import Path
import unittest

import numpy as np

from dqcp_v2 import current_campaign as campaign
from dqcp_v2 import parallel
from dqcp_v2.cluster_stage1_campaign import build_point_plans, STAGE1_SPECS
from dqcp_v2.so5_pqmc import load_verified_checkpoints


def tiny_config():
    pairs = [[3,3], [7,7], [3,5], [5,7]]
    plan = {"N":2, "g":1., "dt":.04, "slices":10, "pairs":pairs, "taus":[0.,.08], "n_anchors":2}
    return dict(schema="test", plan=plan, point="tiny", arm="main", seed=1122, task_id="current_test",
                propagator_kind="quadrature_strang2", step=.3, warmup=1, collective_step=.25,
                bridge_weight=.25, bridge_theta0=.9, bridge_geometry="orbital_rotating",
                init_mode="gaussian", block_length=2, measure_every=2)


class CurrentCampaignTests(unittest.TestCase):
    def test_physical_anchors_match_old_main_and_exactly_match_across_dt(self):
        for point in campaign.WINDOWS:
            plans = {a: campaign.build_current_plan(point,a) for a in campaign.ARMS}
            main, half, deep = (plans[a] for a in ("main","dt_half","theta_deep"))
            old = build_point_plans(STAGE1_SPECS[point])["main"]
            self.assertEqual(main["pairs"][:len(old["pairs"])], old["pairs"])
            np.testing.assert_array_equal(half["pairs"], np.asarray(main["pairs"])*2)
            np.testing.assert_array_equal(deep["pairs"], np.asarray(main["pairs"])+(deep["slices"]-main["slices"])//2)
            self.assertEqual(main["theta"], half["theta"])
            self.assertEqual(main["taus"], half["taus"])
            for p in plans.values():
                pairs = set(map(tuple, p["pairs"]))
                self.assertEqual({(p["slices"]-b,p["slices"]-a) for a,b in pairs},pairs)
                self.assertEqual(len(pairs),p["n_anchors"]*len(p["taus"]))

    def test_weighted_current_matches_all_channel_production_chain(self):
        conf = tiny_config()
        with tempfile.TemporaryDirectory() as temp:
            arr = campaign._run_chain(conf, 2, temp)
        plan = conf["plan"]
        full = parallel.run_singlet_chains(n=2, g=1., dt=.04, slices=10,
            chain_ids=(2,), root_seed=conf["seed"], task_id=conf["task_id"], pairs=plan["pairs"],
            block_length=2, warmup=1, step=.3, sampler="slice_pcn", all_channels=True,
            bridge_weight=.25, bridge_theta0=.9, collective_step=.25, measure_every=2,
            propagator_kind="quadrature_strang2")["chains"][0]
        for b in ("B1", "B2", "B3"):
            np.testing.assert_allclose(arr[b+"_channel_current_J"],full["channel_raw_sums"][b]["current_J"], atol=1e-13)
            np.testing.assert_allclose(arr[b+"_weight_numerator"],full["blocks"][b]["weight_numerator"], atol=1e-14)
        np.testing.assert_allclose(arr["series_weight"][0],full["series"]["weight"])
        np.testing.assert_allclose(arr["series_accept"][0],full["series"]["accept"])

    def test_resume_and_configuration_integrity(self):
        import json
        conf = tiny_config()
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp)
            path = campaign.run_arm(conf, dest, workers=1, chain_start=4, chains=1)
            first = json.loads(path.read_text(encoding="utf8"))
            self.assertEqual(first["completed_chain_ids"],[4])
            self.assertEqual(load_verified_checkpoints(first)["chain_ids"].tolist(),[4])
            campaign.run_arm(conf, dest, workers=1, chain_start=4, chains=1)
            self.assertEqual(json.loads(path.read_text(encoding="utf8"))["checkpoint_files"],first["checkpoint_files"])
            with self.assertRaisesRegex(ValueError,"configuration"):
                campaign.run_arm(dict(conf,block_length=10),dest,1,4,1)
            ck = Path(first["checkpoint_files"][0]["path"])
            ck.write_bytes(ck.read_bytes()+b"corrupt")
            with self.assertRaisesRegex(ValueError,"checksum"):
                campaign.run_arm(conf,dest,1,4,1)


if __name__ == "__main__":
    unittest.main()
