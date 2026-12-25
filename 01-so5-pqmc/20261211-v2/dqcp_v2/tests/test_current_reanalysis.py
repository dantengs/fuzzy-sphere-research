import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from dqcp_v2.current_reanalysis import analyze_manifest, confirm


class CurrentCheckpointTests(unittest.TestCase):
    def test_weighted_current_controls_and_incomplete_arm(self):
        rng = np.random.default_rng(98)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = {}
            for arm, factor, shift in (("main", 1, 0), ("dt_half", 2, 0), ("theta_deep", 1, 20)):
                dt = 0.04 / factor
                steps = np.arange(16)
                pairs = [[(100 + shift)*factor, (100 + shift + i)*factor] for i in range(len(steps))]
                plan = {"N": 12, "g": 1, "pairs": pairs, "dt": dt, "theta": (260 + 2*shift)*0.04,
                        "current_fit_window": [0.12, 0.44]}
                w = rng.uniform(0.5, 2, (3, 24))
                amp = rng.uniform(1, 2, size=(1, 24, 1))
                v = w[:, :, None] * amp * np.exp(-3.12 * steps * 0.04)
                path = root / (arm + ".npz")
                ids = list(range(24))
                arrays = {"chain_ids": ids}
                for i in range(3):
                    arrays[f"B{i+1}_weight_numerator"] = w[i]
                    arrays[f"B{i+1}_channel_current_J"] = v[i]
                np.savez(path, **arrays)
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                doc = {"plan": plan, "seed": 87, "task_id": arm, "planned_chain_ids": ids,
                       "completed_chain_ids": ids, "checkpoint_files": [
                           {"path": str(path), "sha256": digest, "chain_ids": ids}]}
                doc.update(schema="dqcp-v2-current-arm-v1", point="N12_g1.0", arm=arm, sampler="slice_pcn",
                           propagator_kind="quadrature_strang2", field_dist="gaussian", init_mode="gaussian",
                           bridge_weight=0.25, bridge_theta0=0.9, bridge_geometry="orbital_rotating",
                           collective_step=0.25, source_sha256={"sampler": "test"})
                manifest = root / (arm + ".json")
                manifest.write_text(json.dumps(doc), encoding="utf8")
                records[arm] = analyze_manifest(manifest)
                fit = records[arm]["fits"]["current"]
                self.assertAlmostEqual(fit["value"], 3.12)
                self.assertEqual(fit["status"], "CONDITIONAL_PASS")
            output = confirm(records, tuple(records))
            self.assertEqual(output["status"], "PASS_CURRENT_CONTROLS")
            self.assertAlmostEqual(output["E_J"], 3.12)
            records["dt_half"]["planned"] += 1
            self.assertIsNone(confirm(records, tuple(records))["E_J"])
            path.write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                analyze_manifest(manifest)
