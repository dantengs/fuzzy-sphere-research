import hashlib
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from dqcp_v2 import current_campaign, so5_pqmc


class TestNativeProvenance(unittest.TestCase):
    def test_resolved_library_and_qr_modes(self):
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {
                "DQCP_V2_GREEN_QR": "reference", "DQCP_V2_BRIDGE_QR": "reference"}):
            path = Path(tmp) / "library"
            path.write_bytes(b"library fixture")
            with patch.object(so5_pqmc.propagator, "resolve_backend", return_value=("cpp", path)):
                options, record = so5_pqmc._batch_backend("quadrature_strang2", {"backend": "auto"})
            self.assertEqual(options, {"backend": "cpp"})
            self.assertEqual(record["layer_backend"], "cpp")
            self.assertEqual(record["layer_library"], str(path))
            self.assertEqual(record["layer_library_sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
            self.assertEqual(record["bridge_qr"], record["green_qr"])
            self.assertEqual(record["green_qr"], "reference")
        with patch.dict(os.environ, {"DQCP_V2_GREEN_QR": "invalid"}):
            with self.assertRaisesRegex(ValueError, "GREEN_QR"):
                so5_pqmc._batch_backend("quadrature_strang2", {"use_numba": False})

    def test_resume_only_adds_provenance_to_new_point_records(self):
        plan = {"N": 2, "g": 1., "dt": .04, "slices": 10, "theta": .4,
                "pairs": [[0, 1]], "relatives": [0], "multiplet_fit_window": [.04, .16]}

        def write_checkpoint(chain_ids, path):
            np.savez(path, chain_ids=chain_ids)
            return hashlib.sha256(path.read_bytes()).hexdigest()

        def batch(**kwargs):
            self.assertEqual(kwargs["propagator_kwargs"]["backend"], "numpy")
            return kwargs["chain_ids"]

        with tempfile.TemporaryDirectory() as tmp, patch.object(
                so5_pqmc.parallel, "run_singlet_chains", side_effect=batch), patch.object(
                so5_pqmc, "save_batch_checkpoint", side_effect=write_checkpoint), patch.object(
                so5_pqmc, "analyze_so5_point", return_value={}):
            path = Path(tmp) / "point.json"
            args = dict(n_chains=8, warmup=0, block_length=1, batch_chains=4,
                        output_json=path, propagator_kwargs={"use_numba": False})
            old = so5_pqmc.run_resumable_point(plan, **args)
            first = old["checkpoint_files"][0].copy()
            first.pop("execution_backend")
            old.update(checkpoint_files=[first], completed_chain_ids=first["chain_ids"])
            path.write_text(json.dumps(old), encoding="utf8")
            new = so5_pqmc.run_resumable_point(plan, **args)
            self.assertEqual(new["checkpoint_files"][0], first)
            added = new["checkpoint_files"][1]["execution_backend"]
            self.assertEqual(added["layer_backend"], "numpy")
            self.assertIsNone(added["layer_library_sha256"])
            self.assertEqual(so5_pqmc.load_verified_checkpoints(new)["chain_ids"].tolist(), list(range(8)))

    def test_current_worker_records_actual_layer_and_keeps_npz_schema(self):
        config = {"plan": {"N": 2, "g": 1., "dt": .04}, "propagator_kind": "quadrature_strang2"}
        with tempfile.TemporaryDirectory() as tmp, patch.object(
                current_campaign, "_run_chain", return_value={"chain_ids": np.array([3])}) as run:
            row = current_campaign._save_chain(config, 3, tmp, "numpy")
            self.assertEqual(run.call_args.kwargs["prop"].backend, row["execution_backend"]["layer_backend"])
            self.assertEqual(row["execution_backend"]["layer_backend"], "numpy")
            self.assertEqual(row["chain_ids"], [3])
            with np.load(row["path"]) as data:
                self.assertEqual(data.files, ["chain_ids"])
