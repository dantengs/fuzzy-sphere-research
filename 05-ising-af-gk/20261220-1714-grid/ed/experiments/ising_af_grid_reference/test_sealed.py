"""Synthetic failure injection only. Never import the ED kernel."""
import contextlib
import json
import os
import sys
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import sealed


SECRET = "S" * 44


def stub(done):
    for name in sealed.SECTIONS:
        done(name, {"synthetic": True})
    return dict.fromkeys(sealed.OUTPUTS, {})


class WorkerTests(unittest.TestCase):
    def exercise(self, calculate=stub, destination=None, storage=None,
                 key_error=None, crypto=True):
        modules = {
            "binding": SimpleNamespace(bind=lambda *args: {}),
            "reference": None if calculate is None else SimpleNamespace(
                np=SimpleNamespace(errstate=lambda **kw: contextlib.nullcontext()),
                _calculate=lambda done, cell: calculate(done)),
            "cryptography.fernet": SimpleNamespace(Fernet=lambda key: object())
            if crypto else None,
        }
        with patch.object(sys, "argv", ["stub"]*5), patch.dict(sys.modules, modules), patch.object(
                sealed, "_read_key", return_value=SECRET.encode(),
                side_effect=key_error), patch.object(
                sealed, "_destination", side_effect=destination), patch.object(
                sealed, "_seal", side_effect=storage) as seal, patch.object(
                os, "write") as write:
            self.assertEqual(sealed._worker(91), 1)
        records = []
        for call in write.call_args_list:
            fd, raw = call.args
            self.assertEqual(fd, 91)
            self.assertNotIn(SECRET.encode(), raw)
            records.append(json.loads(raw))
        self.assertTrue(records)
        self.records = records
        self.calls = [call.args[2:] for call in seal.call_args_list]

    def test_early(self):
        for name, kw in (("key_read", dict(key_error=ValueError(SECRET))),
                         ("crypto_import", dict(crypto=False)),
                         ("destination", dict(destination=FileExistsError(SECRET)))):
            self.exercise(**kw)
            self.assertEqual(self.records[0]["stage"], name)
            self.assertFalse(self.calls)

    def test_import(self):
        self.exercise(None)
        name, failure = self.calls[0]
        self.assertEqual(name, "failure")
        self.assertEqual(failure["failed"], "reference_import")
        self.assertIn("spectra", failure["unattempted"])
        self.assertFalse(failure["eligible"])

    def test_late(self):
        def late(done):
            sample = ["saved"]
            for stage in sealed.SECTIONS[:-2]:
                done(stage, sample, SimpleNamespace(maxima={}, failures=["stub"]))
            sample.clear()
            try:
                raise ValueError(SECRET)
            except ValueError as exc:
                raise RuntimeError(SECRET) from exc

        self.exercise(late)
        failure = self.calls[-1][1]
        self.assertEqual(failure["checks"]["failures"], ["stub"])
        self.assertEqual(failure["failed"], "finite_1")
        self.assertEqual(failure["completed"]["finite_0"], ["saved"])
        self.assertIn("finite_1_matrices", failure["completed"])
        self.assertIn("diagnostics", failure["unattempted"])
        self.assertNotIn(SECRET, json.dumps(failure))
        self.assertEqual(len(self.records[0]["chain"]), 2)

    def test_partial(self):
        def interrupted(done):
            done("spectra", {"stub": []}, partial=True)
            raise ArithmeticError(SECRET)

        self.exercise(interrupted)
        payload = self.calls[-1][1]
        self.assertEqual(payload["partial"], {"spectra": {"stub": []}})
        self.assertEqual(payload["completed"], {})
        self.assertEqual(payload["failed"], "spectra")
        self.assertEqual(payload["unattempted"], list(sealed.STAGES[6:]))

    def test_storage(self):
        self.exercise(storage=[None, OSError(SECRET), None])
        failure = self.calls[-1][1]
        self.assertEqual(failure["sealed"], ["spectra"])
        self.assertEqual(failure["failed"], "seal_matrices")
        self.assertIn("diagnostics", failure["completed"])
        self.assertEqual(failure["unattempted"], ["seal_diagnostics"])

    def test_secondary_failure(self):
        self.exercise(storage=[OSError(SECRET), PermissionError(SECRET)])
        self.assertEqual([r["stage"] for r in self.records],
                         ["seal_spectra", "seal_failure"])
        self.assertGreaterEqual(len(self.records[-1]["chain"]), 2)

    def test_reject_merged_pipe(self):
        with patch.object(os, "fstat", return_value=SimpleNamespace(
                st_mode=sealed.stat.S_IFIFO, st_dev=1, st_ino=2)):
            with self.assertRaises(RuntimeError):
                sealed._check_pipe()

    def test_public(self):
        for code, status in ((0, "sealed"), (1, "failed")):
            with patch.object(sealed, "_check_pipe"), patch.object(
                    os, "fstat"), patch.object(os, "dup", side_effect=[90, 91]), patch.object(
                    os, "dup2"), patch.object(os, "write") as write, patch.object(
                    os, "_exit") as exit_process, patch.object(
                    sealed, "_worker", return_value=code) as worker:
                sealed._main()
                worker.assert_called_once_with(91)
                write.assert_called_once_with(90, ('{"process":"' + status + '"}\n').encode())
                exit_process.assert_called_once_with(code)


if __name__ == "__main__":
    unittest.main()
