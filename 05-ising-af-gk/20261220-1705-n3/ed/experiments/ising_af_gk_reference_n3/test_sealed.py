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
                 key_error=None, crypto=True, sync_error=None):
        self.directory = sealed.Path("private") / "attempt"
        modules = {
            "reference": None if calculate is None else SimpleNamespace(
                np=SimpleNamespace(errstate=lambda **kw: contextlib.nullcontext()),
                _calculate=calculate),
            "cryptography.fernet": SimpleNamespace(Fernet=lambda key: object())
            if crypto else None,
        }
        with patch.dict(sys.modules, modules), patch.object(
                sealed, "_read_key", return_value=SECRET.encode(),
                side_effect=key_error), patch.object(
                sealed, "_destination", return_value=self.directory,
                side_effect=destination), patch.object(
                sealed, "_sync_directory", side_effect=sync_error) as self.sync, patch.object(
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

    def test_stage_prefixes(self):
        for index, stage in enumerate(sealed.SECTIONS):
            with self.subTest(stage=stage):
                def stop(done):
                    for previous in sealed.SECTIONS[:index]:
                        done(previous, {"tag": previous})
                    raise RuntimeError(SECRET)

                self.exercise(stop)
                failure = self.calls[-1][1]
                self.assertFalse(failure["eligible"])
                self.assertEqual(failure["failed"], stage)
                self.assertEqual(tuple(failure["completed"]), sealed.SECTIONS[:index])
                self.assertEqual(failure["partial"], {})
                self.assertEqual(failure["unattempted"],
                                 list(sealed.STAGES[sealed.STAGES.index(stage)+1:]))

    def test_partial_provenance(self):
        for stage, fragment in (
                ("spectra", {"blocks": {"L0+/M0": []}, "multiplicities": {"L0+": 0}}),
                ("projected", {"L0+": []}),
                ("finite_0", {"metric": {"L0+": []}, "roots": {}}),
                ("finite_1", {"metric": {"L0+": []}, "roots": {"L0+": []}})):
            with self.subTest(stage=stage):
                def stop(done):
                    for prior in sealed.SECTIONS[:sealed.SECTIONS.index(stage)]:
                        if prior.endswith("_matrices"):
                            done(prior, {"beta": (0.02, 0.04)[int(prior[7])],
                                         "G": [], "K": []})
                        else:
                            done(prior, {})
                    done(stage, fragment, partial=True)
                    # Failed serialization must not overwrite the prior snapshot.
                    done(stage, {"broken": float("nan")}, partial=True)

                self.exercise(stop)
                failure = self.calls[-1][1]
                self.assertEqual(failure["failed"], stage)
                self.assertEqual(failure["partial"], {stage: fragment})
                self.assertNotIn(stage, failure["completed"])
                if stage.startswith("finite_"):
                    matrix = failure["completed"][stage + "_matrices"]
                    self.assertEqual(matrix["beta"], 0.02 if stage == "finite_0" else 0.04)

    def test_partial_promoted(self):
        def stop(done):
            done("spectra", {"blocks": {}}, partial=True)
            done("spectra", {"finished": True})
            raise OSError(SECRET)

        self.exercise(stop)
        failure = self.calls[-1][1]
        self.assertEqual(failure["partial"], {})
        self.assertEqual(failure["completed"], {"spectra": {"finished": True}})

    def test_parent_sync_failure(self):
        self.exercise(sync_error=OSError(SECRET))
        self.sync.assert_called_once_with(self.directory.parent)
        self.assertEqual(self.calls[0][0], "failure")
        failure = self.calls[0][1]
        self.assertEqual(failure["failed"], "destination")
        self.assertEqual(failure["sealed"], [])
        self.assertFalse(failure["eligible"])

    def test_directory_fd_closed_on_error(self):
        with patch.object(os, "O_DIRECTORY", 65536, create=True), patch.object(
                os, "open", return_value=71) as opened, patch.object(
                os, "fsync", side_effect=OSError(SECRET)) as sync, patch.object(
                os, "close") as close:
            with self.assertRaises(OSError):
                sealed._sync_directory("stub")
            opened.assert_called_once_with("stub", os.O_RDONLY | os.O_DIRECTORY)
            sync.assert_called_once_with(71)
            close.assert_called_once_with(71)

    def test_seal_sync_order(self):
        for name in (*sealed.OUTPUTS, "failure"):
            with self.subTest(name=name):
                events = []
                directory = sealed.Path("stub")
                cipher = SimpleNamespace(encrypt=lambda raw: b"stub")
                with patch.object(sealed.Path, "open", autospec=True) as opened, patch.object(
                        os, "fsync", side_effect=lambda fd: events.append(("file", fd))), patch.object(
                        sealed, "_sync_directory", side_effect=lambda p: events.append(("dir", p))):
                    context = opened.return_value
                    out = context.__enter__.return_value
                    out.write.return_value = 4
                    out.flush.side_effect = lambda: events.append("flush")
                    out.fileno.return_value = 13
                    context.__exit__.side_effect = lambda *args: events.append("close")
                    sealed._seal(directory, cipher, name, {})
                    opened.assert_called_once_with(directory / (name + ".box"), "xb")
                self.assertEqual(events, ["flush", ("file", 13), "close", ("dir", directory)])

    def test_directory_sync_stops_seal(self):
        real_seal = sealed._seal
        def storage(directory, cipher, name, data):
            if name != "failure":
                real_seal(directory, SimpleNamespace(encrypt=lambda raw: b"x"), name, data)

        with patch.object(sealed.Path, "open") as opened, patch.object(os, "fsync"):
            opened.return_value.__enter__.return_value.write.return_value = 1
            self.exercise(storage=storage, sync_error=[None, None, OSError(SECRET)])
        failure = self.calls[-1][1]
        self.assertEqual(failure["failed"], "seal_matrices")
        self.assertEqual(failure["sealed"], ["spectra"])
        self.assertFalse(failure["eligible"])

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
