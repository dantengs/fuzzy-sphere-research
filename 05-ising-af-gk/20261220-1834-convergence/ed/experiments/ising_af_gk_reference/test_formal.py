"""Synthetic protocol only. Never start Julia or import any solver."""
from io import BytesIO
import json
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import formal
import sealed
from test_sector_contract import sample


def records():
    model = sample()
    checks = dict(residuals=dict.fromkeys(formal.RESIDUALS, 0), failures=[])
    identity = dict(dimension=model["dimension"], multiplicities=model["counts"])
    rows = [[0]*4 for _ in range(4)]
    data = dict(spectra=dict(spectra=model["spectra"], **identity), unsplit=checks,
                H0=rows, projected=model["projected"], diagnostics=dict(**identity, **checks))
    for i, entry in enumerate(model["finite"]):
        key = f"finite_{i}"
        entry.update(G=rows, K=rows)
        data[key + "_matrices"] = {k: entry[k] for k in ("beta", "G", "K")}
        data[key] = entry
    return [json.dumps(dict(stage=k, data=data[k], **checks)).encode()+b"\n"
            for k in sealed.SECTIONS]


class ProtocolTests(unittest.TestCase):
    def receive(self, frames, code=0, ready=formal.READY):
        self.saved = []
        proc = SimpleNamespace(stdout=BytesIO(ready+b"".join(frames)), wait=lambda: code)
        return formal.receive(proc, lambda stage, *args: self.saved.append(stage), sealed.SECTIONS)

    def history(self, changes):
        frames = records()
        for i, (value, labels) in changes.items():
            obj = json.loads(frames[i])
            obj["residuals"]["projection"] = value
            obj["failures"] = labels
            if obj["stage"] in ("unsplit", "diagnostics"):
                obj["data"].update(residuals=obj["residuals"], failures=labels)
            frames[i] = json.dumps(obj).encode() + b"\n"
        return frames

    def test_no_erasure(self):
        frames = self.history({0: (1, ["early"])})
        with self.assertRaisesRegex(ValueError, "failure history"):
            self.receive(frames)
        self.assertEqual(self.saved, ["reference_import", "spectra"])

    def test_decrease_even_below_threshold(self):
        for start, end, labels in ((1e-10, 0, []), (2, 1, ["projection/early"])):
            frames = self.history({0: (start, labels), 1: (end, labels)})
            with self.assertRaisesRegex(ValueError, "residual regression"):
                self.receive(frames)
            self.assertEqual(self.saved[-1], "spectra")

    def test_failure_prefix_is_ordered_and_preserves_duplicates(self):
        old = ["first", "second", "second"]
        for replacement in (old[:2], old[::-1], ["first", "second", "new"]):
            frames = self.history({0: (0, old), 1: (0, replacement)})
            with self.assertRaisesRegex(ValueError, "failure history"):
                self.receive(frames)
            self.assertEqual(self.saved[-1], "spectra")

    def test_threshold_consistency(self):
        for value, labels in ((1, []), (1e-10, ["projection/not_exceeded"]),
                              (1, ["spectral/wrong"]), (1, [""])):
            with self.assertRaisesRegex(ValueError, "threshold"):
                self.receive(self.history({0: (value, labels)}))
            self.assertEqual(self.saved, ["reference_import"])
        with self.assertRaisesRegex(ValueError, "threshold"):
            self.receive(self.history({0: (1, ["projection/a"]), 1: (2, ["projection/a"])}))
        self.assertEqual(self.saved[-1], "spectra")

    def test_cumulative(self):
        clean = self.history({i: (1e-10, []) for i in range(9)})
        self.assertEqual(self.receive(clean)["diagnostics"]["failures"], [])
        entries = {i: (1, ["projection/early"]) for i in range(4)}
        labels = ["projection/early", "projection/later", "extra"]
        entries.update({i: (2, labels) for i in range(4, 9)})
        result = self.receive(self.history(entries))
        self.assertEqual(result["diagnostics"]["failures"], labels)
        self.assertEqual(result["diagnostics"]["residuals"]["projection"], 2)

    def test_integer_tokens_at_both_boundaries(self):
        for i in (0, 8):
            for key, value in (("dimension", 6.0), ("dimension", True), ("L0-", True),
                               ("L1+", False), ("L1+", 0.0), ("L1-", 3.0), ("L1-", -1)):
                with self.subTest(index=i, key=key, value=value):
                    frames = records()
                    obj = json.loads(frames[i])
                    data = obj["data"]
                    (data if key == "dimension" else data["multiplicities"])[key] = value
                    frames[i] = json.dumps(obj).encode() + b"\n"
                    with self.assertRaisesRegex(ValueError, "integer counts"):
                        self.receive(frames)
                    self.assertEqual(self.saved, ["reference_import", *sealed.SECTIONS[:i]])

    def test_conflicting_raw_private_only(self):
        from base64 import b64decode
        from hashlib import sha256
        frames = self.history({0: (1, ["early"])})
        for index, bad in ((1, frames[1]), (1, b"\xff"*5000 + b"\n"),
                           (1, b'{"stage":false,"stage":null}\n'), (9, b"trailing\n")):
            prefix = frames[:1] if index == 1 else records()
            proc = SimpleNamespace(stdout=BytesIO(formal.READY+b"".join(prefix)+bad))
            saved = []
            def save(stage, data=None, checks=None):
                saved.append((stage, checks))
            with patch.object(formal.os, "write", side_effect=lambda fd, raw: len(raw)) as write:
                with self.assertRaises((RuntimeError, ValueError)):
                    formal.receive(proc, save, sealed.SECTIONS, private=91)
            self.assertEqual(len(saved), index+1)
            if index == 1:
                self.assertEqual(saved[-1][1].failures, ["early"])
                self.assertEqual(saved[-1][1].maxima["projection"], 1)
            recovered = b""
            for call in write.call_args_list:
                fd, raw = call.args
                self.assertEqual(fd, 91)
                record = json.loads(raw)
                self.assertEqual(record["offset"], len(recovered))
                self.assertEqual(record["rejected_sha256"], sha256(bad).hexdigest())
                recovered += b64decode(record["base64"])
            self.assertEqual(recovered, bad)

    def test_complete(self):
        payload = self.receive(records())
        self.assertEqual(self.saved, ["reference_import", *sealed.SECTIONS])
        self.assertEqual(set(payload), set(sealed.OUTPUTS))
        self.assertEqual(payload["diagnostics"]["failures"], [])

    def test_interruption_at_every_frame(self):
        for i in range(len(sealed.SECTIONS)):
            with self.assertRaises(RuntimeError):
                self.receive(records()[:i])
            self.assertEqual(self.saved, ["reference_import", *sealed.SECTIONS[:i]])

    def test_reject_malformed(self):
        frames = records()
        for bad in (frames[1], frames[0][:-1], b'{"stage":0,"stage":1}\n',
                    frames[0].replace(b"[0, 0]", b"[NaN, 0]", 1)):
            with self.assertRaises((RuntimeError, ValueError)):
                self.receive([bad])
            self.assertEqual(self.saved, ["reference_import"])

    def test_unknown_sector_preserved(self):
        frames = records()
        frames[0] = frames[0].replace(b"L0+", b"unexpected", 1)
        payload = self.receive(frames)
        self.assertIn("unexpected", payload["spectra"])
        self.assertIn("spectra/labels", payload["diagnostics"]["failures"])

    def test_wrong_time_or_matrix(self):
        for index in (4, 5, 6, 7):
            frames = records()
            obj = json.loads(frames[index])
            obj["data"]["beta"] = 1
            frames[index] = json.dumps(obj).encode()+b"\n"
            with self.assertRaises(ValueError):
                self.receive(frames)
            self.assertEqual(len(self.saved), index+1)

    def test_abnormal(self):
        with self.assertRaises(RuntimeError):
            self.receive(records(), ready=b"wrong\n")
        self.assertEqual(self.saved, [])
        for frames, code in ((records(), 1), (records()+[b"x"], 0)):
            with self.assertRaises(RuntimeError):
                self.receive(frames, code)
            self.assertEqual(self.saved[-1], "diagnostics")

    def test_worker_seals_last_valid_prefix_on_conflict(self):
        import sys
        frames = self.history({0: (1, ["early"])})
        proc = SimpleNamespace(stdout=BytesIO(formal.READY + b"".join(frames)))

        def transport(fd, done, sections):
            return formal.receive(proc, done, sections, private=fd)

        fake = {"cryptography.fernet": SimpleNamespace(Fernet=lambda key: object())}
        with patch.dict(sys.modules, fake), patch.object(
                sealed, "_read_key", return_value=b"stub"), patch.object(
                sealed, "_destination", return_value=formal.ROOT), patch.object(
                sealed, "_sync_directory"), patch.object(
                sealed, "_seal") as seal, patch.object(
                formal, "calculate", side_effect=transport), patch.object(
                formal.os, "write", side_effect=lambda fd, raw: len(raw)) as write:
            self.assertEqual(sealed._worker(91), 1)
        seal.assert_called_once()
        name, failure = seal.call_args.args[2:]
        self.assertEqual(name, "failure")
        self.assertFalse(failure["eligible"])
        self.assertEqual(failure["failed"], "unsplit")
        self.assertEqual(failure["completed"], {"spectra": json.loads(frames[0])["data"]})
        self.assertEqual(failure["checks"]["failures"], ["early"])
        self.assertEqual(failure["checks"]["residuals"]["projection"], 1)
        self.assertEqual(failure["sealed"], [])
        self.assertTrue(all(call.args[0] == 91 for call in write.call_args_list))

    def test_private_child(self):
        with patch.object(formal.os, "write", side_effect=OSError()), patch.object(
                formal, "command", return_value=["synthetic"]), patch.object(
                formal.subprocess, "Popen") as start:
            proc = start.return_value.__enter__.return_value
            proc.stdout = BytesIO(formal.READY + b"invalid\n")
            proc.poll.return_value = None
            with self.assertRaises(ValueError):
                formal.calculate(91, lambda *args: None, sealed.SECTIONS)
            start.assert_called_once_with(["synthetic"], stdin=formal.subprocess.DEVNULL,
                                          stdout=formal.subprocess.PIPE, stderr=91,
                                          close_fds=True)
            proc.kill.assert_called_once_with()

    def test_contract_and_stage_pin(self):
        from hashlib import sha256
        data = (formal.ROOT / "CONTRACT.md").read_bytes()
        self.assertEqual(sha256(data).hexdigest(), formal.CONTRACT)
        stages = data.decode().split("Stage order is")[1].split("The spectra stage")[0]
        self.assertEqual(tuple(stages.split()), sealed.STAGES)

    def test_no_fallback(self):
        with patch.dict(formal.os.environ, {}, clear=True), patch.object(
                formal.subprocess, "Popen") as start:
            with self.assertRaises(KeyError):
                formal.calculate(99, None, sealed.SECTIONS)
            start.assert_not_called()


if __name__ == "__main__":
    unittest.main()
