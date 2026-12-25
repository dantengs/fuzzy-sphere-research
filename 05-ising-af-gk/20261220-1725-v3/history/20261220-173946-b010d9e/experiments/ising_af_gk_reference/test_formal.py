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

    def test_private_child(self):
        with patch.object(formal, "command", return_value=["synthetic"]), patch.object(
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
