"""Synthetic data only. Exercise output capture, lock checks and the handoff gate."""
from contextlib import redirect_stderr, redirect_stdout
import io
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import blind

CANARY = "DUMMY_NOT_A_MEASUREMENT_1b9f15cd"
SCRIPT = """
from pathlib import Path
import sys
out = Path(sys.argv[1])
out.mkdir()
print({secret!r})
print({secret!r}, file=sys.stderr)
(out / 'estimates.json').write_text({secret!r})
"""


def reject(func, *args):
    try:
        func(*args)
    except (FileExistsError, ValueError):
        return
    raise AssertionError("allowed a blocked transition")


def test_protocol():
    scratch = blind.ROOT/"scratch"
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=scratch) as tmp:
        root = Path(tmp).resolve()
        store = root/"blind"
        fixture = root/"outside"
        fixture.write_text(CANARY)
        def git(*args):
            if args == ("rev-parse", "HEAD"):
                return b"a"*40
            assert args[:2] == ("cat-file", "blob")
            rel = args[2].split(":", 1)[1]
            if rel == blind.WORK+"blind.py":
                return Path(blind.__file__).read_bytes()
            return (root/rel).read_bytes()

        with patch.multiple(blind, ROOT=root, STORE=store, git=git):
            names = list(blind.JOBS["main"])+["plan.json", "plan.md"]
            for rel in [blind.WORK+x for x in names]+[blind.LIB+x for x in blind.LIBRARIES]:
                path = root/rel
                path.parent.mkdir(exist_ok=True, parents=True)
                path.write_bytes(b"")
            script = root/blind.WORK/"sample.py"
            def prepare(label, extra=""):
                script.write_text(SCRIPT.format(secret=CANARY)+extra)
                folder = store/label
                pin = blind.freeze(folder, "main")
                reject(blind.freeze, folder, "main")
                reject(blind.run, folder, "0"*64)
                return folder, pin

            folder, pin = prepare("success")
            state, receipt = blind.run(folder, pin)
            assert state == blind.verify(folder, receipt) == "SEALED"
            reject(blind.run, folder, pin)
            reject(blind.verify, folder, "0"*64)
            assert not list(folder.glob(".private-*"))
            assert all(CANARY.encode() not in p.read_bytes() for p in folder.iterdir())
            reject(blind.main, ["release", "success", receipt, "--not-locked"])
            blind.main(["release", "success", receipt, "--decisions-locked"])
            assert (folder/"released/worker.log").read_text().count(CANARY) == 2
            assert (folder/"released/data/estimates.json").read_text() == CANARY
            reject(blind.verify, folder, receipt, True)
            sealed = folder/"sealed.bin"
            sealed.write_bytes(sealed.read_bytes()+b"!")
            reject(blind.verify, folder, receipt)

            folder, pin = prepare("exposed")
            blind.main(["exposed", "exposed"])
            reject(blind.run, folder, pin)
            folder, pin = prepare("late")
            _, receipt = blind.run(folder, pin)
            blind.main(["exposed", "late"])
            reject(blind.verify, folder, receipt, True)
            for label, code in [("fail", "raise RuntimeError("+repr(CANARY)+")"),
                                ("outside", "Path("+repr(str(fixture))+").read_bytes()")]:
                folder, pin = prepare(label, code)
                state, receipt = blind.run(folder, pin)
                assert state == blind.verify(folder, receipt) == "FAILED_SEALED"
                reject(blind.verify, folder, receipt, True)
                assert all(CANARY.encode() not in p.read_bytes() for p in folder.iterdir())


if __name__ == "__main__":
    output = io.StringIO()
    with redirect_stdout(output), redirect_stderr(output):
        test_protocol()
    assert CANARY not in output.getvalue()
    print("PASS")
