"""Check failed runtime provenance without changing the frozen RS2 archiver."""
from pathlib import Path
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import archive_failure as audit


def verify():
    marker = '            log=z.read("worker.log")'
    checks = """            assert sorted(z.namelist())==["runtime.json","worker.log"]
            assert rt["freeze"]==pins[k] and rt["task"]==sha(engine.task_bytes(k,job))
            assert rt["threads"]==1 and rt["node"].split(".")[0]==rec["node"].split(".")[0]
            assert rt["metrics"] is None
"""
    assert audit.CHECK.count(marker)==1
    assert (audit.WORK/"attempt.tar").is_file()
    assert (audit.HERE/"failures/rs2.json").is_file()
    audit.CHECK = audit.CHECK.replace(marker, checks+marker)
    audit.check()


if __name__=="__main__":
    try:
        verify()
    except Exception as exc:
        print("BLOCKED", type(exc).__name__)
        sys.exit(1)
