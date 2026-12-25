"""After a committed two-endpoint seal, register the one public holdout coordinate."""
import json
import subprocess

from deploy import CASES, confirm_gate
from predict import DMRG, HERE, PROPOSAL, ROOT, digest, frozen, need, read


def register():
    p = frozen()
    obj = "HEAD:"+PROPOSAL.relative_to(ROOT).as_posix()
    need(subprocess.check_output(["git", "-C", str(ROOT), "show", obj]) == PROPOSAL.read_bytes(),
         "prediction must be committed before looking up the holdout")
    sched = DMRG/"confirm/schedule.json"
    g = read(sched)["g"]
    need(read(sched)["N"] == 10 and abs(g-p["curves"]["final"]["cold"]["root"]) < 2.e-13,
         "not the public common confirmation coordinate")
    case = dict(N=10, g=g, reference="calibration_n10/dmrg/confirm/stress.json",
                proposal_sha256=digest(PROPOSAL), schedule_sha256=digest(sched))
    confirm_gate("confirm", case)
    path = HERE/"cases.json"
    if "confirm" not in CASES:
        need(set(CASES) == {"n6", "lo"}, "unexpected cases")
        path.write_bytes((json.dumps(dict(CASES, confirm=case), indent=1)+"\n").encode())
    need(read(path)["confirm"] == case, "changed confirmation input")
    print(case)


if __name__ == "__main__":
    register()
