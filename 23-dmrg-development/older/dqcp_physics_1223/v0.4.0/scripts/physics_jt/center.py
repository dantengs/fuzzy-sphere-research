"""Reproduce a J Fock recoupling issue and isolate it from same-center measurements."""
import hashlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from fsdmrg import ab, ed, model, paired, verify_reduced as qr
from fsdmrg.run import op_builders
from project import stage
from report import check, write


def run(d, root, role, sector):
    states = ed.sector_states(6, (12, sector[2], sector[0], sector[1]))
    source = hashlib.sha256((root/"inputs.sha256").read_bytes()).hexdigest()
    kept, data = [], []
    for gen in (1, 3):
        for seed in (0, 1):
            path = root/f"matched-{seed}-{role}-base"
            data.append(stage(d, path, states, source, len(data), gen, kept))
    check(len(set(s.center for s in kept)) == 1 and all(s.dot == 1 for s in kept),
          "different centers")
    g = data[0][2]["config"]["g"]
    check(all(item[2]["config"]["g"] == g and item[2]["sector"] == list(sector)
              for item in data), "wrong target")
    x, y = [np.column_stack([item[i] for item in data]) for i in (0,4)]
    output = [dict(run=item[2]["run"], M=item[1]["M"], center=int(s.center), **item[3])
              for s,item in zip(kept,data)]
    builders = op_builders(6,g)
    for label, make in (("G", None), ("H", builders["H"]), ("P", lambda: model.pair_interaction(6))):
        op = make() if make else None
        mpo = ab.build_mpo(d, op, name=label) if make else d.get_identity_mpo()
        direct = paired.matrix(d, kept, mpo)
        def fock(v):
            return v.T @ (ed.apply_columns(op, states, v) if make else v)
        new, old = fock(x), fock(y)
        err = np.max(abs(direct-new))
        print("MATRIX", label, err, np.max(abs(direct-old)))
        check(err < 1e-8, "uncut/direct measurement mismatch")
        # The diagnostic needs at least one true positive old truncation.
        if role == "J" and label == "H":
            check(min(abs(old[i,i] - direct[i,i]) for i in (0, 1)) > 1e-5,
                  "old capped recoupling was not exercised")
        if role == "T":
            check(np.max(abs(direct-old)) < 1e-8, "unexpected singlet change")
        for i, row in enumerate(output):
            row[label+"_old_diag"] = float(old[i,i]-direct[i,i])
            row[label+"_new_diag"] = float(new[i,i]-direct[i,i])
            row[label+"_old_max"] = float(np.max(abs(old[i,:]-direct[i,:])))
            row[label+"_new_max"] = float(np.max(abs(new[i,:]-direct[i,:])))
        if label == "H":
            reference = np.diag(direct).copy()
        del mpo
    target = (12, *sector)
    parts = [qr._state(d, s, f"Q{i}", target) for i,s in enumerate(kept)]
    h = qr._raw_mpo(d, "HQ", builders["H"])
    u, v = qr._columns(parts, target, h, skip_wide=True)
    for i, row in enumerate(output):
        row["qr_norm"] = float(np.linalg.norm(u[:,i]))
        row["qr_shift"] = float(u[:,i] @ v[:,i]/row["qr_norm"]**2-reference[i])
        row["saved_shift"] = float(data[i][1]["energies"][0]-reference[i])
        check(max(abs(row["qr_norm"]-1), abs(row["qr_shift"]), abs(row["saved_shift"])) < 1e-8,
              "QR, checkpoint and direct H disagree")
    write(Path("center-"+role+".csv"), output)
    print("CENTER_PASS", role)


if __name__ == "__main__":
    role = sys.argv[2]
    sector = {"T": (0,0,4), "J": (2,0,2)}[role]
    with TemporaryDirectory(prefix="center-audit-") as temp:
        driver = ab.make_driver(6,*sector,scratch=temp,n_threads=2,stack_mem=1<<30,n_mkl_threads=1)
        run(driver, Path(sys.argv[1]), role, sector)
