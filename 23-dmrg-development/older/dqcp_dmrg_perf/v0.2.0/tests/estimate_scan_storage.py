"""Shape-only block2 two-site storage estimate. Open metadata only, no wavefunctions.

PYTHONPATH=. python -B tests/estimate_scan_storage.py CONFIG pair|current SCRATCH INFO_BIN ...
The second estimate_storage entry counts operator floats. It is not process RSS.
Omit INFO_BIN to compare standard block2 sector allocations without a state.
"""
import json
from math import ceil
from pathlib import Path
import shutil
import sys

from fsdmrg import ab
from fsdmrg.run import op_builders


def scenario(d, mpo, source, m, fill):
    """A shape sensitivity check. Keep all old blocks, optionally add one per missing sector."""
    brs = d.bw.brs
    info = brs.MPSInfo(d.n_sites, d.vacuum, d.target, d.ghamil.basis)
    info.set_bond_dimension_fci(d.left_vacuum, d.vacuum)
    maxdim = 0
    for side in ("left", "right"):
        key = side+"_dims"
        dst = brs.VectorStateInfo()
        blocks = zip(getattr(source, key), getattr(info, key+"_fci"))
        for cut, (old, fci) in enumerate(blocks):
            counts = {old.quanta[k]: old.n_states[k] for k in range(old.n)}
            scale = max(1., m/old.n_states_total) if old.n_states_total else 1.
            rows = dict(counts)
            for k in range(fci.n):
                q = fci.quanta[k]
                count = counts.get(q, 0)
                size = min(fci.n_states[k], ceil(count*scale) if count else int(fill))
                if size:
                    # A MultiMPS can exceed the single-root complementary rank.
                    rows[q] = max(count, size)
            rows = sorted(rows.items(), key=lambda item: item[0])
            part = brs.StateInfo()
            part.allocate(len(rows))
            for k, (q, size) in enumerate(rows):
                part.quanta[k] = q
                part.n_states[k] = size
            part.n_states_total = sum(size for _, size in rows)
            # Exclude unused end slots with the full FCI state counts.
            if 0 < cut < d.n_sites:
                maxdim = max(maxdim, part.n_states_total)
            dst.append(part)
        setattr(info, key, dst)
    # Use the production full FCI convention for the fused two-site bases.
    info.left_dims_fci = source.left_dims_fci
    info.right_dims_fci = source.right_dims_fci
    return dict(max_dim=maxdim, operator_bytes=mpo.estimate_storage(info, 2)[1])


def main(config, role, scratch, *paths):
    cfg = json.loads(Path(config).read_text())
    if role not in ("pair", "current"):
        raise ValueError("expected pair or current")
    n = cfg["N"]
    j = 2 if role == "current" else 0
    work = Path(scratch)
    work.mkdir(parents=True, exist_ok=False)
    d = ab.make_driver(n, j, 0, j, scratch=str(work), n_threads=2, stack_mem=2<<30)
    builders = op_builders(n, cfg["g"])
    op = builders["H"]()
    if role == "pair":
        for name, scale in cfg["penalties"].items():
            op = op + builders[name]().scaled(scale)
    mpo = ab.build_mpo(d, op, name=role)
    # Compare the MPOs on a common allocation rule, with no wavefunction or sweeps.
    width = max(x.m*x.n for x in mpo.left_operator_names)
    for m in (1000, 2000, 3000, 4500, 6000):
        info = d.bw.brs.MPSInfo(d.n_sites, d.vacuum, d.target, d.ghamil.basis)
        info.set_bond_dimension_fci(d.left_vacuum, d.vacuum)
        info.set_bond_dimension(m)
        term, peak, disk = mpo.estimate_storage(info, 2)
        print(json.dumps(dict(N=n, role=role, source="block2_fci", mpo_width=width, nominal=m,
              max_dim=max(side[i].n_states_total for side in (info.left_dims, info.right_dims)
                          for i in range(1, d.n_sites)), operator_bytes=peak,
              largest_term_bytes=term, disk_bytes=disk)), flush=True)
        info.deallocate_mutable()
    for path in map(Path, paths):
        tag = path.name.removesuffix("-mps_info.bin")
        for part in path.parent.glob("F.MPS.INFO."+tag+".*"):
            shutil.copyfile(part, work/part.name)
        # Only a released pair tagged KET has shared MultiMPS metadata.
        cls = d.bw.brs.MultiMPSInfo if role == "pair" and tag == "KET" else d.bw.brs.MPSInfo
        info = cls(0)
        info.load_data(str(path))
        targets = list(info.targets) if cls is d.bw.brs.MultiMPSInfo else [info.target]
        if info.n_sites != 2*n or info.tag != tag or targets != [d.target]:
            raise ValueError("MPS metadata and requested sector do not match")
        info.load_mutable()
        term, peak, disk = mpo.estimate_storage(info, 2)
        nominal = cfg["dims"][-1]
        print(json.dumps(dict(N=n, role=role, tag=tag, source=str(path), nominal=nominal,
              scaled=scenario(d, mpo, info, nominal, False),
              plus_sectors=scenario(d, mpo, info, nominal, True),
              left=[x.n_states_total for x in info.left_dims],
              right=[x.n_states_total for x in info.right_dims],
              largest_term_bytes=term, operator_bytes=peak, disk_bytes=disk)), flush=True)
        info.deallocate_mutable()


if __name__ == "__main__":
    main(*sys.argv[1:])
