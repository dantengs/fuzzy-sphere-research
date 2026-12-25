"""Generate a new, reproducible multi-point pilot plan; never submit jobs.

Example: python generate_pilot.py --output /path/to/new-pilot --study-id run01
The parent directory of --output must already exist.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "dqcp_standalone"))
from frontend.config import validate  # noqa: E402
from frontend.rng import initial_state  # noqa: E402

NS = (8, 12, 16, 20, 24)
GS = ("0p5", "0p7", "0p9", "1p0", "1p1", "1p2", "1p5", "3p0")
# The fourth point is a fixed-Theta time-step comparison, not a fourth depth.
GRIDS = (("theta13p76", 344, 1), ("theta18p40", 460, 1),
         ("theta23p04", 576, 1), ("theta18p40_halfdt", 460, 2))


def encode(obj):
    return (json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf8")


def generate(output, study_id, chains, root_seed):
    if not re.fullmatch(r"[A-Za-z0-9_-]+", study_id):
        raise ValueError("study-id must contain only letters, digits, _ or -")
    if chains < 3 or root_seed < 0:
        raise ValueError("at least 3 chains and a nonnegative root seed are required")
    output = Path(output).resolve()
    if output.exists() or not output.parent.is_dir():
        raise ValueError("output must be a new directory with an existing parent")
    source = ROOT / "dqcp_standalone"
    if output == HERE or HERE in output.parents or output == source or source in output.parents:
        raise ValueError("choose a new output outside the generator and core source directories")

    configs, points, states = {}, [], set()
    for n in NS:
        template = json.loads((HERE / "timing_configs" / f"timing_N{n}_g1p0.json").read_text(encoding="utf8"))
        if template["n"] != n or template["slices"] != 460 or template["dt"] != 0.04:
            raise ValueError("timing template changed unexpectedly")
        for g in GS:
            for grid, length, factor in GRIDS:
                for init in ("gaussian", "zeros"):
                    name = f"pilot_N{n}_g{g}_{grid}_{init}"
                    shift = (length - 460) // 2
                    pairs = [[(a + shift) * factor, (b + shift) * factor]
                             for a, b in template["pairs"]]
                    cfg = dict(template, g=float(g.replace("p", ".")),
                               slices=length * factor, dt=0.04 / factor, pairs=pairs,
                               root_seed=root_seed, task_id=f"{study_id}_{name}", chain_id=0,
                               init_mode=init, warmup=1600, block_length=120,
                               measure_every=2, checkpoint_every=240, trace=1)
                    validate(cfg)
                    if (len(pairs) != 144 or len({tuple(p) for p in pairs}) != 144 or
                            sorted({b-a for a,b in pairs}) != list(range(0, 36 * factor, factor)) or
                            min(min(a, cfg["slices"]-b) for a,b in pairs) <= 0):
                        raise ValueError("unexpected time separation or boundary buffer")
                    for i in range(chains):
                        state = initial_state(root_seed, cfg["task_id"], i).tobytes()
                        if state in states:
                            raise ValueError("duplicate initial random state")
                        states.add(state)
                    configs[name + ".json"] = cfg
                    points.append(dict(config=name + ".json", chains=list(range(chains))))

    if len(configs) != 320 or len(states) != 320 * chains:
        raise AssertionError("unexpected campaign size")
    plan = dict(points=points)
    payloads = {"configs/" + name: encode(cfg) for name, cfg in configs.items()}
    payloads["plan.json"] = encode(plan)
    hashes = {name: hashlib.sha256(data).hexdigest() for name, data in sorted(payloads.items())}
    manifest = dict(schema="dqcp-pilot-proposal/1", study_id=study_id, root_seed=root_seed,
                    parameter_points=40, configurations=len(configs), chains_per_configuration=chains,
                    total_logical_chains=len(states), source_templates="timing_configs/timing_N*_g1p0.json",
                    files_sha256=hashes,
                    warning="Exploratory pilot only; equilibration, projection and time-step convergence are not established. Resource limits require timing measurements.")
    output.mkdir()
    (output / "configs").mkdir()
    for name, data in payloads.items():
        (output / name).write_bytes(data)
    (output / "manifest.json").write_bytes(encode(manifest))
    print(json.dumps({k: manifest[k] for k in ("study_id", "parameter_points", "configurations",
                                               "chains_per_configuration", "total_logical_chains")}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--study-id", required=True, help="unique label for independent random streams")
    parser.add_argument("--chains", type=int, default=16)
    parser.add_argument("--root-seed", type=int, default=2026121202)
    args = parser.parse_args()
    generate(args.output, args.study_id, args.chains, args.root_seed)


if __name__ == "__main__":
    main()
