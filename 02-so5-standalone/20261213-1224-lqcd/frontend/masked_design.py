"""Generate base.json and rules.json for a new frontend.blind pilot.

In V0=1 units one slice is 1/steps_per_unit. With M=points, measure
offsets 1..M on either side of the center, leaving M more slices per
boundary. Each depth adds another M per side. This integer grid convention
does not establish sufficient projection depth or statistical precision.
"""
import argparse
from pathlib import Path
import secrets

from . import archive, config, design, protocol


_RULES = ("window", "pilot_chains", "chains", "warmup", "block_length",
          "z", "min_snr", "max_relative_se")
_FIELDS = set(_RULES) | {"n", "g", "steps_per_unit", "points", "pilot_warmup",
                         "pilot_block_length", "measure_every", "checkpoint_every"}


def generate(request):
    """Accept only native controls. Each invocation starts a fresh stream family."""
    if not isinstance(request, dict) or set(request) != _FIELDS:
        raise ValueError("expected exactly these native fields: " + ", ".join(sorted(_FIELDS)))
    m, steps = request["points"], request["steps_per_unit"]
    if (type(m) is not int or type(steps) is not int or not 1 <= steps < 2**31
            or type(request["pilot_warmup"]) is not int or request["pilot_warmup"] < 1):
        raise ValueError("invalid grid or pilot warmup")
    rules = {k: request[k] for k in _RULES}
    rules.update(padding=m, retain_full_grid=True)
    protocol.check_rules(rules)
    if m < rules["window"]:
        raise ValueError("grid shorter than a candidate window")

    # Pin only the sampler and numerical gates from blind_smoke. In particular
    # target is the acceptance setting. No template file is loaded at runtime.
    base = dict(n=request["n"], g=request["g"], dt=1/steps, slices=4*m,
                warmup=request["pilot_warmup"], block_length=request["pilot_block_length"],
                measure_every=request["measure_every"], checkpoint_every=request["checkpoint_every"],
                root_seed=secrets.randbits(32), task_id="masked-v1-" + secrets.token_hex(16),
                chain_id=0, init_mode="gaussian", trace=0, step=0.3, collective_step=0.25,
                bridge_geometry="orbital_rotating", bridge_weight=0.25, bridge_theta0=0.9,
                target=0.45, max_condition=1e10, max_residual=1e-11, dd_threshold=400)
    # Check the largest possible production grid before allocating M pairs.
    config.validate(dict(base, slices=16*m, dt=base["dt"]/2, pairs=[[0, 16*m]], relatives=[0],
                         warmup=rules["warmup"], block_length=rules["block_length"]))
    base["relatives"] = list(range(0, base["n"], 2))
    base["pairs"] = [[2*m-i, 2*m+i] for i in range(1, m+1)]
    design.pilot_configs(base, rules)
    return base, rules


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    request = protocol.load(args.request)
    base, rules = generate(request)

    def write(work):
        archive.write_json(work/"request.json", request)
        archive.write_json(work/"base.json", base)
        archive.write_json(work/"rules.json", rules)

    protocol.publish(args.out, write)


if __name__ == "__main__":
    main()
