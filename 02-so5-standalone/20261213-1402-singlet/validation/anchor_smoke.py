"""Run docs/crossfit_smoke.md once on Linux: python -B -m validation.anchor_smoke NEW_DIR."""
import argparse
import os
from pathlib import Path
import traceback

if __name__ == "__main__":
    # Set thread counts before loading NumPy/SciPy as well as in the solver.
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")

import numpy as np

from frontend import anchor_measure, archive, config, protocol, remeasure


def _configs():
    tiny = protocol.load(protocol.SOURCE/"configs/tiny.json")
    if archive.identity(tiny) != "30d4f43651c83f79e1684e4eb43ce32718f8f6832e1e351fd18feb04013b2d80":
        raise ValueError("tiny configuration differs from the registered v4 template")
    tiny.update(slices=12, pairs=[[5, 7], [4, 8], [3, 9], [2, 10]],
                task_id="cf1-anchor-smoke-20261212")
    return [config.validate(dict(tiny, chain_id=i)) for i in range(6)]


def _compare(direct, shifted, pins, cfg):
    # Check both complete payloads before comparing unweighted individual
    # measurements. Shifted matrices store the original pairs first.
    reports = []
    for folder, pin, shift in zip((direct, shifted), pins, (0, 1)):
        spec, row = remeasure._read(folder)
        anchor_measure._check_report(folder, pin)
        if pin != row["sha256"] or spec["shift"] != shift:
            raise ValueError("changed probe package")
        reports.append(protocol.load(folder/"report.json"))
    a, b = reports
    if (a["chain"] != b["chain"] or a["chain"]["chain_id"] != cfg["chain_id"]
            or a["spec"]["pairs"] != cfg["pairs"]
            or b["spec"]["pairs"] != remeasure._geometry(cfg, 1)):
        raise ValueError("mismatched chains or anchors")
    errors = {}
    with (np.load(direct/"matrices.npz", allow_pickle=False) as x,
          np.load(shifted/"matrices.npz", allow_pickle=False) as y):
        for key in ("weight", "field_sha256"):
            if not np.array_equal(x[key], y[key]):
                raise ValueError("changed " + key)
        for key in remeasure.CHANNELS:
            remeasure._compare(errors, key, y[key][:, :len(cfg["pairs"])], x[key])
    return dict(chain=a["chain"], direct_sha256=pins[0], shifted_sha256=pins[1],
                center_errors=errors, direct_errors=a["errors"], shifted_errors=b["errors"],
                direct_s=a["elapsed_s"], shifted_s=b["elapsed_s"])


def run(out):
    from frontend.run import launch

    out = Path(out).resolve()
    if protocol.SOURCE in out.parents:
        raise ValueError("choose a new directory outside the source tree")
    out.mkdir(parents=True, exist_ok=False)
    rows, probes, stage = [], [], "prepare"
    try:
        binary = os.environ["DQCP_TEST_EXE"]
        tools = dict(fields=binary+"_fields", spot=binary+"_spot", blas=os.environ["DQCP_TEST_BLAS"])
        pins = {k: archive.digest(p) for k, p in dict(tools, solver=binary).items()}
        configs = _configs()
        plan = dict(schema="cf1-anchor-smoke/1", configs=configs, shift=1, promote=False,
                    tools=pins, runtime=protocol.runtime(), script_sha256=archive.digest(__file__),
                    design_sha256=archive.digest(protocol.SOURCE/"docs/crossfit_smoke.md"))
        archive.write_json(out/"plan.json", plan)
        for cfg in configs:
            i = cfg["chain_id"]
            source, direct, shifted = (out/k/str(i) for k in ("chains", "direct", "shifted"))
            stage = f"chain-{i}/launch"
            launch(cfg, source, binary, tools["blas"])
            stage = f"chain-{i}/direct"
            original = remeasure.remeasure(source, direct)
            stage = f"chain-{i}/shifted"
            replay = remeasure.remeasure(source, shifted, shift=1, **tools)
            stage = f"chain-{i}/compare"
            row = _compare(direct, shifted, (original, replay), cfg)
            log = protocol.load(source/"logs"/(row["chain"]["attempt"]+".json"))
            if (log["status"] != "COMPLETE" or log["exit_code"] != 0
                    or log["binary_sha256"] != pins["solver"] or log["blas_sha256"] != pins["blas"]):
                raise ValueError("failed or mismatched native launch")
            rows.append(dict(row, wall_s=log["wall_s"]))
            probes.append(shifted)
        stage = "anchor_measure"
        result = anchor_measure.analyze(probes)
        spec = result["spec"]
        if (spec["runtime"] != plan["runtime"] or spec["solver"] != pins["solver"]
                or spec["tools"] != {k: pins[k] for k in tools}):
            raise ValueError("changed runtime or replay tools")
        archive.write_json(out/"anchors.json", result)
        summary = dict(status="IMPLEMENTATION_SMOKE_ONLY", checks=rows,
                       plan_sha256=archive.digest(out/"plan.json"),
                       anchors_sha256=archive.digest(out/"anchors.json"))
        archive.write_json(out/"summary.json", summary)
        pin = archive.digest(out/"summary.json")
        archive.atomic(out/"COMPLETE", pin.encode())
        return pin
    except BaseException:
        # No publication or automatic retry of a partial set. Keep all logs,
        # completed packages and the precise point of failure in this attempt.
        archive.write_json(out/"FAILED.json", dict(stage=stage, checks=rows,
                                                  traceback=traceback.format_exc()))
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    print(run(parser.parse_args().out))
