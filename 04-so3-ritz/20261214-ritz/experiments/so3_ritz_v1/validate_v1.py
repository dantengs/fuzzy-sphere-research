"""Independent reference runs. No solver package or solver outputs in this worker."""
import json
from pathlib import Path


def run(label, out):
    case = json.loads(Path(__file__).with_name("cases.json").read_bytes())
    if set(case) != {"sizes","method"} or any(out.iterdir()):
        raise ValueError("job layout")
    method = case["method"]
    if method == "analytic":
        from scalar import scalar, s_report
    elif method == "frontier":
        from frontier import frontier
    elif method == "shell":
        from shell import shell_moments
    else:
        raise ValueError("unknown reference")
    records = []
    for n in case["sizes"]:
        if method == "analytic":
            check = s_report(n)
            if check["S2_squared"] is not None:
                check["S2_squared"] = str(check["S2_squared"])
            means = {k:list(map(str, v)) for k,v in scalar(n).items()}
            row = dict(n=n, moments=means, scalar=check)
        else:
            means = (frontier if method == "frontier" else shell_moments)(n)
            row = dict(n=n, moments={k:list(map(str, v)) for k,v in means.items()})
        records.append(row)
    doc = dict(schema="so3-ritz-validation/1", method=method, points=records)
    with (out/"result.json").open("xb") as stream:
        stream.write((json.dumps(doc, allow_nan=False, sort_keys=True)+"\n").encode("ascii"))
