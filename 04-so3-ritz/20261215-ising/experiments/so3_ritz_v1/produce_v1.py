"""Production worker. Its only external input is a list of orbital counts and mode."""
import json
from pathlib import Path

from so3_ritz.cli import document, encode


def run(label, out):
    case = json.loads(Path(__file__).with_name("cases.json").read_bytes())
    if set(case) != {"sizes","scalar_only"} or any(out.iterdir()):
        raise ValueError("job layout")
    raw = encode(document(case["sizes"], scalar_only=case["scalar_only"]))
    with (out/"result.json").open("xb") as stream:
        stream.write(raw)
