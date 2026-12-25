"""Bind the archived warm worker to one explicitly registered T transfer."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
WARM = HERE.parent/"spin5_t_warm"
NODE = "example-node-384-4"


if __name__ == "__main__":
    sys.path.insert(0, str(WARM))
    import design
    rev = design.read("revision.json")
    case = design.read(HERE/"cases.json")[rev["case"]]
    n, method, phase = sys.argv[1:]
    design.need(int(n) == rev["N"] == case["N"] and rev["g"] == case["g"]
                and rev["node"] == NODE and rev["cores"] == 16 and rev["mem_gib"] <= 48,
                "unregistered T transfer")
    design.G = {int(n): case["g"]}
    design.NODE = NODE
    import worker
    design.need(worker.G == design.G and worker.NODE == NODE, "worker configuration")
    worker.main(int(n), method, phase)
