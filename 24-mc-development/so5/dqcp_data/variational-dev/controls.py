"""Exercise six N=12 control configurations on very short chains, no selection claim."""
import json, os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from frontend import archive, design, remeasure
from frontend.run import launch
D=Path(os.environ["D"])
base=json.load(open("configs/blind_n12.json"))
base["task_id"]="var-check-20261212-controls"
rules=dict(json.load(open("configs/rules/blind_n12.json")),warmup=3,block_length=1)
selection={"dJ":dict(status="PASS",depth=1,indices=[3,4,5])}  # synthetic plumbing choice
points=design.production_configs(base,rules,selection)
def run(key):
    cfg=points[key]
    chain=D/"final/controls"/key
    launch(cfg,chain,D/"final/dqcp_cpu",os.environ["BLAS"])
    report=D/"final/control-probes"/key
    remeasure.remeasure(chain,report,fields=D/"final/dqcp_cpu_fields",spot=D/"final/dqcp_cpu_spot",
                        blas=os.environ["BLAS"])
    return json.loads((report/"report.json").read_text())
with ThreadPoolExecutor(3) as pool:
    results=dict(zip(points,pool.map(run,points)))
assert len({r["stream"] for r in results.values()})==6
archive.write_json(D/"final/controls.json",results)
for k,v in results.items():
    print(k,points[k]['slices'],max(v['errors'].values()))
