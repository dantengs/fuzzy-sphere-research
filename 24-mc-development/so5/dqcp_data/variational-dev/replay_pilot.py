from pathlib import Path
import os, sys
from concurrent.futures import ThreadPoolExecutor
import json
from frontend import remeasure,archive
D = Path(os.environ["D"])
where = D/sys.argv[1]
cases = [(n,i) for n in (8,12) for i in range(6)]
def worker(case):
    n,i = case
    name = f"n{n}/chain-{i}"
    report = where/name
    pin = remeasure.remeasure(D/"pilot"/name,report,fields=D/"final/dqcp_cpu_fields",
                              spot=D/"final/dqcp_cpu_spot",blas=os.environ["BLAS"],shift=1)
    info = json.loads((report/"report.json").read_text())
    print(n,i,pin,info["elapsed_s"],max(info["errors"].values()),flush=True)
with ThreadPoolExecutor(3) as pool:
    list(pool.map(worker,cases))
for n in (8,12):
    inputs = [where/f'n{n}/chain-{i}' for i in range(6)]
    result = remeasure.fit(inputs[:3],inputs[3:],0,2,[3,4,5],
                           rules=json.load(open('configs/rules/blind_n12.json')))
    archive.write_json(where/f"fit{n}.json",result)
    print(n,{k:v.get("reason",v["status"]) for k,v in result["channels"].items()})
