"""Break down block2 stages in the archived calibration logs.

Adapted from v0.3.0/fsdmrg/profile_scan.py. The v0.4.0 J,T runs store Slurm
stdout with per-bond timers and no legacy phase_marks or separate resume.log.
The timers need not be disjoint. Tdav is printed with only two decimal places.
"""
import json
from pathlib import Path
import re
import sys

from resources import require, validate_archive, write_csv


def stages(result, log, point):
    data = json.loads(result.read_text())
    cfg = data["identity"]["config"]
    n, role = cfg["N"], data["identity"]["target"]
    body = re.split(r"(?m)^Sweep\s*=\s*\d+",log.read_text(errors="replace"))[1:]
    require(len(body) == sum(len(s["aux_sweeps"]) for s in data["records"]), f"incomplete run {log}")
    first = 0
    for gen, record in enumerate(data["records"],1):
        last = first+len(record["aux_sweeps"])
        # Initialization of the next bond dimension also prints Tread / Twrite.
        text = "\n".join(body[first:last]).split("\nSTAGE ",1)[0]
        count = last-first
        first = last
        dims = [int(x) for x in re.findall(r"Bond dimension\s*=\s*(\d+)",text)]
        require(dims == [record["M"]]*count, f"wrong bond dimension {log}")
        totals = {}
        for k in ("Time sweep","Teig","Teff","Tprt","Tdm","Tsplt","Tmve","Tread","Twrite"):
            values = re.findall(r"\b"+k+r"\s*=\s*([\d.]+)", text)
            require(len(values)==count, f"missing {k} {log}")
            totals[k.replace("Time sweep","printed")+"_s"] = sum(map(float,values))
        bonds = re.findall(r"Site\s*=\s*(\d+)-\s*(\d+).*?Ndav\s*=\s*(\d+).*?"
                           r"Tdav\s*=\s*([\d.]+)\s+T\s*=\s*([\d.]+)",text)
        require(len(bonds)==(2*n-1)*count, f"missing bonds {log}")
        center, nearby = 0., 0.
        visits = [0]*(2*n-1)
        for i,j,ndav,tdav,elapsed in bonds:
            i = int(i)
            require(int(j)==i+1 and int(ndav)>0, "bad Davidson counts")
            visits[i] += 1
            if i == n-1:
                center += float(tdav)
            if abs(i-(n-1)) <= 1:
                nearby += float(tdav)
        require(set(visits)=={count}, f"bad sweep coverage {log}")
        yield dict(job=record["job"], point=point, role=role, generation=gen, g=cfg["g"],
                   cap=record["M"], actual=record["used"], sweeps=count,
                   measured_H=record["energies"][0], L2=record["L2"][0], C2=record["C2"][0],
                   last_DW=record["discarded"][-1], dmrg_s=record["dmrg_s"], measure_s=record["measure_s"],
                   **totals, ndav=sum(int(x[2]) for x in bonds),
                   Tdav_s=sum(float(x[3]) for x in bonds), center_Tdav_s=center,
                   central_three_Tdav_s=nearby)


def main(folder, out):
    n = 6 if folder.name=="calibration_n6" else 10
    raw = folder/("raw" if n==6 else "dmrg")
    validate_archive(raw)
    table = []
    for pt in ("lo","hi","confirm"):
        logs = (raw/pt if n==6 else raw)/"logs"
        for role in ("current","stress"):
            prefix = "gs6" if n==6 else "g10"
            log, = logs.glob(f"{prefix}-{pt}-{role}-*.out")
            row = list(stages(raw/pt/f"N{n}-{role}"/"result.json",log,pt))
            require(all(str(r["job"]) == log.stem.split("-")[-1] for r in row), "unmatched stages")
            table.extend(row)
    out.mkdir(exist_ok=True,parents=True)
    write_csv(out/"scans.csv",table)
    print("STAGES", len(table), "SWEEPS", sum(r["sweeps"] for r in table))


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    main(folder, Path(sys.argv[2]) if len(sys.argv)>2 else folder)
