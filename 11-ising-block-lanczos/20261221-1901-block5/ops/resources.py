"""Report currently allocatable physical cores, excluding drained and reserved hosts."""
import re
import sys
from pathlib import Path

def layout(records):
    nodes = {}
    for line in records.splitlines():
        row = dict(word.split("=",1) for word in line.split() if "=" in word)
        host = row.get("NodeName","")
        if not (re.fullmatch("example-node-384-[0-9]+",host)
                and "epyc9755" in row.get("ActiveFeatures","").split(",")
                and "normal" in row.get("Partitions","").split(",")
                and row.get("State") in {"IDLE", "MIXED"}):
            continue
        smt = int(row["ThreadsPerCore"])
        if int(row["CPUTot"]) != int(row["Sockets"])*int(row["CoresPerSocket"])*smt:
            raise RuntimeError("unrecognized CPU topology")
        free = int(row["CPUEfctv"]) - int(row["CPUAlloc"])
        if free % smt:
            raise RuntimeError("physical core allocation changed")
        n = free // smt
        if n > 0 and int(row["RealMemory"])-int(row["AllocMem"]) >= 8192:
            nodes[host] = n
    if not nodes:
        raise RuntimeError("no available hosts")
    return nodes

if __name__ == "__main__":
    pool = layout(Path(sys.argv[1]).read_text())
    keys = sorted(pool,key=lambda h:int(h.split("-")[-1]))
    print(sum(pool.values()), ",".join(k+":"+str(pool[k]) for k in keys))
