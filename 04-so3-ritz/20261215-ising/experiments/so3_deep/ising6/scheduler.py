"""Read-only Slurm status capture while scontrol still retains live job records."""
from pathlib import Path
import json
import re
import subprocess
import sys


def query(command):
    return subprocess.check_output(["ssh","-o","BatchMode=yes","ResearchCluster",command],
                                  stderr=subprocess.PIPE).decode()


def once(target, record):
    if not target.exists():
        with target.open("x") as stream:
            json.dump(record,stream,sort_keys=True)
    if json.loads(target.read_bytes())!=record:
        raise ValueError("scheduler metadata changed")


def main(run):
    if not re.fullmatch("i6_[a-z0-9_]{5,40}",run):
        raise ValueError("bad identifier")
    base = Path(__file__).resolve().parents[3]
    root = base/"scratch"/"ising6"/run
    fields = ("EligibleTime EndTime ExitCode JobId JobName JobState NodeList NumCPUs "
              "Partition RunTime StartTime SubmitTime").split()
    allocated = "JobId JobName NodeList NumCPUs NumTasks CPUs/Task ReqTRES AllocTRES".split()
    for n in range(4,9):
        for role in ("mc","ref","audit"):
            tag = role+str(n)
            descriptor = root/tag/"job.json"
            if not descriptor.exists():
                continue
            job = json.loads(descriptor.read_bytes())["job"]
            if not re.fullmatch("[0-9]+",job):
                raise ValueError("job id")
            end, cpu = root/(job+".slurm.json"), root/(job+".cpu.json")
            if end.exists() and cpu.exists():
                continue
            raw = query("scontrol show job -o "+job)
            state = dict(re.findall(r"([\w/]+)=(\S+)",raw))
            if (state["JobId"],state["JobName"])!=(job,"i6_"+tag):
                raise ValueError("wrong job")
            print(job,state["JobState"],state["RunTime"])
            if state["JobState"] in ("COMPLETED","FAILED","TIMEOUT","CANCELLED","OUT_OF_MEMORY"):
                once(end,{name:state[name] for name in fields})
            node = state["NodeList"]
            if re.fullmatch(r"[a-zA-Z0-9_-]+",node) and not cpu.exists():
                info = {name:state[name] for name in allocated}
                raw = query("scontrol show node "+node)
                info["ThreadsPerCore"] = re.search(r"ThreadsPerCore=(\d+)",raw)[1]
                once(cpu,info)


if __name__=="__main__":
    main(sys.argv[1])
