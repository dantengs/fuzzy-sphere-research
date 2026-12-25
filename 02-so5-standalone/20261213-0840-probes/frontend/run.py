"""Prepare immutable inputs, then execute one native process per chain."""
import argparse
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
import uuid

import scipy

from .archive import archive_markers, digest, write_json
from .config import prepare
from .frozen import frozen_config, worker_tables


def now():
    return datetime.now(timezone.utc).isoformat()


def launch(cfg,folder,binary,blas,extra=(),*,frozen=None,benchmark_coretype=None):
    env={"LC_ALL":"C","OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
    if benchmark_coretype is not None:
        if (frozen is not None or "--stage" not in extra or not benchmark_coretype
                or not benchmark_coretype.isascii() or not benchmark_coretype.replace("_","").isalnum()):
            raise ValueError("an explicit OpenBLAS core is only for staged benchmarks")
        env["OPENBLAS_CORETYPE"]=benchmark_coretype
    folder,binary,blas=(Path(p).resolve() for p in (folder,binary,blas))
    source=Path(__file__).resolve().parents[1]
    if source==folder or source in folder.parents:
        raise ValueError("store run data outside the source tree")
    folder.mkdir(parents=True,exist_ok=True)
    if archive_markers(folder):
        raise ValueError("analysis archives are read-only and cannot be restarted")
    with (folder/"launch.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        # A restarted benchmark must use the same requested kernel, and
        # ordinary launches must never continue an explicitly pinned trial.
        marker=folder/"benchmark-core.json"
        if marker.exists():
            if benchmark_coretype is None or json.loads(marker.read_bytes())!=benchmark_coretype:
                raise ValueError("benchmark kernel changed")
        elif benchmark_coretype is not None:
            if (folder/"checkpoints").exists() or (folder/"logs").exists():
                raise ValueError("use a fresh directory for a pinned benchmark")
            write_json(marker,benchmark_coretype)
        meta=prepare(cfg,folder,frozen=frozen)
        attempt=uuid.uuid4().hex
        logs=folder/"logs"
        logs.mkdir(exist_ok=True)
        path=logs/(attempt+".json")
        cmd=[str(binary),str(folder/"input.bin"),str(folder),str(blas),attempt,
             meta["input_sha256"],*map(str,extra)]
        record=dict(attempt_id=attempt,run_id=meta["run_id"],problem_id=meta["problem_id"],
                    start=now(),status="RUNNING",cmd=cmd,binary_sha256=digest(binary),
                    blas_sha256=digest(blas),python=sys.version,platform=platform.platform(),
                    numpy=meta["numpy"],scipy=scipy.__version__,
                    node=platform.node(),threads=1,slurm={k:os.getenv("SLURM_"+k) for k in
                    ("JOB_ID","ARRAY_TASK_ID","CPUS_PER_TASK","MEM_PER_NODE","JOB_PARTITION")},
                    snapshot=os.getenv("DQCP_SNAPSHOT"),config_sha256=os.getenv("DQCP_CONFIG_SHA256"))
        if benchmark_coretype is not None:
            record["benchmark_coretype"]=benchmark_coretype
        write_json(path,record)
        # Minimal environment. No Python library, package path or user callbacks.
        start=time.monotonic()
        try:
            with (logs/(attempt+".stderr")).open("x") as err:
                proc=subprocess.Popen(cmd,env=env,stderr=err,stdout=subprocess.PIPE,text=True)
                try:
                    output=proc.stdout.read()
                    _,status,usage=os.wait4(proc.pid,0)
                    proc.returncode=os.waitstatus_to_exitcode(status)
                finally:
                    proc.stdout.close()
                    if proc.returncode is None:
                        proc.terminate()
                        proc.wait()
            record.update(exit_code=proc.returncode,user_s=usage.ru_utime,sys_s=usage.ru_stime,
                          max_rss_kib=usage.ru_maxrss,block_in=usage.ru_inblock,block_out=usage.ru_oublock)
            if proc.returncode:
                print((logs/(attempt+".stderr")).read_text()[-1200:],file=sys.stderr)
                raise subprocess.CalledProcessError(proc.returncode,cmd)
            summary=json.loads(output)
            record.update(status="COMPLETE" if summary["sweeps"]==cfg["warmup"]+
                          3*cfg["block_length"]*cfg["measure_every"] else "STOPPED",solver=summary)
            print(attempt,record["status"],output.strip(),flush=True)
        except BaseException as exc:
            record.update(status="FAILED",error=repr(exc))
            raise
        finally:
            record.update(end=now(),wall_s=time.monotonic()-start)
            write_json(path,record)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("config",type=Path)
    p.add_argument("folder",type=Path)
    p.add_argument("--binary",type=Path)
    p.add_argument("--blas",type=Path)
    p.add_argument("--chain-id",type=int)
    p.add_argument("--release",type=Path,help="Slurm release bound to the submitted manifest and config")
    p.add_argument("--stop-after",type=int)
    p.add_argument("--prepare-only",action="store_true")
    args=p.parse_args()
    if args.release is not None:
        cfg,_=frozen_config(args.release,args.config,os.environ["DQCP_SNAPSHOT"],
                            os.environ["DQCP_CONFIG_SHA256"])
    else:
        cfg=json.loads(args.config.read_text(encoding="utf8"))
    if args.chain_id is not None:
        cfg["chain_id"]=args.chain_id
    frozen = (worker_tables(args.release,os.environ["DQCP_SNAPSHOT"],args.config.stem,cfg["chain_id"])
              if args.release is not None else None)
    if args.prepare_only:
        print(prepare(cfg,args.folder,frozen=frozen)["input_sha256"])
    elif not args.binary or not args.blas:
        p.error("execution requires --binary and --blas")
    else:
        extra=[] if args.stop_after is None else ["--stop-after",args.stop_after]
        launch(cfg,args.folder,args.binary,args.blas,extra,frozen=frozen)


if __name__=="__main__":
    main()
