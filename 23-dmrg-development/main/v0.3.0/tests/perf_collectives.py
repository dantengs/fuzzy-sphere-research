"""Two hosts, one rank each. Synthetic vector traffic only, no solver inputs."""
import json
import socket
from statistics import median

import numpy as np
from mpi4py import MPI

from perf_mpi import bind_socket

comm = MPI.COMM_WORLD


def measure(n):
    # One new real direction, one returned operator vector. The direction is
    # prefilled on root, so this times no Davidson arithmetic or shared files.
    x = np.empty((16,n))
    y = np.empty_like(x)
    root = comm.rank == 0
    msg = np.empty(12, dtype=np.uint8)
    residual = msg[:8].view(np.float64)
    index = msg[8:].view(np.int32)
    times = {mode:[] for mode in ("allreduce", "reduce", "reduce_fused")}

    def trial(mode):
        x.fill(0.25 if root else 0.)
        y.fill(comm.rank+1)
        residual[0], index[0] = (0.5,1) if root else (0.,0)
        comm.Barrier()
        t = MPI.Wtime()
        for u,v in zip(x,y):
            comm.Bcast(u)
            if mode == "allreduce":
                comm.Allreduce(MPI.IN_PLACE,v)
            else:
                comm.Reduce(MPI.IN_PLACE if root else v,v if root else None)
            if mode=="reduce_fused":
                comm.Bcast(msg)
            else:
                comm.Bcast(residual)
                comm.Bcast(index)
        elapsed = comm.allreduce(MPI.Wtime()-t,op=MPI.MAX)
        if (not np.all(x==0.25) or residual[0]!=0.5 or index[0]!=1 or
                ((root or mode=="allreduce") and not np.all(y==3.))):
            raise ValueError("collective mismatch")
        return elapsed*1e6/len(x)

    for mode in times:
        trial(mode)
    for _ in range(5):
        for mode in [*times,*reversed(times)]:
            times[mode].append(trial(mode))
    return dict(length=n, microseconds=times, medians={k:median(v) for k,v in times.items()})


if __name__=="__main__":
    try:
        bind_socket(1)
        hosts = comm.allgather(socket.gethostname())
        if len(hosts)!=2 or hosts[0]==hosts[1]:
            raise ValueError("two hosts required")
        # Representative open N7/N8 pair vector lengths. No data files accessed.
        rows = [measure(n) for n in (35121,316087,333432)]
        if comm.rank==0:
            print(json.dumps(dict(synthetic=True, hosts=hosts, library=MPI.Get_library_version(),
                                  calls_per_trial=16, rows=rows),indent=2,allow_nan=False))
    except BaseException:
        import traceback
        traceback.print_exc()
        comm.Abort(1)
        raise
