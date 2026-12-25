"""A mathematical problem, an RNG stream and immutable input tensors."""
from hashlib import sha256
import json
import math
import sys
from pathlib import Path
import numpy as np

from . import operators, rng
from .archive import identity, pack, atomic, write_json, digest, archive_markers
from .quadrature import lll_quadrature

IMPLEMENTATION_REVISION=4
VERSIONS=dict(model="SO5-contact-v2",convention="LLL-spin-v2",algorithm="quadrature-slice-bridge/1",
              implementation=f"cpp17-chain/{IMPLEMENTATION_REVISION}",data="static-f64/1",schema="DQCP1")

# Old versions are readable in isolation. Never reuse their checkpoints.
def readable_versions(versions):
    return versions in tuple(dict(VERSIONS,implementation=f"cpp17-chain/{r}") for r in (2,3,4))


def check_implementation(versions,receipt,inputs):
    """Only old analysis archives may lack both revision markers."""
    legacy=versions["implementation"]=="cpp17-chain/2"
    integers=inputs["integers"]
    if (not readable_versions(versions) or integers.dtype!=np.dtype("<i4") or
            integers.shape!=((8,) if legacy else (9,)) or
            (legacy and "implementation" in receipt) or
            (not legacy and (integers[-1]!=int(versions["implementation"].split("/")[-1]) or
                receipt.get("implementation")!=versions["implementation"]))):
        raise ValueError("incompatible input or solver implementation")


INTS=("n","slices","warmup","block_length","measure_every","checkpoint_every","trace")
FLOATS=("dt","g","step","collective_step","bridge_weight","bridge_theta0","target",
        "max_condition","max_residual","dd_threshold")


def validate(cfg):
    keys=set(INTS+FLOATS+("root_seed","chain_id","task_id","init_mode","bridge_geometry","pairs","relatives"))
    if set(cfg)!=keys:
        raise ValueError(f"unknown or missing parameters {keys.symmetric_difference(cfg)}")
    if not all(type(cfg[k]) is int for k in INTS+("root_seed","chain_id")):
        raise ValueError("expected integer counts and stream IDs")
    if min(cfg["root_seed"],cfg["chain_id"])<0 or not isinstance(cfg["task_id"],str) or not cfg["task_id"]:
        raise ValueError("invalid random stream identity")
    if not all(type(cfg[k]) in (int,float) and math.isfinite(cfg[k]) for k in FLOATS):
        raise ValueError("expected finite numeric controls")
    n,L=cfg["n"],cfg["slices"]
    if (not 2<=n<=8192 or L<2 or cfg["warmup"]<0 or cfg["trace"] not in (0,1,2) or
            cfg["bridge_geometry"] not in ("orbital_rotating","uniform_xy") or
            any(cfg[k]>=2**31 for k in INTS) or
            min(cfg[k] for k in ("measure_every","block_length","checkpoint_every"))<1 or
            not 0<=cfg["g"]<=4 or cfg["dt"]<=0 or not 0<cfg["step"]<1 or not 0<cfg["target"]<1 or
            not 0<=cfg["collective_step"]<1 or cfg["bridge_weight"]<0 or cfg["bridge_theta0"]<=0 or
            cfg["init_mode"] not in ("zeros","gaussian") or cfg["max_condition"]<=1 or
            cfg["max_residual"]!=1e-11 or cfg["dd_threshold"]<0):
        raise ValueError("invalid controls or unsupported QR gate")
    pairs=cfg["pairs"]
    if not pairs or any(len(p)!=2 or any(type(x) is not int for x in p) or not 0<=p[0]<=p[1]<=L for p in pairs):
        raise ValueError("invalid endpoints")
    cuts=set(map(tuple,pairs))
    if len(cuts)!=len(pairs) or any((L-b,L-a) not in cuts for a,b in cuts):
        raise ValueError("pairs must be unique and closed under reflection")
    rel=cfg["relatives"]
    if not rel or rel!=sorted(set(rel)) or any(type(k) is not int or k%2 or not 0<=k<n for k in rel):
        raise ValueError("invalid singlet modes")
    m=3*cfg["block_length"]
    total=cfg["warmup"]+m*cfg["measure_every"]
    sizes=[total*L,total*4,m*32,L*2*n*(2*n-1)*4,2*n**3*2, len(pairs)*len(rel)**2]
    if cfg["trace"]:
        sizes.extend([m*len(pairs)*max(22,len(rel)**2),m*(L+1)*max(8,len(rel))])
    if cfg["trace"]==2:
        sizes.extend([m*L*4*n*n,m*len(pairs)*16*n*n])
    if total>=2**31-1 or max(sizes)>2**31:
        raise ValueError("requested array or counter exceeds DQCP1 size limits")
    if sys.byteorder!="little":
        raise ValueError("only little endian is supported")
    return cfg


def static_tables(cfg):
    n=cfg["n"]
    q=lll_quadrature(n)
    return dict(bridges=rng.bridges(n,cfg["bridge_theta0"],cfg["bridge_geometry"]),
                u_hat=q["u_hat"],rho=q["rho"],**operators.tables(n,cfg["relatives"]))


def tensors(cfg,static=None):
    validate(cfg)
    if static is None:
        static=static_tables(cfg)
    integer_controls=[cfg[k] for k in INTS]+[int(cfg["init_mode"]=="zeros"),IMPLEMENTATION_REVISION]
    return dict(integers=np.array(integer_controls,dtype="<i4"),
                parameters=np.array([cfg[k] for k in FLOATS],dtype="<f8"),
                pairs=np.array(cfg["pairs"],dtype="<i4"),relatives=np.array(cfg["relatives"],dtype="<i4"),
                rng_state=rng.initial_state(cfg["root_seed"],cfg["task_id"],cfg["chain_id"]),**static)


def encode(cfg, arrays):
    """Encode the exact solver input for both preregistration and execution."""
    problem={k:cfg[k] for k in ("n","slices","g","dt","pairs","relatives")}
    problem_id=identity([VERSIONS["model"],VERSIONS["convention"],problem])
    hashes={k:identity([a.dtype.str,a.shape,sha256(a.tobytes()).hexdigest()])
            for k,a in arrays.items()}
    run_id=identity([problem_id,VERSIONS,cfg,hashes])
    payload=pack(dict(arrays,problem_id=np.frombuffer(problem_id.encode(),np.uint8),
                      run_id=np.frombuffer(run_id.encode(),np.uint8)))
    return payload,problem_id,run_id,hashes


def prepare(cfg, dest, *, frozen=None):
    """Write one deterministic input, without drawing a field or calling a solver."""
    dest=Path(dest).resolve()
    source=Path(__file__).resolve().parents[1]
    if source==dest or source in dest.parents or archive_markers(dest):
        raise ValueError("choose a run directory outside source and analysis archives")
    arrays=tensors(cfg) if frozen is None else tensors(cfg,frozen[0])
    payload,problem_id,run_id,hashes=encode(cfg,arrays)
    if frozen is not None and sha256(payload).hexdigest()!=frozen[1]:
        raise ValueError("unregistered worker input")
    infile=dest/"input.bin"
    if infile.exists() and infile.read_bytes()!=payload:
        raise FileExistsError("incompatible input in existing directory")
    if not infile.exists():
        atomic(infile,payload)
    meta=dict(versions=VERSIONS,config=cfg,problem_id=problem_id,run_id=run_id,
              dtype="binary64 input and saved outputs, binary64/extended/quad work",
              arrays=hashes,input_sha256=digest(infile),numpy=np.__version__)
    write_json(dest/"input.json",meta)
    return meta
