"""Replay registered decisions from the sealed ratio and delete-one rows."""
from hashlib import sha256
import json
import re

import numpy as np

from . import archive, config, design, protocol
from .operators import widths


def channels(base):
    return [name for name,_ in widths(base["n"])] + [f"singlet_{k}" for k in base["relatives"]]


def pack(curves):
    return {label:{name:[x.real.tolist(),x.imag.tolist()] for name,x in point.items()}
            for label,point in curves.items()}


def unpack(data, configs, count):
    if data.keys()!=configs.keys():
        raise ValueError("incomplete curve panel")
    curves = {}
    for label,cfg in configs.items():
        point = data[label]
        if set(point)!=set(channels(cfg)):
            raise ValueError("incomplete curve set")
        curves[label] = {}
        for name,row in point.items():
            pair = np.asarray(row)
            if (pair.shape!=(2,count+1,len(cfg["pairs"])) or pair.dtype.kind!="f"
                    or not np.isfinite(pair).all()):
                raise ValueError("invalid ratio or deletion rows")
            curves[label][name] = pair[0]+1j*pair[1]
    return curves


def _hash(data):
    return sha256(data.encode("utf8")).hexdigest()


def _json_hash(obj):
    return _hash(json.dumps(obj,sort_keys=True,indent=2,allow_nan=False)+"\n")


def verify_panel(spec, pin, manifest, sources):
    if spec["schema"]!="blind-plan/1" or _hash(manifest)!=pin:
        raise ValueError("invalid release pin")
    records = {}
    for line in manifest.splitlines():
        h,name = line.split("  ",1)
        if name in records or not re.fullmatch("[a-f0-9]{64}",h):
            raise ValueError("ambiguous manifest")
        records[name] = h
    configs = spec["configs"]
    if (sources.keys()!=configs.keys() or records["plan.json"]!=_json_hash(spec)
            or records["tables.bin"]!=spec["tables"]
            or any(records["src/frontend/"+k]!=v for k,v in spec["runtime"]["frontend"].items())
            or not re.fullmatch("[a-f0-9]{64}",spec["parent_sha256"])):
        raise ValueError("incomplete panel or changed policy")
    count = spec["rules"]["pilot_chains" if spec["stage"]=="pilot" else "chains"]
    seen = set()
    for label,cfg in configs.items():
        if records["src/configs/"+label+".json"]!=_json_hash(cfg) or len(sources[label])!=count:
            raise ValueError("wrong configuration or chain count")
        for cid,row in enumerate(sources[label]):
            if (row["task_id"]!=cfg["task_id"] or row["root_seed"]!=cfg["root_seed"]
                    or row["chain_id"]!=cid or row["binary_sha256"]!=records["build/dqcp_cpu"]
                    or row["blas_sha256"]!=records[spec["blas"]] or not row["attempt"]
                    or row["generation"]<1 or row["run_id"] in seen
                    or row["input_sha256"]!=spec["inputs"][label][cid]
                    or not all(re.fullmatch("[a-f0-9]{64}",row[k])
                               for k in ("run_id","input_sha256","checkpoint_sha256"))):
                raise ValueError("wrong stream, receipt or binary")
            seen.add(row["run_id"])
    return records


def verify_policy(spec):
    """Verify the original pilot lock and reproduce the scan without any reference input."""
    base,rules = spec["base"],spec["rules"]
    protocol.check_rules(rules)
    if (spec["stage"]!="production" or spec["pilot_sha256"]!=spec["parent_sha256"]
            or spec["runtime"]!=protocol.runtime()):
        raise ValueError("wrong stage, pilot digest or runtime")
    pilots = design.pilot_configs(base,rules)
    original = dict(base=base,rules=rules,stage="pilot",configs=pilots,schema="blind-plan/1",
                    blas=spec["blas"],runtime=spec["runtime"],parent_sha256=spec["build_sha256"],
                    inputs=spec["pilot_inputs"],tables=spec["pilot_tables"])
    records = verify_panel(original,spec["pilot_sha256"],spec["pilot_manifest"],spec["pilot_sources"])
    curves = unpack(spec["pilot_curves"],pilots,rules["pilot_chains"])
    chosen = design.choose(curves,pilots,rules)
    if (spec["pilot_configs"]!=pilots or archive.canon(spec["selection"])!=archive.canon(chosen)
            or spec["configs"]!=design.production_configs(base,rules,chosen)):
        raise ValueError("pilot scan or production design mismatch")
    return records
