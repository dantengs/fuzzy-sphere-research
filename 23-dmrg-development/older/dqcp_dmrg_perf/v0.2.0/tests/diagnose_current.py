"""Open N08-01 J restart diagnostics only. No ED or unreleased trial input.

PYTHONPATH=. python -B tests/diagnose_current.py RELEASED_N08_01 control|keep2|svd NEW_DIR
control replays the original schedule, keep2 retains two directions per available
block after the restart, svd changes only the final two zero-noise decompositions.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

from fsdmrg import paired


def main():
    p = argparse.ArgumentParser()
    p.add_argument("source", type=Path)
    p.add_argument("case", choices=["control", "keep2", "svd"])
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    parent = args.source
    first = Path("checkpoints/generation_00000001")
    config = (parent/"configs/blind_N8.json").read_bytes()
    freeze_id = hashlib.sha256((parent/"freeze.sha256").read_bytes()).hexdigest()
    # Pin only the DMRG inputs. checkpoint.restore verifies all tensor shards.
    if (freeze_id != "e9b81350c902d215611a1c207ce8d1b6eda885025af4869e94f08380a9cf9774"
            or hashlib.sha256(config).hexdigest() !=
            "64746f6668e7422e9958134312d28bb872ab1dc660a858ec2d3b1ee43d6f037e"
            or hashlib.sha256((parent/"current"/first/"COMPLETE").read_bytes()).hexdigest() !=
            "4fb09c65af8e5dcb25545c455e75d36e24f2cb283ec37adad4678cbb775d8a72"):
        raise ValueError("requires the released N08-01 first DMRG checkpoint")
    cfg = json.loads(config)
    root = args.folder
    root.mkdir(exist_ok=False)
    shutil.copytree(parent/"current"/first, root/first)
    scratch = root/"scratch"
    scratch.mkdir()
    paired.solve(cfg, "current", root, scratch, freeze_id, "resume", diagnostic=args.case)


if __name__ == "__main__":
    main()
