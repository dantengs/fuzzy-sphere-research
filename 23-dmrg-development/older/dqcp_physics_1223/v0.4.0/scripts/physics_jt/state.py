"""Open cold-start comparison. Bind the existing single-root solver per process."""
from functools import partial
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from fsdmrg import ab, paired
from n10_jt import run as jt
from small_convergence.sample import CASES


def load(path):
    return json.loads(Path(path).read_text())


def build(run):
    point, start, role, variant = run.split("-")
    name = {"T": "stress", "J": "current"}[role]
    config = load("v0.3.0/configs/blind_N6.json")
    config.pop("verification", None)
    penalty = config.pop("penalties")["C2"] if role == "T" else 0.
    jt.require(start in ("0", "1") and variant in ("base", "soft", "short", "both", "angular"),
               "invalid run")
    if variant == "angular":
        jt.require(point in ("matched", "cap7"), "only open N6 and N7 angular pilots")
    per_block = 1
    if point == "N10":
        jt.require(role == "T" and start == "0" and variant in ("base", "soft"),
                   "N10 single truncated stage only")
        config = load("v0.3.0/configs/blind_N10.json")
        config.pop("verification")
        penalty = config.pop("penalties")["C2"]
        jt.require(config["N"] == 10 and config["g"] == .9437 and config["sweeps"] == 12
                   and config["dims"][0] == 1000, "unexpected schedule")
        config.update(dims=[1000], threads=8, stack_gib=8)
    elif point == "N8":
        jt.require(role == "T" and start == "0" and variant in ("short", "both"), "N8 T only")
        g, _, threads, stack = CASES[8]
        config.update(N=8, g=g, dims=[512, 1536, 3456, 5184], seed=2868000,
                      threads=threads, stack_gib=stack)
        per_block = 2
    elif point in ("N7", "cap7"):
        g, _, threads, stack = CASES[7]
        config.update(N=7, g=g, dims=[384, 864, 1944, 2916], seed=2867000,
                      threads=threads, stack_gib=stack)
        per_block = 2
        if point == "cap7":
            from rank import schedule
            jt.require(variant == "angular" or (role, variant) in (("J", "short"), ("T", "both")),
                       "rank pilot")
            config["dims"], config["rank_bound"] = schedule(7, name, config["dims"])
    else:
        config["g"] = {"matched": CASES[6][0], "original": .957361}[point]
    config["seed"] += (101 if role == "J" else 102) + 1000*int(start)
    if variant in ("soft", "both") or (role == "T" and variant == "angular"):
        jt.require(role == "T", "only T carries a penalty")
        penalty = 1.
    if variant in ("short", "both", "angular"):
        config["sweeps"] = 4
    spec = jt.TARGETS_AB[name]
    return dict(run=run, source=hashlib.sha256(Path("inputs.sha256").read_bytes()).hexdigest(),
                target=name, sector=[spec[k] for k in ("twos_a", "twos_b", "two_lz")],
                config=config, C2_penalty=penalty, per_block=per_block,
                L2_penalty=1./(2*(spec["target_L"]+1)) if variant == "angular" else 0.)


def run(run_id, mode):
    ident = build(run_id)
    cfg = ident["config"]
    jt.require(mode in ("solve", "verify"), "invalid mode")
    jt.require(int(os.environ["SLURM_CPUS_PER_TASK"]) == cfg["threads"], "unexpected threads")
    jt.cfg, jt.identity = cfg, ident
    jt.n, jt.g, jt.seed = cfg["N"], cfg["g"], cfg["seed"]
    jt.name, jt.sector, jt.penalty = ident["target"], ident["sector"], ident["C2_penalty"]
    jt.target = (2*jt.n, *jt.sector)
    jt.spec = jt.TARGETS_AB[jt.name]
    ell = jt.spec["target_L"]
    jt.expected_l2 = ell*(ell+1)
    jt.paired = SimpleNamespace(sweep=partial(paired.sweep, per_block=ident["per_block"]),
                                sweep_plan=paired.sweep_plan, measure=paired.measure)
    jt.folder = Path(run_id)
    jt.cp, jt.builders = jt.folder/"checkpoints", jt.op_builders(jt.n, jt.g)
    with TemporaryDirectory(prefix="jt-probe-") as scratch:
        d = ab.make_driver(jt.n, *jt.sector, scratch=scratch, n_threads=cfg["threads"],
                           stack_mem=cfg["stack_gib"] << 30, n_mkl_threads=1)
        d.bw.b.Random.rand_seed(jt.seed)
        if mode == "solve":
            jt.folder.mkdir(exist_ok=False)
            jt.write("input.json", ident)
            jt.solve(d, resume=False)
        else:
            jt.verify(d)
            m = load(jt.folder/"checked.json")["measured"]
            strict = (max(m[k+"_residual"] for k in ("H", "L2", "C2")) < 1e-6
                      and abs(m["L2"]-m["target_L2"]) < 1e-7
                      and abs(m["C2"]-m["target_C2"]) < 1e-7)
            if jt.n == 10:
                jt.write("truncation.json", dict(strict_state_pass=strict,
                                                 note="only first M at a public point"))
            else:
                jt.require(strict, "target check failed")


if __name__ == "__main__":
    run(*sys.argv[1:])
