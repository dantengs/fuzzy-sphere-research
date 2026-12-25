"""Pure-blind freeze record.  python -X utf8 -B scripts/freeze.py <init|step1|step2|outputs>

init     before any data are analysed: sha256 of all code, configs, scripts and the plan files.
step1    appends the step-1 consistency table sha and the inputs/ manifest.
step2    appends the kappa record.
outputs  appends the sha256 of every output file (R0, R1, summary).
Sections are append-only; each carries the sha256 of FREEZE.json as it was before the append.
"""
import datetime, hashlib, json, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = os.path.join(ROOT, "FREEZE.json")
PLAN = r"E:\CodeXFiles\fuzzy sphere计算事务\pure_blind_plan_20261102"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def tree(d, rel_to):
    out = {}
    for r, ds, fs in os.walk(d):
        ds[:] = [x for x in ds if x != "__pycache__"]
        for f in sorted(fs):
            p = os.path.join(r, f)
            out[os.path.relpath(p, rel_to).replace(os.sep, "/")] = sha(p)
    return dict(sorted(out.items()))


def now():
    return datetime.datetime.now().isoformat(timespec="seconds")


def main(stage):
    if stage == "init":
        if os.path.exists(F):
            sys.exit("FREEZE.json exists")
        rec = dict(
            title="SO(5) DQCP fuzzy sphere N5-12 pure-blind analysis (task T20), freeze record",
            stage0=dict(
                frozen_at=now(), note="code, configs and scripts frozen before any classification was computed",
                code=tree(os.path.join(ROOT, "blind_pd_pipeline_v0.6.0_pureblind"), ROOT),
                config=tree(os.path.join(ROOT, "config"), ROOT),
                scripts=tree(os.path.join(ROOT, "scripts"), ROOT),
                plan={os.path.relpath(p, PLAN).replace(os.sep, "/"): sha(p) for p in
                      [os.path.join(PLAN, "PURE_BLIND_PLAN.md"), os.path.join(PLAN, "provenance", "RESULT_PROVENANCE.md")]},
                base_code="E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline_v0.5.1_20261102 (code manifest 8a148430...; comparison/ not copied)",
                rules=dict(R0="config/R0.json -> python -m blindpd.run (no descendant_span, no harden, no resolve)",
                           R1="config/R1.json -> python -m blindpd.formal (descendant_span_v1 B + harden_v1 + S3/S4)"),
                tensor_sign_convention="tensor insertion Q_G oriented along +t0 = (5 e5 e5 - 1)/sqrt(20); see blindpd/so5cg.py"))
        json.dump(rec, open(F, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        print("FREEZE.json stage0 written:", len(rec["stage0"]["code"]), "code files")
        return
    rec = json.load(open(F, encoding="utf-8")); prev = sha(F)
    if stage in rec:
        sys.exit(f"{stage} already recorded")
    if stage == "step1":
        rec[stage] = dict(recorded_at=now(), previous_freeze_sha256=prev,
                          consistency_csv=dict(path="step1/consistency.csv", sha256=sha(os.path.join(ROOT, "step1", "consistency.csv"))),
                          reexport_tar=dict(path="step1/step1_reexport.tar", sha256=sha(os.path.join(ROOT, "step1", "step1_reexport.tar"))),
                          inputs=tree(os.path.join(ROOT, "inputs"), ROOT))
    elif stage == "step2":
        k = json.load(open(os.path.join(ROOT, "step2", "kappa.json"), encoding="utf-8"))
        rec[stage] = dict(recorded_at=now(), previous_freeze_sha256=prev, kappa_threshold=k["kappa_threshold"],
                          kappa_json_sha256=sha(os.path.join(ROOT, "step2", "kappa.json")))
    elif stage == "outputs":
        rec[stage] = dict(recorded_at=now(), previous_freeze_sha256=prev, outputs=tree(os.path.join(ROOT, "outputs"), ROOT),
                          code_unchanged_since_stage0=tree(os.path.join(ROOT, "blind_pd_pipeline_v0.6.0_pureblind"), ROOT) == rec["stage0"]["code"],
                          config_unchanged_since_stage0=tree(os.path.join(ROOT, "config"), ROOT) == rec["stage0"]["config"])
    else:
        sys.exit("unknown stage")
    json.dump(rec, open(F, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(f"FREEZE.json {stage} appended")


if __name__ == "__main__":
    main(sys.argv[1])
