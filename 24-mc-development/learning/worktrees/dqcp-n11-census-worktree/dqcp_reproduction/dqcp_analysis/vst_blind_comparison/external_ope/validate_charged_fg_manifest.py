#!/usr/bin/env python3
"""Validate one immutable N6--N9 charged-endpoint producer manifest."""
from __future__ import annotations
import argparse, csv, hashlib, math, re, tomllib
from pathlib import Path

HEX64=re.compile(r"^[0-9a-f]{64}$")
HEX40=re.compile(r"^[0-9a-f]{40}$")
REQUIRED={"protocol_id","model_id","nm","source_commit","source_tree_sha256","source_tree_manifest",
          "operator_contract_sha256","generator_contract_sha256","result_root","endpoint_pair","u0","v0","solver","generator","deployment"}
GENERATOR_REQUIRED={"component_names","coefficients","thresholds","source_csv","source_csv_sha256",
                    "source_summary_csv","source_summary_csv_sha256","candidate_definition_sha256",
                    "alpha","calibration_semantics","source_gates"}
SOURCE_GATES_REQUIRED={"accepted","gram_rank","gram_condition_max","phi_fidelity_min",
                       "tensor_fidelity_min","vacuum_leakage_max","solver_identity_sha256"}
DEPLOYMENT_REQUIRED={"runtime_project_root","source_root","project_toml_sha256",
                     "project_manifest_sha256","kproj_source_sha256"}
TUNED_V={6:-0.8617,7:-0.8717,8:-0.8904,9:-0.915}
CANDIDATE_DEFINITION=("density_squared:StoreComps(density'*density):L1\n"
                      "symplectic_pair_squared:StoreComps(pairing'*pairing):L1")

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""): h.update(block)
    return h.hexdigest()

def one_csv(path:Path)->dict[str,str]:
    with path.open(encoding="utf-8",newline="") as stream:
        rows=list(csv.DictReader(stream))
    if len(rows)!=1: raise ValueError(f"expected one CSV row: {path}")
    return rows[0]

def coefficient_rows(path:Path)->list[dict[str,str]]:
    with path.open(encoding="utf-8",newline="") as stream:
        return list(csv.DictReader(stream))

def finite(value)->float:
    result=float(value)
    if not math.isfinite(result): raise ValueError("non-finite numeric contract value")
    return result

def main(argv=None)->int:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("manifest",type=Path)
    p.add_argument("--expected-result-root",type=Path,required=True)
    p.add_argument("--expected-threads",type=int)
    p.add_argument("--expected-source-commit")
    p.add_argument("--expected-runtime-project-root",type=Path)
    p.add_argument("--expected-source-root",type=Path)
    p.add_argument("--worker",type=Path)
    p.add_argument("--check-deployment",action="store_true")
    a=p.parse_args(argv)
    try:
        with a.manifest.open("rb") as f: m=tomllib.load(f)
        if set(m)!=REQUIRED: raise ValueError("top-level schema mismatch")
        if m["protocol_id"]!="dqcp-vst-blind-comparison/v1" or m["model_id"]!="so5_dqcp_sp4_half_filled": raise ValueError("protocol/model mismatch")
        n=int(m["nm"])
        if n not in range(6,10) or m["endpoint_pair"] not in {"F_01_02","V_07_08"}: raise ValueError("N/endpoint mismatch")
        if not HEX40.fullmatch(m["source_commit"]): raise ValueError("bad source commit")
        if a.expected_source_commit is not None and m["source_commit"]!=a.expected_source_commit: raise ValueError("source commit mismatch")
        if finite(m["u0"])!=1.0 or finite(m["v0"])!=TUNED_V[n]: raise ValueError("coupling mismatch")
        for key in ("source_tree_sha256","operator_contract_sha256","generator_contract_sha256"):
            if not HEX64.fullmatch(m[key]): raise ValueError(f"bad {key}")
        tree=Path(m["source_tree_manifest"])
        if not tree.is_file() or sha(tree)!=m["source_tree_sha256"]: raise ValueError("source tree manifest mismatch")
        if Path(m["result_root"]).resolve()!=a.expected_result_root.resolve() or a.expected_result_root.exists(): raise ValueError("result root mismatch/existing")
        solver=m["solver"]
        if set(solver)!={"source_nstates","target_nstates","nested_target_nstates","eig_tol","ncv","threads"}: raise ValueError("solver schema mismatch")
        if (int(solver["source_nstates"]),int(solver["target_nstates"]),int(solver["nested_target_nstates"]),
            finite(solver["eig_tol"]),int(solver["ncv"]))!=(24,36,24,1e-10,80): raise ValueError("noncanonical solver values")
        if int(solver["threads"])!=(8 if n==9 else 4): raise ValueError("noncanonical solver threads")
        if a.expected_threads is not None and int(solver["threads"])!=a.expected_threads: raise ValueError("manifest/Slurm thread mismatch")
        g=m["generator"]
        if set(g)!=GENERATOR_REQUIRED: raise ValueError("generator schema mismatch")
        if g["component_names"]!=["density_squared","symplectic_pair_squared"] or len(g["coefficients"])!=2: raise ValueError("generator component mismatch")
        if [finite(x) for x in g["thresholds"]]!=[0.2,0.25,0.3]: raise ValueError("generator threshold mismatch")
        if not HEX64.fullmatch(g["candidate_definition_sha256"]) or g["candidate_definition_sha256"]!=hashlib.sha256(CANDIDATE_DEFINITION.encode()).hexdigest(): raise ValueError("candidate definition mismatch")
        if finite(g["alpha"])<=0 or g["calibration_semantics"]!="fixed_source_csv_coefficients; target-blind": raise ValueError("generator calibration mismatch")
        for key in ("source_csv","source_summary_csv"):
            path=Path(g[key]); digest=g[key+"_sha256"]
            if not HEX64.fullmatch(digest) or not path.is_file() or sha(path)!=digest: raise ValueError(f"generator {key} mismatch")
        rows=coefficient_rows(Path(g["source_csv"]))
        if len(rows)!=2 or [row.get("candidate_name") for row in rows]!=g["component_names"]: raise ValueError("generator coefficient CSV schema/content mismatch")
        coefficient_tokens=[row["fitted_coefficient"] for row in rows]
        if any(abs(finite(token)-finite(value))>1e-12 for token,value in zip(coefficient_tokens,g["coefficients"])): raise ValueError("generator coefficients differ from CSV")
        summary=one_csv(Path(g["source_summary_csv"]))
        if int(summary["nm"])!=n or abs(finite(summary["alpha_current"])-finite(g["alpha"]))>1e-12: raise ValueError("generator summary N/alpha mismatch")
        gates=g["source_gates"]
        if set(gates)!=SOURCE_GATES_REQUIRED: raise ValueError("generator source-gate schema mismatch")
        if gates["accepted"] is not True or int(gates["gram_rank"])<2: raise ValueError("generator source gate rejected")
        if any(str(summary[key]).lower()!="true" for key in ("generator_fit_accepted","generator_holdout_gate","generator_nonregression_gate","generator_condition_gate")): raise ValueError("generator summary gate rejected")
        if int(summary["generator_fit_rank"])<int(gates["gram_rank"]): raise ValueError("generator rank regressed")
        if finite(summary["generator_fit_condition"])>finite(gates["gram_condition_max"]): raise ValueError("generator condition gate failed")
        if finite(summary["fidelity_phi_improved"])<finite(gates["phi_fidelity_min"]): raise ValueError("generator phi holdout failed")
        if finite(summary["fidelity_t_improved"])<finite(gates["tensor_fidelity_min"]): raise ValueError("generator tensor holdout failed")
        if finite(summary["vacuum_leakage_selected"])>finite(gates["vacuum_leakage_max"]): raise ValueError("generator vacuum leakage failed")
        identity=(f"source_nstates={solver['source_nstates']};target_nstates={solver['target_nstates']};"
                  f"nested_target_nstates={solver['nested_target_nstates']};eig_tol=1e-10;ncv={solver['ncv']};"
                  f"threads={solver['threads']};endpoint_pair={m['endpoint_pair']}")
        if not HEX64.fullmatch(gates["solver_identity_sha256"]) or hashlib.sha256(identity.encode()).hexdigest()!=gates["solver_identity_sha256"]: raise ValueError("solver identity mismatch")
        generator_identity=(f"coefficients={','.join(coefficient_tokens)};source={g['source_csv_sha256']};"
                            f"summary={g['source_summary_csv_sha256']};candidate={g['candidate_definition_sha256']};"
                            f"alpha={summary['alpha_current']}")
        if hashlib.sha256(generator_identity.encode()).hexdigest()!=m["generator_contract_sha256"]: raise ValueError("generator contract digest mismatch")
        d=m["deployment"]
        if set(d)!=DEPLOYMENT_REQUIRED: raise ValueError("deployment schema mismatch")
        for key in ("project_toml_sha256","project_manifest_sha256","kproj_source_sha256"):
            if not HEX64.fullmatch(d[key]): raise ValueError(f"bad deployment {key}")
        if a.check_deployment:
            if None in (a.expected_runtime_project_root,a.expected_source_root,a.worker): raise ValueError("deployment check requires runtime/source/worker paths")
            runtime=Path(d["runtime_project_root"]); source_root=Path(d["source_root"])
            if runtime.resolve()!=a.expected_runtime_project_root.resolve() or source_root.resolve()!=a.expected_source_root.resolve(): raise ValueError("deployment root mismatch")
            actual={"project_toml_sha256":runtime/"Project.toml","project_manifest_sha256":runtime/"Manifest.toml",
                    "kproj_source_sha256":source_root/"dqcp_k_projection"/"dqcp_k_projection.jl"}
            for key,path in actual.items():
                if not path.is_file() or sha(path)!=d[key]: raise ValueError(f"deployed file mismatch: {key}")
            if not a.worker.is_file() or sha(a.worker)!=m["operator_contract_sha256"]: raise ValueError("deployed worker/operator contract mismatch")
    except (OSError,ValueError,tomllib.TOMLDecodeError) as e:
        print(f"ERROR: {e}");return 2
    return 0

if __name__=="__main__": raise SystemExit(main())
