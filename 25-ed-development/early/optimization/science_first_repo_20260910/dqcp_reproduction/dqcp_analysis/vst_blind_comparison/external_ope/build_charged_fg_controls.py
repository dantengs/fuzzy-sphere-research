#!/usr/bin/env python3
"""Build an immutable source archive and N6--N9 charged F/V task manifests."""
from __future__ import annotations
import argparse, csv, hashlib, io, shutil, subprocess, tarfile
from pathlib import Path

RUNTIME="/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project"
PROJECT_SHA="906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514"
MANIFEST_SHA="228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d"
V={6:-0.8617,7:-0.8717,8:-0.8904,9:-0.915}
N9_ROOT="/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_kk_n9_projected_ope"
N9_HASH={"generator_coefficients.csv":"7ece977e6e37aaeaf2373e52b4026158f741c241eb2f6be5c4199f06c51f2520",
         "summary.csv":"7a4542c191c215230120600672151db3f8bd6f387d102f29ece90ba5c9e5c711"}
ARCHIVE_PATHS=(
    "dqcp_reproduction/Manifest.toml",
    "dqcp_reproduction/Project.toml",
    "dqcp_reproduction/dqcp_analysis/vst_blind_comparison/external_ope",
    "dqcp_reproduction/dqcp_k_projection/dqcp_k_projection.jl",
)

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def q(value)->str:return '"'+str(value).replace('\\','/').replace('"','\\"')+'"'

def archive(repo:Path,commit:str,out:Path)->dict[str,str]:
    # Git for Windows can otherwise apply the global core.autocrlf setting to
    # archive members, yielding CRLF Slurm scripts even when the committed
    # blobs are LF.  The deployment archive must preserve committed bytes.
    subprocess.run(["git","-c","core.autocrlf=false","archive","--format=tar","-o",str(out),commit,*ARCHIVE_PATHS],cwd=repo,check=True)
    hashes={}
    with tarfile.open(out,"r") as tf:
        for member in tf.getmembers():
            if member.isfile():hashes[member.name]=hashlib.sha256(tf.extractfile(member).read()).hexdigest()
    return hashes

def read_one(path:Path)->dict[str,str]:
    with path.open(encoding="utf-8",newline="") as f:
        rows=list(csv.DictReader(f))
    if len(rows)!=1:raise ValueError(f"expected one row: {path}")
    return rows[0]

def coefficient_rows(path:Path)->list[dict[str,str]]:
    with path.open(encoding="utf-8",newline="") as f:return list(csv.DictReader(f))

def task_text(n:int,pair:str,commit:str,control:str,result:str,tree_sha:str,worker_sha:str,
              kproj_sha:str,generator_csv:str,generator_sha:str,summary_csv:str,summary_sha:str,
              summary:dict[str,str],coeff:list[str])->str:
    threads=8 if n==9 else 4
    source_n,target_n,nested_n,ncv=24,36,24,80
    identity=f"source_nstates={source_n};target_nstates={target_n};nested_target_nstates={nested_n};eig_tol=1e-10;ncv={ncv};threads={threads};endpoint_pair={pair}"
    solver_sha=hashlib.sha256(identity.encode()).hexdigest()
    if len(coeff)!=2: raise ValueError("exactly two generator coefficients are required")
    candidate_definition="density_squared:StoreComps(density'*density):L1\nsymplectic_pair_squared:StoreComps(pairing'*pairing):L1"
    candidate_sha=hashlib.sha256(candidate_definition.encode()).hexdigest()
    generator_identity=(f"coefficients={','.join(coeff)};source={generator_sha};summary={summary_sha};"
                        f"candidate={candidate_sha};alpha={summary['alpha_current']}")
    generator_contract_sha=hashlib.sha256(generator_identity.encode()).hexdigest()
    root=f"{result}/charged/n{n}_{pair.lower()}"
    lines=[
        'protocol_id = "dqcp-vst-blind-comparison/v1"','model_id = "so5_dqcp_sp4_half_filled"',f"nm = {n}",
        f"source_commit = {q(commit)}",f"source_tree_sha256 = {q(tree_sha)}",f"source_tree_manifest = {q(control+'/source_tree_manifest.csv')}",
        f"operator_contract_sha256 = {q(worker_sha)}",f"generator_contract_sha256 = {q(generator_contract_sha)}",f"result_root = {q(root)}",f"endpoint_pair = {q(pair)}","u0 = 1.0",f"v0 = {V[n]}","",
        "[solver]",f"source_nstates = {source_n}",f"target_nstates = {target_n}",f"nested_target_nstates = {nested_n}","eig_tol = 1e-10",f"ncv = {ncv}",f"threads = {threads}","",
        "[generator]",'component_names = ["density_squared", "symplectic_pair_squared"]',f"coefficients = [{coeff[0]}, {coeff[1]}]",'thresholds = [0.2, 0.25, 0.3]',
        f"source_csv = {q(generator_csv)}",f"source_csv_sha256 = {q(generator_sha)}",f"source_summary_csv = {q(summary_csv)}",f"source_summary_csv_sha256 = {q(summary_sha)}",
        f"candidate_definition_sha256 = {q(candidate_sha)}",f"alpha = {summary['alpha_current']}",'calibration_semantics = "fixed_source_csv_coefficients; target-blind"',"",
        "[generator.source_gates]","accepted = true","gram_rank = 2","gram_condition_max = 100000.0","phi_fidelity_min = 0.9","tensor_fidelity_min = 0.9","vacuum_leakage_max = 0.001",f"solver_identity_sha256 = {q(solver_sha)}","",
        "[deployment]",f"runtime_project_root = {q(RUNTIME)}",f"source_root = {q(control+'/source/dqcp_reproduction')}",f"project_toml_sha256 = {q(PROJECT_SHA)}",f"project_manifest_sha256 = {q(MANIFEST_SHA)}",f"kproj_source_sha256 = {q(kproj_sha)}","",
    ]
    return "\n".join(lines)

def main(argv=None)->int:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--repo-root",type=Path,required=True);p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--source-commit",required=True);p.add_argument("--remote-control-root",required=True);p.add_argument("--remote-result-root",required=True);a=p.parse_args(argv)
    if a.output_dir.exists():raise SystemExit("create-only output exists")
    a.output_dir.mkdir(parents=True);(a.output_dir/"inputs").mkdir();(a.output_dir/"manifests").mkdir()
    archive_path=a.output_dir/"source.tar";hashes=archive(a.repo_root,a.source_commit,archive_path)
    manifest_path=a.output_dir/"source_tree_manifest.csv"
    with manifest_path.open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n");w.writerow(("path","sha256"));w.writerows(sorted(hashes.items()))
    tree_sha=sha(manifest_path)
    worker_member="dqcp_reproduction/dqcp_analysis/vst_blind_comparison/external_ope/charged_fg_minimal_worker.jl"
    worker_sha=hashes[worker_member]
    kproj_sha=hashes["dqcp_reproduction/dqcp_k_projection/dqcp_k_projection.jl"]
    for n in V:
        if n<9:
            local=a.repo_root/f"dqcp_reproduction/dqcp_k_projection/results/nm{n}_projected_ope";dest=a.output_dir/"inputs"/f"n{n}";dest.mkdir()
            for name in ("generator_coefficients.csv","summary.csv"):shutil.copyfile(local/name,dest/name)
            gcsv=f"{a.remote_control_root}/inputs/n{n}/generator_coefficients.csv";gsha=sha(dest/"generator_coefficients.csv")
            scsv=f"{a.remote_control_root}/inputs/n{n}/summary.csv";ssha=sha(dest/"summary.csv");summary=read_one(dest/"summary.csv")
            coeff=[row["fitted_coefficient"] for row in coefficient_rows(dest/"generator_coefficients.csv")]
        else:
            gcsv=f"{N9_ROOT}/generator_coefficients.csv";gsha=N9_HASH["generator_coefficients.csv"]
            scsv=f"{N9_ROOT}/summary.csv";ssha=N9_HASH["summary.csv"]
            summary={"alpha_current":"0.6006003584371041"};coeff=["-601.5045307420786","558.7915024543482"]
        for pair in ("F_01_02","V_07_08"):
            text=task_text(n,pair,a.source_commit,a.remote_control_root,a.remote_result_root,tree_sha,worker_sha,kproj_sha,gcsv,gsha,scsv,ssha,summary,coeff)
            (a.output_dir/"manifests"/f"n{n}_{pair.lower()}.toml").write_text(text,encoding="utf-8",newline="\n")
    package_manifest=a.output_dir/"bundle_manifest.csv"
    package_rows=[]
    for path in sorted((p for p in a.output_dir.rglob("*") if p.is_file()),key=lambda p:p.relative_to(a.output_dir).as_posix()):
        package_rows.append((path.relative_to(a.output_dir).as_posix(),sha(path)))
    with package_manifest.open("x",encoding="utf-8",newline="") as stream:
        writer=csv.writer(stream,lineterminator="\n");writer.writerow(("path","sha256"));writer.writerows(package_rows)
    receipt=(f"source_commit={a.source_commit}\nsource_tar_sha256={sha(archive_path)}\n"
             f"source_tree_manifest_sha256={tree_sha}\nbundle_manifest_sha256={sha(package_manifest)}\n"
             f"archive_format=git-tar\narchive_scope={';'.join(ARCHIVE_PATHS)}\narchive_member_count={len(hashes)}\n"
             f"bundle_payload_count={len(package_rows)}\nexternal_dependency_n9_root={N9_ROOT}\n"
             f"external_dependency_n9_generator_coefficients_sha256={N9_HASH['generator_coefficients.csv']}\n"
             f"external_dependency_n9_summary_sha256={N9_HASH['summary.csv']}\n")
    (a.output_dir/"BUILD_RECEIPT.txt").write_text(receipt,encoding="utf-8",newline="\n")
    return 0

if __name__=="__main__":raise SystemExit(main())
