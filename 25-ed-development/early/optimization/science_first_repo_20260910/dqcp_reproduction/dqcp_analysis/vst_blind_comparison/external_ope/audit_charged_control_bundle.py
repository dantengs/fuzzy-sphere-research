#!/usr/bin/env python3
"""Offline, blind-safe acceptance audit for a charged F/V control bundle."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import tarfile
import tomllib
from pathlib import Path, PurePosixPath

import build_charged_fg_controls as build


PAIRS=("F_01_02","V_07_08")
WORKER="dqcp_reproduction/dqcp_analysis/vst_blind_comparison/external_ope/charged_fg_minimal_worker.jl"
KPROJ="dqcp_reproduction/dqcp_k_projection/dqcp_k_projection.jl"


def sha256(path:Path)->str:
    digest=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1<<20),b""):
            digest.update(block)
    return digest.hexdigest()


def rows(path:Path)->list[dict[str,str]]:
    with path.open(encoding="utf-8",newline="") as stream:return list(csv.DictReader(stream))


def receipt(path:Path)->dict[str,str]:
    values={}
    for line in path.read_text(encoding="utf-8").splitlines():
        key,value=line.split("=",1)
        if key in values:raise ValueError("duplicate build receipt key")
        values[key]=value
    return values


def manifest_names()->set[str]:
    return {f"manifests/n{n}_{pair.lower()}.toml" for n in range(6,10) for pair in PAIRS}


def expected_bundle_files()->set[str]:
    inputs={f"inputs/n{n}/{name}" for n in range(6,9) for name in ("generator_coefficients.csv","summary.csv")}
    return {"BUILD_RECEIPT.txt","bundle_manifest.csv","source.tar","source_tree_manifest.csv"}|inputs|manifest_names()


def git_blob(repo:Path,commit:str,path:str)->bytes:
    return subprocess.check_output(["git","show",f"{commit}:{path}"],cwd=repo)


def audit(repo:Path,bundle:Path,source_commit:str,control_root:str,result_root:str)->dict:
    actual={path.relative_to(bundle).as_posix() for path in bundle.rglob("*") if path.is_file()}
    if actual!=expected_bundle_files():raise ValueError("bundle exact file-set mismatch")
    build_receipt=receipt(bundle/"BUILD_RECEIPT.txt")
    if build_receipt.get("source_commit")!=source_commit:raise ValueError("receipt source commit mismatch")
    if build_receipt.get("source_tar_sha256")!=sha256(bundle/"source.tar"):raise ValueError("source tar receipt mismatch")
    if build_receipt.get("source_tree_manifest_sha256")!=sha256(bundle/"source_tree_manifest.csv"):raise ValueError("source tree receipt mismatch")
    if build_receipt.get("bundle_manifest_sha256")!=sha256(bundle/"bundle_manifest.csv"):raise ValueError("bundle manifest receipt mismatch")
    if build_receipt.get("archive_scope")!=';'.join(build.ARCHIVE_PATHS):raise ValueError("archive scope mismatch")
    if build_receipt.get("external_dependency_n9_root")!=build.N9_ROOT:raise ValueError("N9 external dependency root mismatch")
    package_rows=rows(bundle/"bundle_manifest.csv")
    listed={row["path"]:row["sha256"] for row in package_rows}
    if len(listed)!=len(package_rows) or set(listed)!=(actual-{"BUILD_RECEIPT.txt","bundle_manifest.csv"}):raise ValueError("bundle payload manifest set mismatch")
    if int(build_receipt.get("bundle_payload_count","-1"))!=len(package_rows):raise ValueError("bundle payload count mismatch")
    if any(sha256(bundle/path)!=digest for path,digest in listed.items()):raise ValueError("bundle payload digest mismatch")
    tree_rows=rows(bundle/"source_tree_manifest.csv")
    tree={row["path"]:row["sha256"] for row in tree_rows}
    if len(tree)!=len(tree_rows) or list(tree)!=sorted(tree):raise ValueError("source tree manifest duplicate/order mismatch")
    archive={}
    with tarfile.open(bundle/"source.tar","r") as stream:
        for member in stream.getmembers():
            path=PurePosixPath(member.name)
            if path.is_absolute() or ".." in path.parts or member.issym() or member.islnk():raise ValueError("unsafe archive member")
            if member.isfile():archive[member.name]=hashlib.sha256(stream.extractfile(member).read()).hexdigest()
    if archive!=tree:raise ValueError("source archive/tree manifest mismatch")
    if int(build_receipt.get("archive_member_count","-1"))!=len(archive):raise ValueError("archive member count mismatch")
    for path,digest in archive.items():
        if hashlib.sha256(git_blob(repo,source_commit,path)).hexdigest()!=digest:raise ValueError(f"archive/git blob mismatch: {path}")
    for n in range(6,10):
        for pair in PAIRS:
            path=bundle/"manifests"/f"n{n}_{pair.lower()}.toml"
            with path.open("rb") as stream:m=tomllib.load(stream)
            if m["source_commit"]!=source_commit or int(m["nm"])!=n or m["endpoint_pair"]!=pair:raise ValueError("manifest identity mismatch")
            if m["source_tree_sha256"]!=sha256(bundle/"source_tree_manifest.csv"):raise ValueError("manifest source-tree mismatch")
            if m["operator_contract_sha256"]!=archive[WORKER] or m["deployment"]["kproj_source_sha256"]!=archive[KPROJ]:raise ValueError("manifest code digest mismatch")
            if m["source_tree_manifest"]!=f"{control_root}/source_tree_manifest.csv":raise ValueError("manifest control-root mismatch")
            if m["deployment"]["source_root"]!=f"{control_root}/source/dqcp_reproduction":raise ValueError("manifest source-root mismatch")
            if m["result_root"]!=f"{result_root}/charged/n{n}_{pair.lower()}":raise ValueError("manifest result-root mismatch")
            generator=m["generator"]
            if n<9:
                coeff_path=bundle/"inputs"/f"n{n}"/"generator_coefficients.csv"
                summary_path=bundle/"inputs"/f"n{n}"/"summary.csv"
                if generator["source_csv"]!=f"{control_root}/inputs/n{n}/generator_coefficients.csv" or generator["source_summary_csv"]!=f"{control_root}/inputs/n{n}/summary.csv":raise ValueError("manifest bundled input path mismatch")
            else:
                coeff_path=summary_path=None
                if generator["source_csv"]!=f"{build.N9_ROOT}/generator_coefficients.csv" or generator["source_summary_csv"]!=f"{build.N9_ROOT}/summary.csv":raise ValueError("manifest N9 dependency path mismatch")
                if generator["source_csv_sha256"]!=build.N9_HASH["generator_coefficients.csv"] or generator["source_summary_csv_sha256"]!=build.N9_HASH["summary.csv"]:raise ValueError("manifest N9 dependency digest mismatch")
            if coeff_path is not None:
                coefficient_rows=rows(coeff_path);summary_rows=rows(summary_path)
                if len(coefficient_rows)!=2 or len(summary_rows)!=1:raise ValueError("bundled generator row-count mismatch")
                if sha256(coeff_path)!=generator["source_csv_sha256"] or sha256(summary_path)!=generator["source_summary_csv_sha256"]:raise ValueError("bundled generator digest mismatch")
                coefficient_tokens=[row["fitted_coefficient"] for row in coefficient_rows];alpha=summary_rows[0]["alpha_current"]
                identity=(f"coefficients={','.join(coefficient_tokens)};source={generator['source_csv_sha256']};"
                          f"summary={generator['source_summary_csv_sha256']};candidate={generator['candidate_definition_sha256']};alpha={alpha}")
                if hashlib.sha256(identity.encode()).hexdigest()!=m["generator_contract_sha256"]:raise ValueError("generator contract replay mismatch")
    worker=git_blob(repo,source_commit,WORKER).decode("utf-8")
    for token in ("executing worker differs from operator contract","Project.toml digest mismatch",
                  "K-projection source digest mismatch","Julia thread count differs from frozen solver threads","provenance.csv"):
        if token not in worker:raise ValueError(f"worker fail-closed token missing: {token}")
    pilot=git_blob(repo,source_commit,"dqcp_reproduction/dqcp_analysis/vst_blind_comparison/external_ope/clusterseu_charged_fg_pilot.slurm.sh").decode("utf-8")
    for token in ("--check-deployment","charged_fg_manifest_preflight.jl","memory.swap.peak","set -o noclobber","--allocated-mem-bytes","--allocated-time-seconds"):
        if token not in pilot:raise ValueError(f"pilot fail-closed token missing: {token}")
    return {"status":"PASS","source_commit":source_commit,"bundle_file_count":len(actual),
            "archive_member_count":len(archive),"git_blob_matches":len(archive),"manifest_count":8,
            "bundled_generator_pairs":6,"external_n9_dependency":"HASH_LOCKED_NOT_LOCALLY_REPLAYED"}


def main(argv=None)->int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root",type=Path,required=True);parser.add_argument("--bundle-root",type=Path,required=True)
    parser.add_argument("--source-commit",required=True);parser.add_argument("--remote-control-root",required=True);parser.add_argument("--remote-result-root",required=True)
    args=parser.parse_args(argv)
    try:payload=audit(args.repo_root,args.bundle_root,args.source_commit,args.remote_control_root.rstrip('/'),args.remote_result_root.rstrip('/'))
    except (OSError,KeyError,ValueError,subprocess.CalledProcessError,tarfile.TarError,tomllib.TOMLDecodeError) as error:
        print(json.dumps({"status":"FAIL","error":str(error)},sort_keys=True));return 2
    print(json.dumps(payload,indent=2,sort_keys=True));return 0


if __name__=="__main__":raise SystemExit(main())
