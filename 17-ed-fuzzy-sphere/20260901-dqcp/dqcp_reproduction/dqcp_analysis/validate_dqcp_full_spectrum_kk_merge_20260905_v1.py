#!/usr/bin/env python3
"""Independent fail-closed validation and publication of the merged ledger."""
from __future__ import annotations
import argparse, csv, hashlib, math
from pathlib import Path

REQUIRED = ("coverage_disposition.csv", "channel_diagnostics.csv", "k2_modes.csv",
            "existing_171_classified_snapshot.csv", "old_vs_new_kk_comparison.csv",
            "merge_summary.csv", "merge_provenance.csv")

def read(path):
    with path.open(newline="",encoding="utf-8") as handle: result=list(csv.DictReader(handle))
    if not result: raise ValueError(f"empty {path}")
    return result

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""): h.update(block)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--merge-dir",type=Path,required=True); ap.add_argument("--publish",action="store_true")
    a=ap.parse_args(); root=a.merge_dir
    tables={name:read(root/name) for name in REQUIRED}
    coverage=tables["coverage_disposition.csv"]
    keys=[(int(r["nm"]),r["target_id"]) for r in coverage]
    if len(keys)!=len(set(keys)): raise ValueError("duplicate coverage target")
    for r in coverage:
        if r["model_id"]!="so5_dqcp_sp4_half_filled" or not math.isfinite(float(r["delta"])): raise ValueError("coverage identity/numeric failure")
        in_scope=float(r["delta"])<=5.5 and int(r["spin"])<=4
        if in_scope and r["evidence_source"]=="none": raise ValueError("missing saved-window KK evidence")
        if r["bootstrap_comparable"] != str(in_scope and r["parity"]=="+").lower(): raise ValueError("bootstrap parity filter mismatch")
        if in_scope and any(r[name] not in {"true","false"} for name in
                            ("threshold_sensitive","eigensolver_cutoff_sensitive","cutoff_sensitive")):
            raise ValueError("merged cutoff-sensitivity decomposition missing")
        if in_scope and (r["cutoff_sensitive"]=="true") != (
                r["threshold_sensitive"]=="true" or r["eigensolver_cutoff_sensitive"]=="true"):
            raise ValueError("merged cutoff-sensitivity decomposition mismatch")
    if len(tables["existing_171_classified_snapshot.csv"])!=171: raise ValueError("canonical 171-row snapshot mismatch")
    official=[r for r in coverage if r["record_id"]]
    if len(official)!=171 or len({r["record_id"] for r in official})!=171:
        raise ValueError("canonical record_id mapping is not exact one-to-one")
    comparisons=tables["old_vs_new_kk_comparison.csv"]
    if len(comparisons)!=171 or {r["record_id"] for r in comparisons}!={r["record_id"] for r in official}:
        raise ValueError("old/new KK comparison coverage mismatch")
    if any(r["classification_changed"] not in {"true","false"} or any(
            not math.isfinite(float(r[name])) or float(r[name])<0 for name in
            ("raw_k2_abs_difference","weight_t0p10_abs_difference","weight_t0p25_abs_difference","weight_t0p50_abs_difference"))
            for r in comparisons):
        raise ValueError("old/new KK comparison numerical gate failed")
    channels={(int(r["nm"]),r["channel_id"]) for r in tables["channel_diagnostics.csv"]}
    if any(r["evidence_source"]!="none" and (int(r["nm"]),r["evidence_channel_id"]) not in channels for r in coverage):
        raise ValueError("coverage channel absent from diagnostics")
    summaries=tables["merge_summary.csv"]
    if {int(r["nm"]) for r in summaries}!={6,7,8,9,10} or any(r["status"]!="PASS" for r in summaries): raise ValueError("N6-10 merge summary incomplete")
    provenance=tables["merge_provenance.csv"]
    allowed={"run_index","plan_artifact","shard_manifest","shard_success",
             "existing_validated_artifact","existing_171_classified"}
    identities=[(r["role"],r["nm"],r["shard_id"],r["path"]) for r in provenance]
    if len(identities)!=len(set(identities)) or any(
            r["schema_version"]!="dqcp-full-spectrum-kk-merge-provenance/v1" or r["role"] not in allowed
            for r in provenance): raise ValueError("merge provenance identity/role failure")
    if any(sha(Path(r["path"]))!=r["sha256"] for r in provenance): raise ValueError("merge provenance hash mismatch")
    if sum(r["role"]=="plan_artifact" for r in provenance)!=30 or \
            {(int(r["nm"]),r["shard_id"]) for r in provenance if r["role"]=="shard_manifest"} != \
            {(nm,f"n{nm}_pair_{i:02d}_{i+1:02d}") for nm in range(6,11) for i in range(1,20,2)} or \
            {(int(r["nm"]),r["shard_id"]) for r in provenance if r["role"]=="shard_success"} != \
            {(nm,f"n{nm}_pair_{i:02d}_{i+1:02d}") for nm in range(6,11) for i in range(1,20,2)}:
        raise ValueError("merge provenance source coverage mismatch")
    if a.publish:
        manifest=root/"sha256.txt"; marker=root/"VALIDATED"
        if manifest.exists() or marker.exists(): raise ValueError("refuse validation overwrite")
        manifest.write_text("".join(f"{sha(root/name)}  {name}\n" for name in REQUIRED),encoding="ascii")
        marker.write_text(f"status=PASS\nmanifest_sha256={sha(manifest)}\n",encoding="ascii")
    print(f"status=PASS rows={len(coverage)} channels={len(channels)}")
if __name__=="__main__": main()
