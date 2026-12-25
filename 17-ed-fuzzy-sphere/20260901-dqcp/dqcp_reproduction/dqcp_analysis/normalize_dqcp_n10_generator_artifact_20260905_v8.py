#!/usr/bin/env python3
"""Normalize the validated legacy N10 generator metadata without changing its coefficients."""
from __future__ import annotations
import argparse
import csv
import hashlib
import os
import shutil
import tempfile
from pathlib import Path

MODEL="so5_dqcp_sp4_half_filled"

def sha256(path: Path) -> str:
    digest=hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda:handle.read(1024*1024),b""): digest.update(block)
    return digest.hexdigest()

def truth(value: str) -> bool: return value.lower()=="true"

def main() -> None:
    parser=argparse.ArgumentParser(); parser.add_argument("--source",type=Path,required=True); parser.add_argument("--outdir",type=Path,required=True)
    args=parser.parse_args(); source=args.source.resolve(); out=args.outdir.resolve()
    if out.exists() or out.is_symlink(): raise ValueError("refuse existing normalized artifact")
    summary_path=source/"summary.csv"; coefficients=source/"generator_coefficients.csv"
    if any(not p.is_file() or p.is_symlink() for p in (summary_path,coefficients)): raise ValueError("invalid source generator files")
    with summary_path.open(newline="",encoding="utf-8") as handle: rows=list(csv.DictReader(handle))
    if len(rows)!=1: raise ValueError("source summary must contain one row")
    row=rows[0]
    if row.get("model_id")!=MODEL or row.get("nm")!="10" or row.get("nf")!="4" or row.get("ne")!="20" or \
            float(row.get("u0","nan"))!=1.0 or float(row.get("v0","nan"))!=-0.9437 or \
            row.get("status")!="dqcp_cached_generator_and_projection_validated":
        raise ValueError("legacy N10 generator identity/status mismatch")
    for name in ("generator_fit_accepted","generator_holdout_gate","generator_nonregression_gate","generator_condition_gate"):
        if not truth(row.get(name,"false")): raise ValueError(f"legacy generator gate failed: {name}")
    threshold=float(row["k2_threshold"])
    if threshold!=0.25 or float(row["max_h_residual"])>5e-7: raise ValueError("legacy numerical gate failed")
    for family in ("singlet","vector","tensor"):
        if float(row[f"closure_margin_{family}"])<=0 or float(row[f"k2_{family}_kept_max"])>threshold or \
                float(row[f"k2_{family}_discarded_min"])<=threshold:
            raise ValueError(f"legacy K2 gap/closure gate failed: {family}")
        row[f"k2_{family}_accepted"]="true"
    row["selected_generator"]="fitted_dqcp_generator"
    out.parent.mkdir(parents=True,exist_ok=True)
    staging=Path(tempfile.mkdtemp(prefix=f".{out.name}.tmp-",dir=out.parent))
    try:
        normalized=staging/"summary.csv"
        with normalized.open("x",newline="",encoding="utf-8") as handle:
            writer=csv.DictWriter(handle,fieldnames=list(row)); writer.writeheader(); writer.writerow(row)
        shutil.copyfile(coefficients,staging/"generator_coefficients.csv")
        provenance=[{"schema_version":"dqcp-generator-normalization/v8","model_id":MODEL,"nm":10,
            "source_summary_path":str(summary_path),"source_summary_sha256":sha256(summary_path),
            "source_coefficients_path":str(coefficients),"source_coefficients_sha256":sha256(coefficients),
            "normalization":"added selected_generator and three accepted flags only after legacy gap/closure gates",
            "status":"PASS_NO_COEFFICIENT_CHANGE"}]
        with (staging/"provenance.csv").open("x",newline="",encoding="utf-8") as handle:
            writer=csv.DictWriter(handle,fieldnames=list(provenance[0])); writer.writeheader(); writer.writerows(provenance)
        files=("summary.csv","generator_coefficients.csv","provenance.csv")
        with (staging/"sha256.txt").open("x",encoding="ascii") as handle:
            for name in files: handle.write(f"{sha256(staging/name)}  {name}\n")
        (staging/"SUCCESS").write_text(f"status=PASS\nmanifest_sha256={sha256(staging/'sha256.txt')}\n",encoding="ascii")
        os.rename(staging,out)
    finally:
        if staging.exists(): shutil.rmtree(staging)
    print(f"status=PASS out={out} coefficients_unchanged=true")

if __name__=="__main__": main()
