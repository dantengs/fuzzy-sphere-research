#!/usr/bin/env python3
"""Descriptive KK counts plus an assignment-free exact-(rep,spin) Lambda19 ledger."""
from __future__ import annotations
import argparse,csv,hashlib,math
from collections import Counter,defaultdict
from pathlib import Path

SCHEMA="dqcp-full-spectrum-kk-postprocess/v1"

def read(path):
    with path.open(newline="",encoding="utf-8") as f: result=list(csv.DictReader(f))
    if not result:raise ValueError(f"empty table: {path}")
    return result

def write(path,data):
    if path.exists() or not data:raise ValueError(f"refuse existing/empty output: {path}")
    with path.open("x",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
    return h.hexdigest()

def marker(path):
    result={}
    for line in path.read_text(encoding="ascii").splitlines():
        key,sep,value=line.partition("=")
        if not sep or key in result:raise ValueError("malformed validation marker")
        result[key]=value
    return result

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--merge-dir",type=Path,required=True)
    ap.add_argument("--lambda19-roots",type=Path,required=True)
    ap.add_argument("--lambda19-raw57",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    validated,success,merge_manifest=(a.merge_dir/"VALIDATED",a.merge_dir/"SUCCESS",a.merge_dir/"sha256.txt")
    if validated.read_bytes()!=success.read_bytes():raise ValueError("merged VALIDATED/SUCCESS mismatch")
    status=marker(success)
    if status.get("status")!="PASS" or status.get("manifest_sha256")!=sha(merge_manifest):
        raise ValueError("merged validation marker is not bound")
    coverage_path=a.merge_dir/"coverage_disposition.csv"
    coverage=read(coverage_path);root_rows=read(a.lambda19_roots);raw57=read(a.lambda19_raw57)
    if len(raw57)!=57 or sum(row["comparison_eligible"]=="True" for row in raw57)!=43:
        raise ValueError("Lambda19 raw57 must retain exactly 43 eligible and 14 excluded roots")
    roots=defaultdict(list);root_identities=set()
    for row in root_rows:
        identity=(row["representation"],int(row["spin"]),float(row["delta"]),float(row["lambda_eff"]))
        if identity in root_identities or not all(math.isfinite(value) for value in identity[2:]):
            raise ValueError("duplicate/nonfinite Lambda19 root")
        root_identities.add(identity);roots[identity[:2]].append(row)
    for value in roots.values():value.sort(key=lambda row:float(row["delta"]))
    eligible_raw=[row for row in raw57 if row["comparison_eligible"]=="True"]
    if any(sum(row["canonical_representation"]==root["representation"] and
               int(row["spin"])==int(root["spin"]) and abs(float(row["delta"])-float(root["delta"]))<=1e-9 and
               abs(float(row["lambda_eff"])-float(root["lambda_eff"]))<=1e-9 for row in eligible_raw)!=1
           for root in root_rows):
        raise ValueError("filtered43 roots are not exactly traceable to raw57")
    counts=Counter((int(r["nm"]),r["classification"],r["parity"]) for r in coverage
                   if float(r["delta"])<=5.5 and int(r["spin"])<=4)
    output=[{"schema_version":SCHEMA,"nm":nm,"classification":label,
             "parity":parity,"count":count,"bootstrap_comparison_scope":str(parity=="+").lower()}
            for (nm,label,parity),count in sorted(counts.items())]
    comparisons=[]
    for row in coverage:
        if float(row["delta"])>5.5:continue
        comparable=row["parity"]=="+" and int(row["spin"])<=4
        candidates=roots.get((row["so5_rep"],int(row["spin"])),[]) if comparable else []
        disposition=("not_comparable_particle_hole_minus" if row["parity"]=="-" else
                     "no_lambda19_root_spin_gt4" if int(row["spin"])>4 else
                     "unavailable_exact_rep_spin" if not candidates else
                     "available_single_root_unordered" if len(candidates)==1 else
                     "available_multi_root_unordered")
        comparisons.append({"schema_version":SCHEMA,"model_id":row["model_id"],"nm":row["nm"],
            "target_id":row["target_id"],"delta":row["delta"],"so5_rep":row["so5_rep"],
            "spin":row["spin"],"parity":row["parity"],"kk_classification":row["classification"],
            "lambda19_comparable":str(comparable).lower(),"lambda19_root_count":len(candidates),
            "lambda19_root_deltas":";".join(candidate["delta"] for candidate in candidates),
            "lambda19_root_lambda_eff":";".join(candidate["lambda_eff"] for candidate in candidates),
            "comparison_disposition":disposition,
            "assignment_policy":"exact_rep_spin_candidates_only_no_identity_assignment"})
    comparison_path=a.merge_dir/"lambda19_exact_rep_spin_comparison.csv"
    raw57_path=a.merge_dir/"lambda19_raw57_disposition.csv"
    provenance_path=a.merge_dir/"postprocess_provenance.csv"
    post_manifest=a.merge_dir/"postprocess_sha256.txt";post_marker=a.merge_dir/"POSTPROCESSED"
    if any(path.exists() for path in (a.out,comparison_path,raw57_path,provenance_path,post_manifest,post_marker)):
        raise ValueError("refuse postprocess publication overwrite")
    write(a.out,output);write(comparison_path,comparisons);write(raw57_path,raw57)
    write(provenance_path,[{"schema_version":SCHEMA,"role":"merged_coverage","path":str(coverage_path.resolve()),
        "sha256":sha(coverage_path)},{"schema_version":SCHEMA,"role":"lambda19_roots",
        "path":str(a.lambda19_roots.resolve()),"sha256":sha(a.lambda19_roots)},
        {"schema_version":SCHEMA,"role":"lambda19_raw57","path":str(a.lambda19_raw57.resolve()),
         "sha256":sha(a.lambda19_raw57)},
        {"schema_version":SCHEMA,"role":"validated_merge_manifest","path":str(merge_manifest.resolve()),
         "sha256":sha(merge_manifest)}])
    names=[a.out.name,comparison_path.name,raw57_path.name,provenance_path.name]
    post_manifest.write_text("".join(f"{sha(a.merge_dir/name)}  {name}\n" for name in names),encoding="ascii")
    post_marker.write_text(f"status=PASS\nmerge_manifest_sha256={sha(merge_manifest)}\npostprocess_manifest_sha256={sha(post_manifest)}\n",encoding="ascii")
    print(f"status=PASS count_rows={len(output)} comparison_rows={len(comparisons)}")
if __name__=="__main__":main()
