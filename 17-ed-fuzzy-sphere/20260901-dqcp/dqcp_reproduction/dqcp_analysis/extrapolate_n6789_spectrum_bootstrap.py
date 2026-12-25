"""Build the non-lossy N=6--9 spectrum/continuum/Lambda=19 audit.

This deliberately implements ordinal *hypotheses*, not state identification.
It is an isolated successor to ``compare_new_k_spectrum_bootstrap.py`` and
implements dqcp-n6789-spectrum-extrapolation/v1.0.0.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
CONTRACT = "dqcp-n6789-spectrum-extrapolation/v1.0.0"
ATLAS = HERE / "results" / "so5_ffk_atlas" / "spectrum_levels.csv"
OLD = HERE / "results" / "bootstrap_new_spectrum_compare"
N9RUN = HERE / "local_runs" / "20260902T114400_n9_spectrum_local"
N9NORM = N9RUN / "so5_nm9_spectrum_normalized.csv"
N9RAW = N9RUN / "so5_nm9_full_spectrum_sector_states.csv"
N9VALID = N9RUN / "n9_spectrum_validation.json"
N9MANIFEST = N9RUN / "n9_spectrum_manifest.json"
RAW19 = Path(r"C:\Users\researcher\Documents\SO5DQCP\figure_work\dqcp_vst_lambda19_spectrum_raw.csv")
REP_ORDER = {r: i for i, r in enumerate(("1", "5", "10", "14", "30", "35", "35prime", "55", "81"))}


def read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


def write(path: Path, rows: list[dict[str, Any]], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=fields, extrasaction="raise")
        w.writeheader(); w.writerows(rows)


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest().upper()


def f(v: Any) -> float: return float(v)
def parity(v: Any) -> str: return "+" if int(v) > 0 else "-"
def qkey(r: dict[str, Any]) -> tuple[str, int, str]: return (str(r["so5_rep_canonical"]), int(r["spin"]), str(r["fuzzy_parity"]))
def stable_level(r: dict[str, Any]) -> tuple: return (int(r["norb"]), REP_ORDER.get(str(r["so5_rep_canonical"]), 99), int(r["spin"]), str(r["fuzzy_parity"]), f(r["delta"]), str(r["level_id"]))


def manifest_row(sid: str, role: str, path: Path, rank: int, admitted: bool = True, note: str = "") -> dict[str, Any]:
    rows = read(path) if path.suffix == ".csv" else []
    return {"source_snapshot_id": sid, "source_role": role, "absolute_path": str(path.resolve()),
            "sha256": digest(path), "bytes": path.stat().st_size, "data_rows": len(rows),
            "schema_header": ",".join(rows[0]) if rows else "", "producer_path": str(path),
            "upstream_run_id": "20260902T114400_n9_spectrum_local" if path.parent == N9RUN or path == N9RUN else "",
            "contract_version": CONTRACT, "authority_rank": rank, "admitted": admitted, "note": note}


def n9_status() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    validation = json.loads(N9VALID.read_text(encoding="utf-8"))
    out = []
    for s in validation["sector_audit"]:
        out.append({"n9_run_snapshot_id": "n9_local_20260902T114400", "sector_index": s["sector"],
                    "csv_path": s.get("csv", ""), "json_path": str(N9RUN / f"sector_{s['sector']:02d}.json"),
                    "csv_rows": s.get("row_count", 0), "exit_code": s.get("exit_code", ""), "termination": s.get("termination", ""),
                    "wall_seconds": s.get("wall_seconds", ""), "peak_working_set_gib": s.get("peak_working_set_gib", ""),
                    "max_h_residual": s.get("max_h_residual", ""), "sector_status": s.get("status", ""),
                    "exclusion_reason": "" if s.get("status") == "completed_valid" else ";".join(s.get("errors", []))})
    return out, validation


def validate_spectrum_sources() -> dict[str, Any]:
    """Fail closed on every admission gate that precedes the Lambda=19 read."""
    required = [ATLAS, OLD / "all_level_summary.csv", OLD / "trajectory_hypotheses.csv",
                OLD / "trajectory_memberships.csv", N9RAW, N9NORM, N9VALID, N9MANIFEST]
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        raise ValueError(f"missing authoritative spectrum inputs: {missing}")
    if digest(ATLAS) != "809435FEAD6533F72248E98CE9A5C0B482D4B5FB48D9F9A232EFD115F2339F24":
        raise ValueError("atlas SHA256 does not match contract")
    atlas_all = read(ATLAS)
    atlas_counts = Counter(r["norb"] for r in atlas_all)
    if atlas_counts != Counter({"6": 179, "7": 153, "8": 180, "10": 129}):
        raise ValueError(f"atlas N census mismatch: {atlas_counts}")
    if len({(r["norb"], r["record_id"]) for r in atlas_all}) != 641:
        raise ValueError("atlas stable keys are not unique")
    seeds, oldh, oldm = (read(OLD / name) for name in
                         ("all_level_summary.csv", "trajectory_hypotheses.csv", "trajectory_memberships.csv"))
    if (len(seeds), len(oldh), len(oldm)) != (49, 22, 49):
        raise ValueError("target seed/hypothesis/membership regression mismatch")
    atlas_index = {(r["norb"], r["record_id"]): r for r in atlas_all if r["norb"] in {"6", "7", "8"}}
    for seed in seeds:
        key = (seed["norb"], seed["record_id"])
        if key not in atlas_index:
            raise ValueError(f"target seed has no exact atlas key: {key}")
        source = atlas_index[key]
        if (source["so5_rep"], source["spin"], source["parity"]) != (
                seed["so5_rep_canonical"], seed["spin"], seed["fuzzy_parity"]):
            raise ValueError(f"target seed quantum labels disagree with atlas: {key}")
        if abs(f(source["delta"]) - f(seed["delta"])) > 5e-12:
            raise ValueError(f"target seed Delta disagrees with atlas: {key}")
    validation = json.loads(N9VALID.read_text(encoding="utf-8"))
    if validation.get("status") != "passed" or validation.get("errors"):
        raise ValueError("N9 producer validation did not pass")
    inventory = validation.get("inventory", {})
    if inventory.get("completed_count") != 20 or inventory.get("raw_rows_read") != 1000 or inventory.get("normalized_unique_levels") != 691:
        raise ValueError("N9 producer inventory admission mismatch")
    if f(inventory.get("maximum_h_residual", math.inf)) >= 5e-7:
        raise ValueError("N9 maximum Hamiltonian residual violates strict bound")
    if any(item.get("status") != "pass" for item in validation.get("checks", [])):
        raise ValueError("N9 producer validation contains a failed gate")
    sectors = validation.get("sector_audit", [])
    if len(sectors) != 20 or {int(s["sector"]) for s in sectors} != set(range(1, 21)):
        raise ValueError("N9 sector audit is not exactly sectors 1--20")
    for sector in sectors:
        csv_path = Path(sector.get("csv", ""))
        json_path = N9RUN / f"sector_{int(sector['sector']):02d}.json"
        if not csv_path.is_file() or not json_path.is_file() or sector.get("row_count") != 50:
            raise ValueError(f"N9 sector file/row admission failed: {sector['sector']}")
        payload = json.loads(json_path.read_text(encoding="utf-8"))
        if payload.get("exit_code") != 0 or payload.get("termination") != "completed" or sector.get("status") != "completed_valid":
            raise ValueError(f"N9 sector completion admission failed: {sector['sector']}")
    manifest = json.loads(N9MANIFEST.read_text(encoding="utf-8"))
    if manifest.get("status") != "passed" or manifest.get("source_snapshot_sha256") != validation.get("source_snapshot_sha256"):
        raise ValueError("N9 manifest/validation snapshot anchors disagree")
    digest_payload = bytearray()
    sources = manifest.get("sources", [])
    for item in sources:
        path = Path(item["path"])
        if not path.is_file() or path.stat().st_size != item["size_bytes"] or digest(path).lower() != item["sha256"].lower():
            raise ValueError(f"N9 source-manifest entry mismatch: {path}")
    for item in sorted(sources, key=lambda entry: entry["role"]):
        digest_payload.extend(item["role"].encode()); digest_payload.extend(b"\0")
        digest_payload.extend(item["sha256"].encode()); digest_payload.extend(b"\n")
    if hashlib.sha256(digest_payload).hexdigest() != manifest.get("source_snapshot_sha256"):
        raise ValueError("N9 source snapshot digest is not reproducible")
    return {"atlas_counts": dict(atlas_counts), "n9_source_snapshot_sha256": validation["source_snapshot_sha256"]}


def load_inventory() -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    """Return full N6--9 inventory, exact 49 seeds, and degeneracy blocks."""
    atlas = [r for r in read(ATLAS) if r["norb"] in {"6", "7", "8"}]
    seeds = read(OLD / "all_level_summary.csv")
    if len(atlas) != 512 or len(seeds) != 49: raise ValueError("pre-N9 source count mismatch")
    seed_keys = {(r["norb"], r["record_id"]) for r in seeds}
    inv: list[dict[str, Any]] = []
    for r in atlas:
        inv.append({"level_id": f"fuzzy_atlas_20260901|N{r['norb']}|{r['record_id']}", "source_snapshot_id": "fuzzy_atlas_20260901",
                    "norb": int(r["norb"]), "record_id": r["record_id"], "sector_index": "", "state_index": "", "source_file": r["source_file"],
                    "source_row": r["source_row"], "exact_symmetry_sector": r["exact_symmetry_sector"], "so5_rep_raw": r["so5_rep"],
                    "so5_rep_canonical": r["so5_rep"], "spin": int(r["spin"]), "fuzzy_parity": r["parity"], "channel_ordinal": r["channel_ordinal"],
                    "cross_n_track_id": r["cross_n_track_id"], "cross_n_track_id_hint": r["cross_n_track_id"], "delta_text": r["delta"], "delta": f(r["delta"]),
                    "energy_text": r["energy"], "energy": f(r["energy"]), "normalization": r["normalization"], "h_residual": "",
                    "validation_status": "admitted_atlas_exact_id", "family_id": r["family_id"], "parent_track_id": r["parent_track_id"],
                    "paper_classification": r["paper_classification"], "identification_code": r["operator_name"], "k_evidence_classification": r["dqcp_k_status"],
                    "k_confidence": "", "target_seed_status": "exact_49_seed" if (r["norb"],r["record_id"]) in seed_keys else "candidate_pool_only",
                    "raw_representative_key": "", "raw_member_count": "", "raw_member_keys": "",
                    "raw_key_provenance_status": "not_applicable_pre_N9", "near_degeneracy_block_id": ""})
    raw = read(N9RAW); norm = read(N9NORM)
    if len(raw) != 1000 or len({(r["sector_index"],r["state_index"]) for r in raw}) != 1000 or len(norm) != 691:
        raise ValueError("N9 source admission count mismatch")
    raw_keys = {(r["sector_index"], r["state_index"]) for r in raw}
    assigned_raw_keys: set[tuple[str, str]] = set()
    # The producer normalized CSV does not natively carry raw keys. Reconstruct
    # its frozen merge clusters and then serialize every stable raw key. This is
    # deliberately labelled reconstructed rather than an exact source-key join.
    for r in norm:
        # Symmetry copies were independently diagonalised, so their energies differ
        # at the Ritz level.  This tolerance is inherited solely for the exact
        # normalized-to-raw producer merge, never for cross-N identity.
        members = [a for a in raw if a["ell"] == r["ell"] and a["so5_rep"] == r["so5_rep"] and a["particle_hole"] == r["particle_hole"] and abs(f(a["energy"])-f(r["energy"])) <= 1e-10]
        if len(members) != int(r["zero_weight_multiplicity"]):
            raise ValueError(f"N9 raw multiplicity mismatch for normalized rank {r['rank']}: {len(members)}")
        member_keys = {(m["sector_index"], m["state_index"]) for m in members}
        if assigned_raw_keys & member_keys:
            raise ValueError(f"N9 raw key assigned to more than one normalized rank: {r['rank']}")
        assigned_raw_keys.update(member_keys)
        first = min(members, key=lambda a:(int(a["sector_index"]),int(a["state_index"])))
        inv.append({"level_id": f"n9_local_20260902T114400|r{r['rank']}", "source_snapshot_id": "n9_local_20260902T114400", "norb": 9,
                    "record_id": f"n9_rank_{r['rank']}", "sector_index": first["sector_index"], "state_index": first["state_index"], "source_file": str(N9NORM),
                    "source_row": r["rank"], "exact_symmetry_sector": f"SO5[{r['so5_rep']}]|l={r['ell']}|P={parity(r['particle_hole'])}",
                    "so5_rep_raw":r["so5_rep"], "so5_rep_canonical":r["so5_rep"], "spin":int(r["ell"]), "fuzzy_parity":parity(r["particle_hole"]),
                    "channel_ordinal":"", "cross_n_track_id":"", "cross_n_track_id_hint":"not_inherited_at_N9", "delta_text":r["delta"], "delta":f(r["delta"]),
                    "energy_text":r["energy"], "energy":f(r["energy"]), "normalization":"Delta_J=2_current_calibration", "h_residual":r["max_h_residual"],
                    "validation_status":"admitted_n9_normalized_with_reconstructed_raw_key_partition", "family_id":"not_available_at_N9", "parent_track_id":"not_available_at_N9",
                    "paper_classification":"not_evaluated_at_N9", "identification_code":"not_evaluated_at_N9", "k_evidence_classification":"not_evaluated_at_N9",
                    "k_confidence":"not_evaluated_at_N9", "target_seed_status":"candidate_pool_only",
                    "raw_representative_key":json.dumps([first["sector_index"],first["state_index"]]), "raw_member_count":len(members),
                    "raw_member_keys":json.dumps([[m["sector_index"],m["state_index"]] for m in sorted(members,key=lambda a:(int(a['sector_index']),int(a['state_index'])))]),
                    "raw_key_provenance_status":"stable_keys_complete_partition_reconstructed_from_producer_merge", "near_degeneracy_block_id":""})
    if assigned_raw_keys != raw_keys:
        raise ValueError("N9 normalized raw-key clusters are not an exact partition of all 1000 raw keys")
    # Ordinals/tied numerical ordering blocks are assessed per sector.  5e-12 is only a serialization-tie threshold.
    blocks=[]
    byq=defaultdict(list)
    for r in inv: byq[(r["norb"],*qkey(r))].append(r)
    for (n,rep,spin,p), rows in byq.items():
        rows.sort(key=lambda r:(r["delta"],r["level_id"]))
        for i,r in enumerate(rows,1): r["channel_ordinal"] = i
        j=0
        while j<len(rows):
            k=j+1
            while k<len(rows) and abs(rows[k]["delta"]-rows[j]["delta"])<=5e-12: k+=1
            if k-j>1:
                bid=f"tie|N{n}|{rep}|l{spin}|p{p}|o{j+1}"
                for r in rows[j:k]: r["near_degeneracy_block_id"]=bid
                blocks.append({"degeneracy_block_id":bid,"norb":n,"sector_rep":rep,"sector_spin":spin,"sector_parity":p,"member_count":k-j,"member_level_ids":";".join(r["level_id"] for r in rows[j:k]),"tolerance_value":"5e-12","tolerance_units":"Delta","tolerance_source":"contract numerical-ordering tie","assessment_status":"tied_numerical_ordering_only","note":"No physical near-degeneracy tolerance was declared."})
            j=k
    return sorted(inv,key=stable_level), seeds, blocks


def candidate_edges(inv: list[dict[str, Any]], seeds: list[dict[str, Any]]) -> list[dict[str, Any]]:
    targetq={(r["so5_rep_canonical"],int(r["spin"]),r["fuzzy_parity"]) for r in seeds}
    pools=defaultdict(list)
    for r in inv:
        if qkey(r) in targetq: pools[(r["norb"],qkey(r))].append(r)
    edges=[]
    for q in sorted(targetq,key=lambda x:(REP_ORDER.get(x[0],99),x[1],x[2])):
        for nl in (6,7,8,9):
            for nr in range(nl+1,10):
                left,right=pools[(nl,q)],pools[(nr,q)]
                for a in left:
                    steps=sorted(abs(b["delta"]-a["delta"]) for b in right)
                    for b in right:
                        rank=1+sum(x < abs(b["delta"]-a["delta"])-1e-12 for x in steps)
                        same_track=bool(a["cross_n_track_id"] and a["cross_n_track_id"]==b["cross_n_track_id"])
                        same_ord=a["channel_ordinal"]==b["channel_ordinal"]
                        edges.append({"edge_id":f"cross_n_{len(edges)+1:07d}","left_level_id":a["level_id"],"right_level_id":b["level_id"],"n_left":nl,"n_right":nr,"canonical_representation":q[0],"spin":q[1],"parity":q[2],"sector_join_status":"exact_q_match","same_cross_n_track_id":same_track,"same_channel_ordinal":same_ord,"ordinal_difference":int(b["channel_ordinal"])-int(a["channel_ordinal"]),"fingerprint_status":"not_available","fingerprint_value":"","family_consistency":bool(a["family_id"] and a["family_id"]==b["family_id"]),"left_k_status":a["k_evidence_classification"],"right_k_status":b["k_evidence_classification"],"left_degeneracy_block_id":a["near_degeneracy_block_id"],"right_degeneracy_block_id":b["near_degeneracy_block_id"],"delta_step":b["delta"]-a["delta"],"abs_delta_step_rank":rank,"edge_evidence_tier":"ordinal_hint" if same_track or same_ord else "sector_only","edge_status":"sector_only_unranked" if not (same_track or same_ord) else "ordinal_evidence_present","note":"Delta rank is diagnostic only; no edge is removed or selected."})
    return edges


def trajectories(inv: list[dict[str, Any]], seeds: list[dict[str, Any]]) -> tuple[list[dict[str,Any]],list[dict[str,Any]]]:
    oldh=read(OLD/"trajectory_hypotheses.csv"); oldm=read(OLD/"trajectory_memberships.csv")
    index={r["level_id"]:r for r in inv}
    oldid={(f"fuzzy_atlas_20260901|N{r['norb']}|{r['fuzzy_level_id'].rsplit('|',1)[-1]}"):r for r in []} # documentation of no fuzzy join
    # Build robust exact mapping from legacy fuzzy member suffix to atlas level id.
    memberships=[]; hypotheses=[]
    inv_by_id={(r["norb"],r["record_id"]):r for r in inv if r["norb"]<9}
    cardinality = Counter((r["norb"], *qkey(r)) for r in inv)
    hmembers=defaultdict(list)
    for m in oldm:
        rid=m["fuzzy_level_id"].rsplit("|",1)[-1]
        row=inv_by_id[(int(m["norb"]),rid)]
        hmembers[m["trajectory_id"]].append(row)
    for h in oldh:
        tid=h["trajectory_id"]; rows=sorted(hmembers[tid],key=lambda r:r["norb"])
        q=qkey(rows[0]); ordinal=rows[0]["channel_ordinal"]
        n9=[r for r in inv if r["norb"]==9 and qkey(r)==q and r["channel_ordinal"]==ordinal]
        # Old ordinal groups may contain an ordinal mismatch; do not repair it.
        allrows=rows+n9
        has_warning=any(r["near_degeneracy_block_id"] for r in allrows)
        status="ordinal_provisional" if len(allrows)==4 and len(n9)==1 and len({r['channel_ordinal'] for r in rows})==1 and not has_warning else ("ambiguous_branch_set" if n9 or has_warning else "insufficient_sizes")
        branches=[allrows]
        cardinalities = [cardinality[(n, *q)] for n in (6, 7, 8, 9)]
        cardinality_changed = len(set(cardinalities)) > 1
        ordinal_change_status = "sector_cardinality_changed_unresolved" if cardinality_changed else "no_cardinality_change_observed"
        identity_status = "ambiguous" if cardinality_changed or not h.get("fingerprint_source_id") else "fingerprint_supported"
        seed=";".join(r["level_id"] for r in rows if r["target_seed_status"]=="exact_49_seed")
        ambiguity = "no_state_fingerprint;sector_cardinality_changed_unresolved" if cardinality_changed else ("no_state_fingerprint" if status=="ordinal_provisional" else "missing_or_nonunique_ordinal_continuation")
        hypotheses.append({"trajectory_id":tid,"target_seed_id":seed,"sector_rep":q[0],"sector_spin":q[1],"sector_parity":q[2],"method":"atlas_ordinal_hint+n9_ordinal_continuation_hint","status":status,"sizes_present":";".join(str(r["norb"]) for r in allrows),"branch_count":len(branches),"branch_uncertainty_status":"not_exhaustive" if cardinality_changed else "enumerated","ambiguity_reason":ambiguity,"fingerprint_source_id":"","fit_eligibility_status":"eligible_four_size_branch_diagnostic" if status=="ordinal_provisional" else "not_contract_primary","sector_cardinality_by_n":";".join(f"N{n}:{c}" for n,c in zip((6,7,8,9),cardinalities)),"ordinal_change_status":ordinal_change_status,"continuum_identity_status":identity_status,"note":"Ordinal-provisional only; sector-only alternatives remain in the complete edge table. Bootstrap dimensions were not read during construction."})
        for bi, branch in enumerate(branches,1):
            for mi,r in enumerate(branch,1): memberships.append({"trajectory_id":tid,"branch_id":f"{tid}|b{bi}","level_id":r["level_id"],"norb":r["norb"],"membership_basis":"n9_ordinal_continuation_hint" if r["norb"]==9 else "exact_atlas_cross_n_track_id","membership_rank":mi,"membership_status":status,"evidence_conflict_status":"no_fingerprint_available;"+ordinal_change_status})
    if len(hypotheses)!=22 or sum(r["target_seed_status"]=="exact_49_seed" for r in inv)!=49: raise ValueError("legacy hypothesis/seed regression failed")
    return hypotheses,memberships


def design_diag(x: np.ndarray) -> tuple[int,float,float,str]:
    norms=np.linalg.norm(x,axis=0); z=x/norms; s=np.linalg.svd(z,compute_uv=False); tol=np.finfo(float).eps*max(x.shape)*s[0]; rank=int(sum(s>tol)); kap=float(s[0]/s[-1]) if s[-1]>0 else math.inf
    lev=float(math.sqrt(np.array([1]+[0]*(x.shape[1]-1)) @ np.linalg.inv(x.T@x) @ np.array([1]+[0]*(x.shape[1]-1)))) if rank==x.shape[1] else math.nan
    st="rank_deficient" if rank<x.shape[1] else "ill_conditioned" if kap>=1/math.sqrt(np.finfo(float).eps) else "conditioning_warning" if kap>=1e6 else "conditioning_pass"
    return rank,kap,lev,st


def fit_one(tid: str, bid: str, rows: list[dict[str,Any]]) -> tuple[list[dict[str,Any]],list[dict[str,Any]],dict[str,Any]]:
    rows=sorted(rows,key=lambda r:r["norb"]); ns=np.array([r["norb"] for r in rows],float); y=np.array([r["delta"] for r in rows],float); x=1/ns
    fits=[]; diagnostics=[]; values={}
    def add(name: str, use: list[int], degree:int, primary=False):
        X=np.column_stack([x[use]**i for i in range(degree+1)]); yy=y[use]; coef=np.linalg.lstsq(X,yy,rcond=None)[0]; pred=X@coef; res=yy-pred; rank,kap,lev,condition=design_diag(X); status="valid" if condition not in {"rank_deficient","ill_conditioned"} else "withheld_conditioning"; fid=f"{tid}|{bid}|{name}"
        fits.append({"fit_id":fid,"trajectory_id":tid,"branch_id":bid,"window_id":name,"sizes":";".join(str(int(ns[i])) for i in use),"model_id":"M1_linear_1_over_N" if degree==1 else "M2_quadratic_1_over_N_plus_1_over_N2","n_points":len(use),"n_parameters":degree+1,"dof":len(use)-degree-1,"intercept":coef[0],"coefficient_1_over_n":coef[1] if degree>=1 else "","coefficient_1_over_n2":coef[2] if degree>=2 else "","rss":float(res@res),"residual_rmse":math.sqrt(float(res@res)/max(1,len(use)-degree-1)),"numerical_rank":rank,"kappa_2_scaled":kap,"continuum_leverage":lev,"conditioning_status":condition,"fit_status":status,"continuum_identity_status":"ambiguous_ordinal_provisional_not_state_fingerprint"})
        for index, residual in zip(use, res):
            diagnostics.append({"fit_id":fid,"diagnostic_type":"fitted_residual","held_out_n":int(ns[index]),"observed_delta":y[index],"predicted_delta":float(y[index]-residual),"residual":float(residual),"loo_intercept":"","diagnostic_status":status})
        values[name]=float(coef[0]); return coef
    c1=add("N6_9_primary",[0,1,2,3],1,True); c2=add("N6_9_M2_sensitivity",[0,1,2,3],2); cl=add("N7_9_late",[1,2,3],1)
    loo=[]; loo_residuals=[]
    for held in range(4):
        use=[i for i in range(4) if i!=held]; c=add(f"M1_LOO_minus_N{int(ns[held])}",use,1); prediction=float(np.array([1,x[held]])@c); residual=float(y[held]-prediction); loo.append(float(c[0])); loo_residuals.append(residual); diagnostics.append({"fit_id":f"{tid}|{bid}|M1_LOO_minus_N{int(ns[held])}","diagnostic_type":"M1_leave_one_out","held_out_n":int(ns[held]),"observed_delta":y[held],"predicted_delta":prediction,"residual":residual,"loo_intercept":c[0],"loocv_rmse":"","diagnostic_status":"valid"})
    loocv_rmse=math.sqrt(sum(r*r for r in loo_residuals)/4)
    diagnostics.append({"fit_id":f"{tid}|{bid}|N6_9_primary","diagnostic_type":"M1_LOOCV_RMSE","held_out_n":"","observed_delta":"","predicted_delta":"","residual":"","loo_intercept":"","loocv_rmse":loocv_rmse,"diagnostic_status":"valid_aggregate"})
    cpre=np.linalg.lstsq(np.column_stack([np.ones(3),x[:3]]),y[:3],rcond=None)[0]; diagnostics.append({"fit_id":f"{tid}|{bid}|preN9_forecast","diagnostic_type":"N9_holdout_from_N6_8","held_out_n":9,"observed_delta":y[3],"predicted_delta":float(np.array([1,x[3]])@cpre),"residual":float(y[3]-np.array([1,x[3]])@cpre),"loo_intercept":cpre[0],"diagnostic_status":"diagnostic_only"})
    estimator=[values["N6_9_primary"],values["N6_9_M2_sensitivity"],values["N7_9_late"]]+loo
    cid=f"continuum|{tid}|{bid}"
    summary={"continuum_candidate_id":cid,"trajectory_id":tid,"branch_id":bid,"branch_status":"ordinal_provisional_identity_ambiguous","sector_rep":rows[0]["so5_rep_canonical"],"spin":rows[0]["spin"],"parity":rows[0]["fuzzy_parity"],"primary_fit_id":f"{tid}|{bid}|N6_9_primary","delta_infinity_primary":values["N6_9_primary"],"model_spread":abs(values["N6_9_M2_sensitivity"]-values["N6_9_primary"]),"window_spread":abs(values["N7_9_late"]-values["N6_9_primary"]),"loo_spread":max(abs(a-values["N6_9_primary"]) for a in loo),"loocv_rmse":loocv_rmse,"branch_spread":"","branch_uncertainty_status":"not_exhaustive","envelope_lower":min(estimator),"envelope_upper":max(estimator),"numerical_bound_lower":"","numerical_bound_upper":"","numerical_uncertainty_status":"unavailable_from_residual_only","uncertainty_language":"non_statistical_model_window_holdout_branch_sensitivity_envelope","bootstrap_scope_status":"eligible_even_fuzzy_exchange" if rows[0]["fuzzy_parity"]=="+" else "out_of_scope_odd_fuzzy_exchange","continuum_identity_status":"ambiguous","summary_status":"branch_resolved_diagnostic_not_unique_continuum_identity"}
    return fits,diagnostics,summary


def make_figure(out: Path, continuum: list[dict[str,Any]], edges: list[dict[str,Any]]) -> None:
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none","svg.hashsalt":"dqcp-n6789-v1","pdf.fonttype":42,"font.size":7})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.6),constrained_layout=False)
    fig.subplots_adjust(left=.085,right=.99,top=.88,bottom=.30,wspace=.24)
    points=sorted(continuum,key=lambda r:(REP_ORDER.get(r["sector_rep"],99),r["spin"],r["delta_infinity_primary"]))
    labels=[f"({r['sector_rep']},{r['spin']})" for r in points]
    vals=[r["delta_infinity_primary"] for r in points]; lo=[v-r["envelope_lower"] for v,r in zip(vals,points)]; hi=[r["envelope_upper"]-v for v,r in zip(vals,points)]
    a.errorbar(range(len(points)),vals,yerr=[lo,hi],fmt="o",color="#2166ac",capsize=2,label="M1 intercept + non-statistical envelope"); a.set(xticks=range(len(points)),xticklabels=labels,ylabel=r"$\Delta_\infty$",title="a  branch-resolved ordinal diagnostics"); a.tick_params(axis="x",rotation=55,labelsize=6); a.legend(loc="best",fontsize=5.5)
    nearest=[e for e in edges if e["diagnostic_nearest"]]
    residual=[float(e["residual_pct"]) for e in nearest]
    edge_labels=[f"({e['canonical_representation']},{e['spin']})/r{e['bootstrap_root_id'].rsplit('i',1)[-1]}" for e in nearest]
    b.axhspan(-5,5,color="#d9f0d3",zorder=0,label="inherited descriptive ±5% band"); b.axhline(0,color="0.2",lw=.6); b.scatter(range(len(residual)),residual,s=16,color="#b2182b",label="diagnostic-nearest edge"); b.set(xticks=range(len(residual)),xticklabels=edge_labels,xlabel="continuum/root diagnostic edge",ylabel=r"$100(\Delta_{19}/\Delta_\infty-1)$ [%]",title="b  Lambda=19 diagnostic proximity"); b.tick_params(axis="x",rotation=55,labelsize=5); b.legend(loc="best",fontsize=5.5)
    fig.text(.5,.018,"Ordinal-provisional branches remain identity-ambiguous; envelopes are non-statistical; nearest roots do not identify operators.",ha="center",fontsize=5.5)
    for ext,dpi in (("svg",None),("pdf",None),("png",600),("tiff",600)):
        kw={"bbox_inches":"tight"};
        if dpi: kw["dpi"]=dpi
        if ext=="svg": kw["metadata"]={"Date":"2026-09-02","Creator":"dqcp-n6789-spectrum-extrapolation/v1.0.0"}
        if ext=="pdf": kw["metadata"]={"CreationDate":None,"ModDate":None,"Creator":"dqcp-n6789-spectrum-extrapolation/v1.0.0"}
        fig.savefig(out/f"n6789_continuum_lambda19_comparison.{ext}",**kw)
    plt.close(fig)


def run(output_dir: Path|None=None, make_plot:bool=True) -> dict[str,Any]:
    out=output_dir or HERE/"results"/"n6789_spectrum_extrapolation_bootstrap"; out.mkdir(parents=True,exist_ok=True)
    spectrum_audit=validate_spectrum_sources()
    statuses,validation=n9_status(); inv,seeds,blocks=load_inventory(); targetq={qkey({"so5_rep_canonical":r["so5_rep_canonical"],"spin":r["spin"],"fuzzy_parity":r["fuzzy_parity"]}) for r in seeds}
    edges=candidate_edges(inv,seeds); hyps,members=trajectories(inv,seeds)
    pools=defaultdict(list)
    for row in inv:
        if qkey(row) in targetq: pools[(row["norb"],qkey(row))].append(row)
    expected_edge_pairs=set()
    for q in targetq:
        for nl in (6,7,8,9):
            for nr in range(nl+1,10):
                expected_edge_pairs.update((a["level_id"],b["level_id"]) for a in pools[(nl,q)] for b in pools[(nr,q)])
    actual_edge_pairs={(e["left_level_id"],e["right_level_id"]) for e in edges}
    if actual_edge_pairs != expected_edge_pairs or len(edges) != len(expected_edge_pairs):
        raise ValueError("same-sector candidate-edge table is not the complete Cartesian set")
    # The freeze point is intentionally before importing Lambda19 roots.
    write(out/"level_inventory_n6789.csv",inv); write(out/"near_degeneracy_blocks.csv",blocks,fields=["degeneracy_block_id","norb","sector_rep","sector_spin","sector_parity","member_count","member_level_ids","tolerance_value","tolerance_units","tolerance_source","assessment_status","note"]); write(out/"cross_n_candidate_edges.csv",edges); write(out/"trajectory_hypotheses.csv",hyps); write(out/"trajectory_memberships.csv",members)
    pre_files=[out/x for x in ("level_inventory_n6789.csv","near_degeneracy_blocks.csv","cross_n_candidate_edges.csv","trajectory_hypotheses.csv","trajectory_memberships.csv")]
    fits=[]; diags=[]; continuum=[]; bybranch=defaultdict(list)
    for m in members: bybranch[(m["trajectory_id"],m["branch_id"])].append(next(r for r in inv if r["level_id"]==m["level_id"]))
    for h in hyps:
        for (tid,bid),rows in bybranch.items():
            if tid==h["trajectory_id"] and h["status"]=="ordinal_provisional" and {r["norb"] for r in rows}=={6,7,8,9}:
                ff,dd,cc=fit_one(tid,bid,rows); fits+=ff; diags+=dd; continuum.append(cc)
    write(out/"finite_size_fits.csv",fits); write(out/"fit_diagnostics.csv",diags); write(out/"continuum_estimate_summary.csv",continuum)
    fitfreeze={p.name:digest(p) for p in pre_files+[out/"finite_size_fits.csv",out/"fit_diagnostics.csv",out/"continuum_estimate_summary.csv"]}
    (out/"trajectory_fit_freeze.json").write_text(json.dumps(fitfreeze,indent=2)+"\n",encoding="utf-8")
    # only after freeze import the fixed 57-root source through the audited existing loader.
    if digest(RAW19)!="86636ED2DFF06B7B1C5B73F85BAA2BB9BA7B6700B62C90A5AD5203A6E50EAB12":
        raise ValueError("Lambda=19 raw source SHA256 does not match contract")
    import compare_new_k_spectrum_bootstrap as old
    roots,eligible,_=old.load_roots()
    write(out/"bootstrap_root_raw57.csv",roots)
    bysec=defaultdict(list)
    for r in eligible: bysec[(r["canonical_representation"],r["spin"])].append(r)
    bedges=[]; dispositions=[]
    def disposition(entity_type: str, entity_id: str, code: str, note: str, **kw: Any) -> None:
        row={"disposition_id":f"disposition_{len(dispositions)+1:04d}","entity_type":entity_type,"entity_id":entity_id,
             "trajectory_id":"","branch_id":"","bootstrap_root_id":"","norb":"","canonical_representation":"","spin":"","fuzzy_parity":"",
             "disposition":code,"status":"retained","note":note}
        row.update(kw); dispositions.append(row)
    for h in hyps:
        if h["ordinal_change_status"]!="no_cardinality_change_observed":
            disposition("trajectory",h["trajectory_id"],"ordinal_cardinality_warning","Sector cardinality changes across N; ordinal continuation is identity-ambiguous.",trajectory_id=h["trajectory_id"],canonical_representation=h["sector_rep"],spin=h["sector_spin"],fuzzy_parity=h["sector_parity"])
        if h["status"]!="ordinal_provisional":
            disposition("trajectory",h["trajectory_id"],"ambiguous_or_missing_primary_sizes","No contract-primary four-size path; candidate edges and available members are retained.",trajectory_id=h["trajectory_id"],canonical_representation=h["sector_rep"],spin=h["sector_spin"],fuzzy_parity=h["sector_parity"])
        if h["sector_parity"]=="-":
            disposition("trajectory",h["trajectory_id"],"out_of_scope_odd_fuzzy_exchange","Odd fuzzy parity is retained but cannot create a Lambda=19 vst edge.",trajectory_id=h["trajectory_id"],canonical_representation=h["sector_rep"],spin=h["sector_spin"],fuzzy_parity="-")
    for root in roots:
        if not root["comparison_eligible"]:
            disposition("bootstrap_root",root["bootstrap_root_id"],"excluded_raw_root",root["exclusion_reason"],bootstrap_root_id=root["bootstrap_root_id"],canonical_representation=root["canonical_representation"],spin=root["spin"])
    for c in continuum:
        disposition("continuum_candidate",c["continuum_candidate_id"],"unavailable_numerical_uncertainty","Hamiltonian residual is not a validated Delta uncertainty; numerical bounds remain null.",trajectory_id=c["trajectory_id"],branch_id=c["branch_id"],canonical_representation=c["sector_rep"],spin=c["spin"],fuzzy_parity=c["parity"])
        disposition("continuum_candidate",c["continuum_candidate_id"],"branch_uncertainty_not_exhaustive","The stored ordinal branch is diagnostic; sector-only alternatives are retained as edges but not enumerated as a complete branch set.",trajectory_id=c["trajectory_id"],branch_id=c["branch_id"],canonical_representation=c["sector_rep"],spin=c["spin"],fuzzy_parity=c["parity"])
        if c["parity"]!="+":
            continue
        rr=sorted(bysec[(c["sector_rep"],c["spin"])],key=lambda r:(r["delta"],r["bootstrap_root_id"]))
        if not rr:
            disposition("continuum_candidate",c["continuum_candidate_id"],"no_lambda19_root","Exact representation/spin sector has no eligible root.",trajectory_id=c["trajectory_id"],branch_id=c["branch_id"],canonical_representation=c["sector_rep"],spin=c["spin"],fuzzy_parity="+"); continue
        residuals=[100*(r["delta"]/c["delta_infinity_primary"]-1) for r in rr]; minimum=min(abs(v) for v in residuals); tied=[i for i,v in enumerate(residuals) if abs(abs(v)-minimum)<=1e-12]; best=min(tied,key=lambda i:rr[i]["bootstrap_root_id"])
        tier="unique_eligible_root_in_sector" if len(rr)==1 else "multi_root_unassigned"
        for i,(root,res) in enumerate(zip(rr,residuals)):
            lo=100*(root["delta"]/c["envelope_upper"]-1); hi=100*(root["delta"]/c["envelope_lower"]-1)
            bedges.append({"edge_id":f"continuum_edge_{len(bedges)+1:05d}","continuum_candidate_id":c["continuum_candidate_id"],"trajectory_id":c["trajectory_id"],"branch_id":c["branch_id"],"bootstrap_root_id":root["bootstrap_root_id"],"canonical_representation":c["sector_rep"],"spin":c["spin"],"fuzzy_parity":"+","bootstrap_parity_status":"unavailable","delta_infinity_primary":c["delta_infinity_primary"],"envelope_lower":c["envelope_lower"],"envelope_upper":c["envelope_upper"],"delta_bootstrap":root["delta"],"delta_difference":root["delta"]-c["delta_infinity_primary"],"residual_pct":res,"residual_pct_envelope_lower":min(lo,hi),"residual_pct_envelope_upper":max(lo,hi),"symmetric_residual_pct":200*(root["delta"]-c["delta_infinity_primary"])/(abs(root["delta"])+abs(c["delta_infinity_primary"])),"assignment_tier":tier,"assignment_status":"sector_level_candidate_not_identity" if len(rr)==1 else "all_co_sector_roots_retained_unassigned","diagnostic_nearest":i==best,"ambiguity_group_id":f"{c['continuum_candidate_id']}|multi_root" if len(rr)>1 else "","within_inherited_5pct_band":abs(res)<=5,"identity_status":"not_identified","comparison_eligible":True,"note":"Many-to-many exact-sector edge; diagnostic nearest is presentation-only and cannot identify an operator."})
    write(out/"continuum_bootstrap_edges.csv",bedges); write(out/"dispositions.csv",dispositions)
    manifest=[manifest_row("fuzzy_atlas_20260901","legacy_spectrum_atlas",ATLAS,1),manifest_row("fuzzy_k_scope_20260902","target_seed_registry",OLD/"all_level_summary.csv",1),manifest_row("legacy_trajectory_hypotheses_20260902","trajectory_hint_registry",OLD/"trajectory_hypotheses.csv",2),manifest_row("legacy_trajectory_memberships_20260902","trajectory_hint_memberships",OLD/"trajectory_memberships.csv",2),manifest_row("n9_local_20260902T114400","admitted_normalized_spectrum",N9NORM,1,note="Producer file lacks native raw keys; stable raw-key partition is reconstructed and explicitly labelled in level inventory."),manifest_row("n9_local_raw_20260902T114400","lossless_raw_provenance",N9RAW,1),manifest_row("n9_validation_20260902T114400","admission_validation",N9VALID,1),manifest_row("n9_manifest_20260902T114400","source_snapshot_manifest",N9MANIFEST,1,note=f"source_snapshot_sha256={spectrum_audit['n9_source_snapshot_sha256']}"),manifest_row("bootstrap_l19_raw_20260827","raw_lambda19_roots",RAW19,1),manifest_row("bootstrap_l19_filtered_20260827","root_filter_linkage",old.FILTERED19,1),manifest_row("bootstrap_l15_l19_pairs","lambda_evolution_pairs",old.PAIRS,2),manifest_row("bootstrap_l15_l19_unmatched","lambda_evolution_unmatched",old.UNMATCHED,2)]
    write(out/"source_manifest.csv",manifest); (out/"source_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8"); write(out/"n9_run_status.csv",statuses)
    raw_keys={(r["sector_index"],r["state_index"]) for r in read(N9RAW)}
    inventory_member_keys=[tuple(key) for r in inv if r["norb"]==9 for key in json.loads(r["raw_member_keys"])]
    fit_groups=defaultdict(set)
    for row in fits: fit_groups[(row["trajectory_id"],row["branch_id"])].add(row["window_id"])
    expected_windows={"N6_9_primary","N6_9_M2_sensitivity","N7_9_late","M1_LOO_minus_N6","M1_LOO_minus_N7","M1_LOO_minus_N8","M1_LOO_minus_N9"}
    expected_bootstrap_pairs={(c["continuum_candidate_id"],r["bootstrap_root_id"]) for c in continuum if c["parity"]=="+" for r in bysec[(c["sector_rep"],c["spin"])]}
    actual_bootstrap_pairs={(e["continuum_candidate_id"],e["bootstrap_root_id"]) for e in bedges}
    summary_required={"continuum_candidate_id","trajectory_id","branch_status","primary_fit_id","delta_infinity_primary","model_spread","window_spread","loo_spread","branch_spread","envelope_lower","envelope_upper","numerical_bound_lower","numerical_bound_upper","uncertainty_language","bootstrap_scope_status","summary_status"}
    edge_required={"edge_id","continuum_candidate_id","bootstrap_root_id","canonical_representation","spin","fuzzy_parity","bootstrap_parity_status","delta_infinity_primary","envelope_lower","envelope_upper","delta_bootstrap","delta_difference","residual_pct","residual_pct_envelope_lower","residual_pct_envelope_upper","symmetric_residual_pct","assignment_tier","assignment_status","diagnostic_nearest","ambiguity_group_id","within_inherited_5pct_band","identity_status","comparison_eligible","note"}
    gates=[]
    artifact=lambda name:f"<output_dir>/{name}"
    def gate(gate_id: str, expected: Any, observed: Any, passed: bool, evidence: str) -> None:
        gates.append({"gate_id":gate_id,"expected":expected,"observed":observed,"status":"pass" if passed else "fail","evidence_path":evidence})
    gate("01_source_hashes_and_preN9_counts","contract hashes; N6/N7/N8=179/153/180",spectrum_audit,True,str(ATLAS))
    gate("02_n9_admission","20 completed sectors; producer validation passed",{"status":validation["status"],"sectors":len(statuses)},validation["status"]=="passed" and len(statuses)==20 and all(s["sector_status"]=="completed_valid" for s in statuses),str(N9VALID))
    gate("03_n9_raw_lossless","1000 unique raw keys",{"rows":len(read(N9RAW)),"unique_keys":len(raw_keys)},len(read(N9RAW))==len(raw_keys)==1000,str(N9RAW))
    gate("04_normalized_raw_key_trace","691 representatives and a duplicate-free partition of 1000 stable raw keys",{"normalized":sum(r["norb"]==9 for r in inv),"member_keys":len(inventory_member_keys),"unique_member_keys":len(set(inventory_member_keys)),"native_key_limitation":"producer normalized CSV has no native raw key"},sum(r["norb"]==9 for r in inv)==691 and len(inventory_member_keys)==len(set(inventory_member_keys))==1000 and set(inventory_member_keys)==raw_keys,artifact("level_inventory_n6789.csv"))
    gate("05_current_normalization","explicit vacuum/current/stress keys and finite target Delta",validation["calibration"],all(math.isfinite(r["delta"]) for r in inv),str(N9VALID))
    gate("06_crossN_exact_sector","every edge matches canonical rep/spin/parity",len(edges),all(e["sector_join_status"]=="exact_q_match" for e in edges),artifact("cross_n_candidate_edges.csv"))
    gate("07_complete_same_sector_edges",len(expected_edge_pairs),len(actual_edge_pairs),actual_edge_pairs==expected_edge_pairs and len(edges)==2317,artifact("cross_n_candidate_edges.csv"))
    gate("08_membership_not_delta_selected","only legacy exact-track or N9 same-ordinal hint",sorted(set(m["membership_basis"] for m in members)),all(m["membership_basis"] in {"exact_atlas_cross_n_track_id","n9_ordinal_continuation_hint"} for m in members),artifact("trajectory_memberships.csv"))
    gate("09_evidence_columns_preserved","separate track/family/paper/K fields",True,all(all(k in r for k in ("cross_n_track_id","family_id","paper_classification","k_evidence_classification")) for r in inv),artifact("level_inventory_n6789.csv"))
    prim=[x for x in fits if x["window_id"]=="N6_9_primary"]
    gate("10_primary_fit_window","10 branch diagnostics, each exactly N=6,7,8,9",len(prim),len(prim)==10 and all(x["sizes"]=="6;7;8;9" and x["continuum_identity_status"].startswith("ambiguous") for x in prim),artifact("finite_size_fits.csv"))
    gate("11_fit_diagnostics_complete","M1/M2/late/4xLOO, conditioning, and aggregate LOOCV RMSE for every branch",{"branches":len(fit_groups),"fits":len(fits)},len(fit_groups)==10 and all(v==expected_windows for v in fit_groups.values()) and sum(d["diagnostic_type"]=="M1_LOOCV_RMSE" for d in diags)==10 and all(x["conditioning_status"]=="conditioning_pass" for x in fits),artifact("fit_diagnostics.csv"))
    gate("12_no_three_point_primary","no three-point/saturated quadratic contract primary",len(prim),all(x["n_points"]==4 and x["model_id"]=="M1_linear_1_over_N" for x in prim),artifact("finite_size_fits.csv"))
    gate("13_known_branches_fit_or_disposed","10 fitted diagnostic branches; all other hypotheses explicitly disposed",{"continuum":len(continuum),"nonprimary":sum(h["status"]!="ordinal_provisional" for h in hyps)},len(continuum)==10 and all(any(d["trajectory_id"]==h["trajectory_id"] and d["disposition"]=="ambiguous_or_missing_primary_sizes" for d in dispositions) for h in hyps if h["status"]!="ordinal_provisional"),artifact("dispositions.csv"))
    gate("14_nonstatistical_envelope","non-statistical language; null numerical bounds; branch alternatives not exhaustive",len(continuum),all(c["uncertainty_language"].startswith("non_statistical") and c["numerical_bound_lower"]==c["numerical_bound_upper"]=="" and c["branch_uncertainty_status"]=="not_exhaustive" for c in continuum),artifact("continuum_estimate_summary.csv"))
    gate("15_freeze_before_bootstrap","all trajectory/fit tables hashed before Lambda=19 loader",sorted(fitfreeze),len(fitfreeze)==8 and all(digest(out/name)==sha for name,sha in fitfreeze.items()),artifact("trajectory_fit_freeze.json"))
    gate("16_raw_roots_retained","57 total = 43 eligible + 14 ineligible; protected current retained",{"raw":len(roots),"eligible":len(eligible),"ineligible":len(roots)-len(eligible),"current":sum(r["protected_status"]=="current" and r["comparison_eligible"] for r in roots)},len(roots)==57 and len(eligible)==43 and len(roots)-len(eligible)==14 and sum(r["protected_status"]=="current" and r["comparison_eligible"] for r in roots)==1,artifact("bootstrap_root_raw57.csv"))
    gate("17_no_odd_bootstrap_edges",0,sum(e["fuzzy_parity"]!="+" for e in bedges),all(e["fuzzy_parity"]=="+" for e in bedges),artifact("continuum_bootstrap_edges.csv"))
    gate("18_complete_bootstrap_sector_join",len(expected_bootstrap_pairs),len(actual_bootstrap_pairs),actual_bootstrap_pairs==expected_bootstrap_pairs and all(e["comparison_eligible"] for e in bedges),artifact("continuum_bootstrap_edges.csv"))
    gate("19_multi_root_unassigned","all multi-root edges unassigned and not identified",sum(e["assignment_tier"]=="multi_root_unassigned" for e in bedges),all(e["assignment_status"]=="all_co_sector_roots_retained_unassigned" and e["identity_status"]=="not_identified" for e in bedges if e["assignment_tier"]=="multi_root_unassigned"),artifact("continuum_bootstrap_edges.csv"))
    gate("20_no_N10_or_Lambda23","no N10 inventory row or Lambda23 source",{"n10_rows":sum(r["norb"]==10 for r in inv),"lambda23_sources":sum("lambda23" in str(m).lower() for m in manifest)},not any(r["norb"]==10 for r in inv) and not any("lambda23" in str(m).lower() for m in manifest),artifact("source_manifest.csv"))
    gate("21_cardinality_and_identity_warning","all 20 target sectors change cardinality and every trajectory/continuum says ambiguous",{"changed_target_sectors":sum(len({len(pools[(n,q)]) for n in (6,7,8,9)})>1 for q in targetq),"ambiguous_continuum":sum(c["continuum_identity_status"]=="ambiguous" for c in continuum)},len(targetq)==20 and all(h["ordinal_change_status"]=="sector_cardinality_changed_unresolved" and h["continuum_identity_status"]=="ambiguous" for h in hyps) and all(c["continuum_identity_status"]=="ambiguous" for c in continuum),artifact("trajectory_hypotheses.csv"))
    gate("22_required_csv_schemas","contract-required summary and edge fields present",{"summary":sorted(summary_required),"edge":sorted(edge_required)},summary_required.issubset(continuum[0]) and edge_required.issubset(bedges[0]),artifact("continuum_estimate_summary.csv"))
    consumed={str(p.resolve()) for p in (ATLAS,OLD/"all_level_summary.csv",OLD/"trajectory_hypotheses.csv",OLD/"trajectory_memberships.csv",N9NORM,N9RAW,N9VALID,N9MANIFEST,RAW19,old.FILTERED19,old.PAIRS,old.UNMATCHED)}
    gate("23_source_manifest_complete","all consumed authoritative paths",len(consumed),{m["absolute_path"] for m in manifest}==consumed,artifact("source_manifest.csv"))
    checks={g["gate_id"]:g["status"]=="pass" for g in gates}
    report={"contract_version":CONTRACT,"release_status":"conditional_producer_native_raw_key_unavailable","generated_utc":validation["generated_utc"],"generated_time_basis":"admitted_n9_validation_snapshot","checks":checks,"counts":{"inventory":len(inv),"candidate_edges":len(edges),"hypotheses":len(hyps),"primary_branches":len(continuum),"fits":len(fits),"continuum_bootstrap_edges":len(bedges)},"fit_freeze_sha256":fitfreeze,"nonclaims":["All fitted branches are ordinal-provisional diagnostics with ambiguous cross-N identity.","The envelope is non-statistical and branch alternatives are not exhaustive.","Lambda19 nearest roots are diagnostic only and do not identify operators."],"producer_limitations":["The authoritative N9 normalized CSV lacks native stable raw keys; the output preserves a verified 1000-key partition reconstructed with the frozen producer merge rule and does not call it an exact normalized-source join."]}
    if not all(checks.values()): raise ValueError("validation failed: "+repr([k for k,v in checks.items() if not v]))
    (out/"validation_report.json").write_text(json.dumps({"contract_version":CONTRACT,"status":report["release_status"],"gates":gates,"checks":checks,"counts":report["counts"],"producer_limitations":report["producer_limitations"]},indent=2)+"\n",encoding="utf-8"); (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    lines=["# N=6--9 spectrum extrapolation and Lambda=19 recomparison", "", "All displayed values are branch-resolved ordinal-provisional diagnostics. Sector cardinality changes at every target sector, so cross-N identity is ambiguous and no CFT operator identification is claimed.", "", "| Quantity | Count |", "|---|---:|", *[f"| {k} | {v} |" for k,v in report["counts"].items()], "", "The robustness envelope is non-statistical (model/window/LOO sensitivity), and branch uncertainty is explicitly not exhaustive. Lambda=19 edges retain every co-sector root; diagnostic nearest never assigns identity.", "", "Producer limitation: the authoritative N9 normalized CSV has no native stable raw key. This output retains a verified partition of all 1000 raw keys reconstructed under the frozen producer merge rule and labels that provenance honestly."]
    (out/"n6789_spectrum_extrapolation_report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    table=["# Branch-resolved ordinal diagnostic table", "", "These are identity-ambiguous finite-size diagnostics, not unique continuum operators. Every envelope is non-statistical and branch alternatives are not exhaustive.", "", "| trajectory | sector | M1 intercept | non-statistical envelope | identity |", "|---|---|---:|---:|---|", *[f"| {r['trajectory_id']} | ({r['sector_rep']},{r['spin']},{r['parity']}) | {r['delta_infinity_primary']:.8f} | [{r['envelope_lower']:.8f}, {r['envelope_upper']:.8f}] | ambiguous |" for r in continuum]]
    (out/"continuum_estimate_table.md").write_text("\n".join(table)+"\n",encoding="utf-8")
    if make_plot: make_figure(out,continuum,bedges)
    return report


def main(argv:list[str]|None=None)->int:
    p=argparse.ArgumentParser(); p.add_argument("--output-dir",type=Path); p.add_argument("--no-figure",action="store_true"); a=p.parse_args(argv); print(json.dumps(run(a.output_dir,not a.no_figure)["counts"],sort_keys=True)); return 0
if __name__=="__main__": raise SystemExit(main())
