"""Fail-closed aggregate of actual N4/N6 evidence and independent N11 identity.

Manifest JSON: identity, import_contract; N4/N6 objects each with baseline_smoke, candidate_smoke,
cache, sharing, comparisons (00 and for N6 also 01), gamma_fixture, gamma0_ope,
gamma2_ope. All entries are paths; relative paths resolve beside the manifest.
No test execution or missing evidence can be replaced by a caller-supplied bool.
"""
import argparse
import hashlib
import json
import math
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUN = "3df36f5b44a20455875ad66504a65a50770adcbbfe7c2f4365f5d46ee754b3f2"
BASIS = "1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5"


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def tree(root):
    root = Path(root)
    return hashlib.sha256("\n".join(p.relative_to(root).as_posix()+":"+sha(p) for p in sorted(root.rglob("*.jl"))).encode()).hexdigest()


def aggregate(manifest, candidate_code, reference_code):
    manifest, candidate_code, reference_code = map(Path, (manifest, candidate_code, reference_code))
    config = json.loads(manifest.read_text())
    pins = {str(manifest.resolve()): sha(manifest)}

    def path(name):
        q = Path(name)
        return q if q.is_absolute() else manifest.parent/q

    def read(name):
        q = path(name)
        need(q.is_file(), "Missing evidence: "+str(q))
        pins[str(q.resolve())] = sha(q)
        return (json.loads(q.read_text()) if q.suffix == ".json" else tomllib.loads(q.read_text())), q

    reference = tree(reference_code)
    candidate = hashlib.sha256((tree(candidate_code)+"|import="+sha(candidate_code.parent.parent/"migration/CheckpointImport.jl")).encode()).hexdigest()
    for f in ("physical_model.jl", "so5_c2_density_phase.jl", "ZhouGenerator.jl", "KKProjection.jl"):
        need(sha(reference_code/f) == sha(candidate_code/f), "Immutable physics changed: "+f)
    identity, _ = read(config["identity"])
    need(identity["status"] == "identity_only_not_scientific_acceptance", "Wrong N11 identity scope")
    need(identity["candidate_code_sha256"] == candidate, "N11 identity from stale candidate")
    need(identity["exporter_sha256"] == sha(HERE/"export_identity.jl"), "Identity exporter changed")
    need(hashlib.sha256(identity["semantic_toml"].encode()).hexdigest() == identity["semantic_sha256"], "Semantic digest mismatch")
    sem = tomllib.loads(identity["semantic_toml"])
    need(sem == identity["semantic_identity"], "Semantic table/text mismatch")
    need(sem["N"] == 11 and sem["g"] == .9753477137817606 and sem["source_run_sha"] == RUN and sem["basis_sha"] == BASIS, "Wrong frozen N11 identity")
    need(sem["source_manifest_sha"] == sha(candidate_code.parent.parent/"migration/frozen_source_manifest.toml"), "N11 source manifest differs")
    need(sha(identity["profile_path"]) == identity["profile_sha256"], "N11 profile changed")
    imported, _ = read(config["import_contract"])
    need(imported["status"] == "import_contract_tests_pass" and imported["scope"] == "synthetic_2x2_contract_only_not_physics", "Actual import contract test receipt missing")
    need(imported["test_sha256"] == sha(candidate_code.parent.parent/"migration/test_import.jl") and imported["helper_sha256"] == sha(candidate_code.parent.parent/"migration/CheckpointImport.jl"), "Import contract evidence stale")
    need(imported["warm_cache_index_mutation_rejected"] is True and imported["independent_seed_provenance_rejected"] is True, "Import negative tests incomplete")
    summaries = {}
    for N in (4, 6):
        c = config[f"N{N}"]
        smokes, smoke_profiles = {}, {}
        for role, expected in (("baseline", reference), ("candidate", candidate)):
            d, q = read(c[role+"_smoke"])
            need(d["status"] == "passed" and d["N"] == N, "Actual smoke missing/failing")
            need(d["code_sha"] == expected, "Smoke stale producer code")
            need(d["test_sha"] == sha(candidate_code.parent/"tests/smoke.jl"), "Smoke test code changed")
            profile = q.parent/"profile.toml"
            need(sha(profile) == d["profile_sha"], "Smoke profile changed")
            need(all(d[f"L{l}_sources"] > 0 for l in (0,1,2)), "Smoke lacks source coverage")
            pins[str(profile.resolve())] = sha(profile)
            smokes[role] = d
            smoke_profiles[role] = tomllib.loads(profile.read_text())
        need(all(smoke_profiles["baseline"][k] == smoke_profiles["candidate"][k] for k in ("N","g","source_run_sha256","basis_sha256")), "Baseline/candidate lowN inputs differ")
        cache, _ = read(c["cache"])
        need(cache["status"] == "passed" and cache["N"] == N and cache["code_sha"] == candidate, "Cache gate missing/stale")
        need(cache["test_sha"] == sha(candidate_code.parent/"tests/cache_semantics.jl"), "Cache negative test changed")
        sharing, _ = read(c["sharing"])
        need(sharing["status"] == "actual_lowN_ordered_pair_SG_sharing_pass" and sharing["N"] == N and sharing["candidate_code_sha"] == candidate, "Sharing gate missing/stale")
        need(sharing["script_sha"] == sha(candidate_code.parent/"tests/kk_sharing_correctness.jl"), "Sharing test changed")
        need(sharing["frozen_reference_run_kk_sha"] == sha(reference_code/"run_kk.jl"), "Sharing reference changed")
        expected_pairs = {(0,0)} if N == 4 else {(0,0),(0,1)}
        need({tuple(r["pair"]) for r in sharing["pairs"]} == expected_pairs and len(sharing["pairs"]) == len(expected_pairs), "Sharing ordered-pair inventory")
        for r in sharing["pairs"]:
            need(r["angular_edges"] == 7 and r["shared_SG_builds"] == 2 and r["baseline_SG_builds"] == 14, "Sharing edge inventory")
            need(all(r[k] is True for k in ("SG_readonly","all_original_sources_used","all_four_threshold_projectors_match")), "Sharing correctness failed")
            need(all(math.isfinite(r[k]) and r[k] >= 0 for k in ("max_overlap_error","max_Gram_error","max_full_image_difference_norm")), "Invalid sharing metrics")
        need(set(c["comparisons"]) == ({"00"} if N == 4 else {"00","01"}), "Production comparison inventory")
        comparison_paths = {}
        for pair, name in c["comparisons"].items():
            d, q = read(name); comparison_paths[pair] = q
            need(d["status"] == "actual_production_array_subspace_projector_equivalence_pass" and d["pair"] == [int(pair[0]),int(pair[1])], "Production comparison missing/failing")
            need(d["producer_code_sha256"] == dict(baseline=reference, optimized=candidate), "Comparison stale release")
            need(d["physical_identity"] == {k:smoke_profiles["candidate"][k] for k in ("source_run_sha256","basis_sha256")}, "Comparison lowN source differs from smoke")
            need(d["reviewer_sha256"] == sha(HERE/"compare_production.jl"), "Production comparator changed")
            for checkpoint, expected in d["input_payload_sha256"].items():
                need(sha(Path(checkpoint)/"payload.jls") == expected, "Compared payload changed")
            need({(r["L"],r["threshold"]) for r in d["projection_channels"]} == {(l,t) for l in (0,1,2) for t in (.05,.1,.25,.5)}, "Projection threshold coverage")
        fixture, fixture_path = read(c["gamma_fixture"])
        need(fixture["status"] == "fresh_full_original_gamma_fixture_pass" and fixture["N"] == N and fixture["script_sha"] == sha(candidate_code.parent/"tests/kk_gamma_fixture.jl"), "Full fresh Gamma fixture gate")
        need(fixture["source_original_count"] == smokes["candidate"]["L0_sources"], "Fresh Gamma truncates saved sources")
        opes = {}
        for rank in (0,2):
            d,q = read(c[f"gamma{rank}_ope"]); opes[rank] = (d,q)
            need(d["status"] == "fresh_Q_contraction_on_pinned_Gamma_pass" and d["source_L"] == 0 and d["target_L"] == rank, "Fresh OPE contraction failed")
            need(d["comparison_sha256"] == sha(comparison_paths["00"]) and d["reviewer_sha256"] == sha(HERE/"compare_projected_ope.py"), "OPE bound to stale Q/comparator")
            gdir = fixture_path.parent/f"gamma_r{rank}_L0_L{rank}"
            need(d["gamma_sha256"] == sha(gdir/"matrix.csv") and d["identity_sha256"] == sha(gdir/"identity.toml"), "OPE Gamma evidence changed")
            need({r["threshold"] for r in d["results"]} == {.05,.1,.25,.5} and len(d["results"]) == 4, "OPE threshold coverage")
            need(all(math.isfinite(r["normalization"]) and r["normalization"] > 1e-12 for r in d["results"]), "Invalid OPE normalization")
        need(opes[2][0]["normalization_reference_sha256"] == sha(opes[0][1]), "Tensor normalization not bound to Gamma0")
        summaries[f"N{N}"] = dict(status="passed", pairs=sorted(c["comparisons"]), source_counts=[smokes["candidate"][f"L{l}_sources"] for l in (0,1,2)])
    return dict(schema="n11-cpu-opt-lowN-scientific-acceptance-v1", status="passed", candidate_code_sha256=candidate,
                semantic_sha256=identity["semantic_sha256"], N4_complete_equivalence=True, N6_complete_equivalence=True,
                source_gauge_KK_Q_Hmix_OPE_pass=True, readonly_shared_segments_pass=True,
                aggregator_sha256=sha(__file__), input_sha256=pins, numerical_scope="actual N4/N6; N11 physical identity only; N11 performance and physics benchmark still required"), summaries


def main():
    p=argparse.ArgumentParser();p.add_argument("manifest",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--candidate-code",type=Path,required=True);p.add_argument("--reference-code",type=Path,required=True);a=p.parse_args()
    need(not a.output.exists(), "Preserve previous scientific acceptance")
    result,summaries=aggregate(a.manifest,a.candidate_code,a.reference_code)
    lines=[]
    for key,value in result.items():
        if key=="input_sha256":continue
        lines.append(json.dumps(key)+" = "+("true" if value is True else json.dumps(value)))
    lines.append("\n[input_sha256]")
    lines.extend(json.dumps(k)+" = "+json.dumps(v) for k,v in result["input_sha256"].items())
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x",encoding="utf-8") as stream:stream.write("\n".join(lines)+"\n")
    print(json.dumps(dict(status="passed",candidate_code_sha256=result["candidate_code_sha256"],tests=summaries)))


if __name__=="__main__":main()
