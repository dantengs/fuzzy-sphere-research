#!/usr/bin/env python3
"""Offline, deterministic, fail-closed N=10 publication-bundle builder."""
from __future__ import annotations
import argparse,collections,csv,hashlib,json,math,shutil,sys,tempfile
from pathlib import Path
DEFAULTS={"v4":"/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_post_20260907_dqcp_spectrum_ope_analysis_v4","kk":"/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v8/merged","ope10":"/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3","threshold":"/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_n10_kk_threshold_scan_20260908_c20bb9a_v2/merged","census":"/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_dqcp_exact_census_20260908_eada2b0d18cf_v3_wave2/n10_workers8"}
P={"level_inventory":("v4","full_spectrum/level_inventory.csv"),"v4_sector_census":("v4","full_spectrum/sector_census.csv"),"trajectory_membership":("v4","full_spectrum/trajectory_membership.csv"),"spectrum_continuum":("v4","full_spectrum/continuum_summary.csv"),"spectrum_fits":("v4","full_spectrum/finite_size_fits.csv"),"full_validation":("v4","full_spectrum/validation.json"),"full_manifest":("v4","full_spectrum/source_manifest.csv"),"ope_input_snapshot":("v4","ope/input_snapshot.csv"),"raw_vs_projected":("v4","ope/raw_vs_projected.csv"),"ope_finite_fits":("v4","ope/finite_size_fits.csv"),"ope_continuum":("v4","ope/continuum_summary.csv"),"comparability":("v4","ope/comparability_matrix.csv"),"ope_validation":("v4","ope/validation.json"),"ope_manifest":("v4","ope/source_manifest.csv"),"projected_ope":("ope10","projected_ope.csv"),"ope_summary":("ope10","summary.csv"),"generator_coefficients":("ope10","generator_coefficients.csv"),"ope_sector_diagnostics":("ope10","sector_diagnostics.csv"),"ope_k2_sensitivity":("ope10","k2_sensitivity.csv"),"ope_recovery_provenance":("ope10","recovery_provenance.csv"),"kk_channel_diagnostics":("kk","channel_diagnostics.csv"),"kk_k2_modes":("kk","k2_modes.csv"),"kk_coverage":("kk","coverage_disposition.csv"),"kk_summary":("kk","merge_summary.csv"),"kk_provenance":("kk","merge_provenance.csv"),"threshold_summary":("threshold","channel_threshold_summary.csv"),"threshold_scan":("threshold","threshold_scan.csv"),"threshold_merge":("threshold","merge_summary.json"),"exact_sector_census":("census","sector_dimensions.csv"),"exact_pair_census":("census","pair_dimensions.csv"),"census_summary":("census","summary.json"),"census_provenance":("census","provenance.json"),"structural_estimates":("census","structural_estimates.csv")}
H={"level_inventory":"cc1fa8020e9f0472898e14fb5d232827c5d6f6a1772c65b406b01ca2345e2c8f","v4_sector_census":"10abed04a96d99ee20597b1781419c29d2fc3fbc7f37552a5fed4cd3b30a1379","trajectory_membership":"6ffb519d6e0fbf2444ef971a7d8b424058d56e9184ce3e812f7e627d44636d0e","spectrum_continuum":"a7fff90538957d9a7b2d117af3a8926565cfcff3c997c032edfa8a19811aa0a3","spectrum_fits":"059056108341865705f1058438e48ac64bb6a831c54f0a91dbeb280f1125d6ca","full_validation":"1e8d64a1d33bad34b803aec5775b0dea827e702ed36c8c5292896b226489ff58","full_manifest":"928f9c0be00b9abb9a7a166bd18064d795e42c279df2b099d7ef07bb1a9698e9","ope_input_snapshot":"fd8ab1deca28a9056cd3d9d459bb2f48899f0b0dd6ebd60b1dc991b184da9801","raw_vs_projected":"db0b625e175324a9c30540af78b36e3ed23ca4491477e9c86396740530d5fb53","ope_finite_fits":"11d667cb56bbebf5ecf66a34905d5715de6157bea2a37931eb101bd2556d54d8","ope_continuum":"a855dfde1bcb26f3477d93511bad9838c1824689428143951fb2af677194944d","comparability":"3c53ad968ebb6ddaaa1f9eac0c34240cba51006f34385c7d31cc31affe8cb2d6","ope_validation":"be5331f4cfc943d8000eac74111d67abf5351f9d740d585956f755b374ddc4b0","ope_manifest":"e46337af42c04dd3e05e3f7894dc7171c7e2c10477268c9589a261e5fe9edc79","projected_ope":"e7aee9fa12f23df324f96eab45bb77737e937df925e5cb5382a985fb99f2081d","ope_summary":"98b20c87535355bd0dd1b1e4d35944c5e730c40999f298c2d4cbc42030c2cef7","generator_coefficients":"273db3dc441802508a72ca9b34321c9dfb62e0b45e009271ef3debab3dc772a6","ope_sector_diagnostics":"cdd408641b7f2d69b0fe046275b43ce65a170de33fa84fd21e336d1979ef03e2","ope_k2_sensitivity":"e3321209f5e4dc6030bebbdf70f513b0c5f3685664fa1cad50306b575c6e9bae","ope_recovery_provenance":"37869cc2546873e29343ec020e804e15e6ac6c7b07037b1f7964aa1d12086e32","kk_channel_diagnostics":"a4bf854125287fa06ce04a98677d9397da1dc55ee77440c062a1c1d462492a71","kk_k2_modes":"e390a26f6b360d3094fe8019b744e4231644a1a246f0efd90affe4037458277d","kk_coverage":"b382f31f47e80bedb6660b0a0d6dc79cc1d47624aa579f132aeb06d0c4773da3","kk_summary":"84bc0ed3615e5a637ee9e8ca638271e15d9b78cf236c7af5c2bf49612eec7075","kk_provenance":"ff9a16be20fe665b0fd089fc4c8793d85ed193eb37245c45bd189c24a1bee6c8","threshold_summary":"e6f698e8a220ab9a8a24e98bc79b297a904dcb1d693be81d7bf5a21b81a7a44d","threshold_scan":"f6ce74e8e3cd9e0941dbecbc8dd00e5ff8569ae02c71562fc47966b38d2c6838","threshold_merge":"3bb44abd430b64caf4bdc0bc5b46b54042cece83deb85871e565dccff81cc9f8","exact_sector_census":"d8068b250a723618b82e8dfbc648d6467d43fe7a87ca659310dd6625869afb66","exact_pair_census":"c49b3dd0b165995636fda435fe08a632834ef46cecf59250d7c8640068d4e0d2","census_summary":"cc906b75c496b6dd0e639a99ebf1bdbd8374152295ab29d4a12d9c493662ca76","census_provenance":"67beb79e56b36414237dfdea1553351d358cc0a0fa11f8d2c250ff46ed8b83ff","structural_estimates":"03d6ae078c0ab034584b477ed921bdd2a163708f7f0330ca38cf90d657a63eb9"}
P.update({"v4_run_meta":("v4","run.meta"),"v4_exit_meta":("v4","exit.meta"),"v4_success":("v4","SUCCESS")})
H.update({"v4_run_meta":"98591d43095526d46c262228c959e82a8e4020dc7ec0b202925785e05ca3b4c8","v4_exit_meta":"bb0a6809a24aa527e7b250ec44980596caf819307823de899d29a7ad109019dc","v4_success":"c40f82b652f9ceb4e1c9ba4f1a44fb6ff4168fe1e4ce0270a459737acd2aecdc"})
HEAD=("delta_phi","delta_s","delta_t","delta_j","delta_stress","delta_tprime_projected","f_phi_phi_s_projected","f_phi_phi_j_projected","f_phi_phi_t_projected","f_phi_phi_stress_projected","f_phi_phi_tprime_projected","f_s_over_f_t_projected")
def sha(p):
 h=hashlib.sha256()
 with Path(p).open("rb") as f:
  for b in iter(lambda:f.read(1048576),b""):h.update(b)
 return h.hexdigest()
def rows(p):
 with Path(p).open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def put(p,x):
 if not x:raise ValueError("empty table "+Path(p).name)
 ks=list(x[0]);
 if any(set(r)!=set(ks) for r in x):raise ValueError("inconsistent table "+Path(p).name)
 with Path(p).open("w",encoding="utf-8",newline="") as f:w=csv.DictWriter(f,ks);w.writeheader();w.writerows(x)
def req(r,k):
 if k not in r:raise ValueError("missing required field "+k)
 return r[k]
def true(x):return str(x).lower() in ("true","1","yes")
def false(x):return str(x).lower() in ("false","0","no")
def n10(x):return [r for r in x if req(r,"nm")=="10"]
def src(meta,key,roots,test):
 if key not in H:raise ValueError("un-pinned critical source "+key)
 root,rel=P[key];p=roots[root]/rel
 if not p.is_file():raise ValueError("required source absent "+str(p))
 d=sha(p)
 if not test and d!=H[key]:raise ValueError("hash mismatch "+key)
 meta[key]={"path":str(p),"relative_path":rel,"sha256":d,"expected_sha256":H[key],"producer_contract":"frozen upstream artifact","reproduce_command":"see upstream frozen producer","claim_class":"diagnostic"};return p
def tagged(x,p,k,c="diagnostic"):return [dict(r,source_artifact_id=k,source_sha256=sha(p),claim_class=c) for r in x]
def one(x,label):
 if len(x)!=1:raise ValueError(label+" requires exactly one N=10 wide row")
 return x[0]
def json_doc(p):return json.loads(Path(p).read_text(encoding="utf-8"))
def json_value(x,key):
 if isinstance(x,dict):
  if key in x:return x[key]
  for v in x.values():
   try:return json_value(v,key)
   except KeyError:pass
 elif isinstance(x,list):
  for v in x:
   try:return json_value(v,key)
   except KeyError:pass
 raise KeyError(key)
def expect_json(x,key,value):
 try:got=json_value(x,key)
 except KeyError:raise ValueError("missing JSON gate "+key)
 if got!=value:raise ValueError("JSON gate "+key+" expected "+repr(value)+" got "+repr(got))
def passed_check_ids(x,label):
 checks=req(x,"checks")
 if not isinstance(checks,list) or any(not isinstance(c,dict) or set(c)!={"id","status"} for c in checks):raise ValueError(label+" checks schema changed")
 if any(req(c,"status")!="PASS" for c in checks):raise ValueError(label+" contains a failed check")
 ids=[req(c,"id") for c in checks]
 if len(ids)!=len(set(ids)):raise ValueError(label+" contains duplicate check ids")
 return set(ids)
def build(a):
 if len(a.builder_git_revision)!=40 or any(c not in "0123456789abcdef" for c in a.builder_git_revision):raise ValueError("builder git revision must be a full lowercase 40-hex commit")
 roots={k:Path(getattr(a,k)) for k in DEFAULTS}
 if a.output.exists():raise ValueError("create-only output exists")
 meta={};tmp=Path(tempfile.mkdtemp(prefix="n10bundle-",dir=str(a.output.parent)))
 try:
  s={k:src(meta,k,roots,a.testing_allow_unpinned) for k in P}
  run_meta=s["v4_run_meta"].read_text(encoding="utf-8");exit_meta=s["v4_exit_meta"].read_text(encoding="utf-8");success=s["v4_success"].read_text(encoding="utf-8")
  if "status=RUNNING" not in run_meta or "exit_code=0" not in exit_meta or "status=PASS" not in success:raise ValueError("v4 completion markers/status anomaly changed")
  fv=json_doc(s["full_validation"]);ov=json_doc(s["ope_validation"]);expect_json(fv,"status","PASS");expect_json(ov,"status","PASS")
  if passed_check_ids(fv,"full-spectrum validation")!={"inventory_complete","analysis_window_complete","membership_partition","fit_inputs_minimum_three_sizes","bootstrap_even_parity_only","bootstrap_many_to_many_unassigned","no_state_identity_overclaim"}:raise ValueError("full-spectrum validation contract changed")
  if passed_check_ids(ov,"OPE validation")!={"exact_N6_N10_coverage","all_source_quality_gates","fit_row_count","one_continuum_summary_per_observable","individual_OPE_lambda_eff_comparison_forbidden","Tprime_raw_identity_not_overclaimed"}:raise ValueError("OPE validation contract changed")
  tm=json_doc(s["threshold_merge"])
  for k,v in (("nm",10),("channel_count",9),("pass_count",6),("warn_count",3),("fail_count",0),("status","PASS_WITH_WARNINGS"),("heavy_ed_required",False),("cgroup_oom_kill_events",0)):expect_json(tm,k,v)
  cm=json_doc(s["census_summary"])
  for k,v in (("nm",10),("pair_count",10),("sector_count",20),("fixed_particle_hilbert_dimension",137846528820),("ten_pair_dimension_sum",261354458),("all_group_traces_agree",True),("all_sector_dimensions_agree",True),("registered_diagonal_reference_checked",True),("registered_sector_reference_checked",True),("review_required",False),("architecture_stop",False)):expect_json(cm,k,v)
  kk=one(n10(rows(s["kk_summary"])),"KK merge summary")
  if req(kk,"status")!="PASS" or tuple(int(req(kk,k)) for k in ("all_disposition_count","saved_spin0_4_count","kk_evidence_count","bootstrap_comparable_count"))!=(703,151,151,77):raise ValueError("KK merge summary")
  gs=one(n10(rows(s["ope_summary"])),"generator fit summary")
  if int(req(gs,"generator_fit_rank"))!=2 or not math.isfinite(float(req(gs,"generator_fit_condition"))) or float(req(gs,"generator_fit_condition"))>5000 or float(req(gs,"generator_fit_calibration_residual"))>5e-15 or any(not true(req(gs,k)) for k in ("generator_fit_accepted","generator_holdout_gate","generator_nonregression_gate","generator_condition_gate")) or req(gs,"status")!="dqcp_cached_generator_and_projection_validated":raise ValueError("generator fit gates")
  lev=n10(rows(s["level_inventory"]));inside=[r for r in lev if req(r,"analysis_window")=="inside_Delta_le_5p5"]
  if len(lev)!=703 or len(inside)!=206 or {int(req(r,"rank")) for r in lev}!=set(range(1,704)):raise ValueError("spectrum partition/rank")
  for r in lev:
   for k in ("level_id","delta","energy","spin","so5_rep","parity","exact_sector"):req(r,k)
   if not r["level_id"] or not r["spin"] or not r["so5_rep"] or not r["parity"] or not r["exact_sector"] or not math.isfinite(float(r["delta"])) or not math.isfinite(float(r["energy"])):raise ValueError("spectrum semantic field")
   if req(r,"analysis_window") not in ("inside_Delta_le_5p5","retained_outside_fit_window") or float(req(r,"max_h_residual"))>2.27e-7 or (r in inside and float(req(r,"max_h_residual"))>7.88e-13):raise ValueError("spectrum residual/window")
  put(tmp/"n10_spectrum_levels.csv",tagged(lev,s["level_inventory"],"level_inventory","prediction"))
  i=one(n10(rows(s["ope_input_snapshot"])),"input snapshot");q=one(n10(rows(s["projected_ope"])),"projected OPE");head=[]
  for k in HEAD:
   qv=str(float(req(q,"f_phi_phi_s_projected"))/float(req(q,"f_phi_phi_t_projected"))) if k=="f_s_over_f_t_projected" else req(q,k)
   if abs(float(req(i,k))-float(qv))>1e-10*max(1,abs(float(qv))):raise ValueError("headline mismatch "+k)
   d="derived" if k=="f_s_over_f_t_projected" else "projected"
   c="prediction"
   if k=="delta_j":d="calibration; alpha_current enforces Delta_J=2";c="calibration"
   if k=="delta_stress":d="coupling training condition; not an independent holdout";c="calibration"
   if k=="delta_tprime_projected":d="projected; nonzero variance; not an exact H eigenvalue"
   head.append({"observable":k,"value":qv,"definition":d,"normalization":"paper_unit_2pt","claim_class":c,"source_artifact_id":"projected_ope","source_sha256":sha(s["projected_ope"]),"energy_variance_tprime_projected":req(q,"energy_variance_tprime_projected") if k=="delta_tprime_projected" else ""})
  put(tmp/"n10_headline_observables.csv",head);raw=n10(rows(s["raw_vs_projected"]))
  if len(raw)!=5 or {req(r,"operator") for r in raw}!={"S","J","T","stress","Tprime"}:raise ValueError("raw/projected rows")
  put(tmp/"n10_ope_raw_projected.csv",tagged(raw,s["raw_vs_projected"],"raw_vs_projected","measurement"));audit={k:v for k,v in q.items() if any(z in k.lower() for z in ("projection","residual","variance","condition","rank"))};audit.update(source_artifact_id="projected_ope",source_sha256=sha(s["projected_ope"]),claim_class="diagnostic");put(tmp/"n10_ope_projection_audit.csv",[audit])
  for k,o in (("ope_summary","n10_generator_fit_gates.csv"),("generator_coefficients","n10_generator_coefficients.csv"),("ope_sector_diagnostics","n10_ope_sector_diagnostics.csv"),("ope_k2_sensitivity","n10_ope_k2_sensitivity.csv"),("ope_recovery_provenance","n10_ope_recovery_provenance.csv")):put(tmp/o,tagged(rows(s[k]),s[k],k))
  kd=n10(rows(s["kk_channel_diagnostics"]));
  if len(kd)!=61 or any(req(r,"status")!="PASS" or not true(req(r,"cutoff_closed")) or not false(req(r,"eigensolver_cutoff_sensitive")) or int(req(r,"nested50_missing_source_count"))!=0 for r in kd):raise ValueError("KK channel gates")
  put(tmp/"n10_kk_channel_diagnostics.csv",tagged(kd,s["kk_channel_diagnostics"],"kk_channel_diagnostics"))
  for k,o,n in (("kk_k2_modes","n10_k2_modes.csv",0),("kk_coverage","n10_kk_coverage.csv",703)):
   x=n10(rows(s[k]));
   if n and len(x)!=n:raise ValueError("KK coverage")
   put(tmp/o,tagged(x,s[k],k))
  ts=rows(s["threshold_summary"]);sc=rows(s["threshold_scan"]);w=sorted(req(r,"channel_id") for r in ts if req(r,"threshold_robustness_status")=="WARN");counts=collections.Counter(req(r,"channel_id") for r in sc)
  if len(ts)!=9 or len(sc)!=207 or set(counts)!={req(r,"channel_id") for r in ts} or set(counts.values())!={23} or w!=["n10_ch_0012","n10_ch_0022","n10_ch_0030"] or sum(req(r,"threshold_robustness_status")=="PASS" for r in ts)!=6 or any(req(r,"threshold_robustness_status")=="FAIL" for r in ts):raise ValueError("threshold scope/status")
  put(tmp/"n10_threshold_summary.csv",tagged(ts,s["threshold_summary"],"threshold_summary"));put(tmp/"n10_threshold_scan.csv",tagged(sc,s["threshold_scan"],"threshold_scan"))
  for k,o,n,agree in (("exact_sector_census","n10_exact_sector_census.csv",20,1),("exact_pair_census","n10_exact_pair_census.csv",10,0),("structural_estimates","n10_structural_estimates.csv",10,0)):
   x=rows(s[k]);
   if len(x)!=n or (agree and any(not true(req(r,"agreement")) for r in x)):raise ValueError("census "+k)
   put(tmp/o,tagged(x,s[k],k,"diagnostic"))
  sectors=rows(s["exact_sector_census"]);pairs=rows(s["exact_pair_census"]);structural=rows(s["structural_estimates"]);ten=int(req(cm,"ten_pair_dimension_sum"))
  if len({req(r,"sector_index") for r in sectors})!=20 or sum(int(req(r,"generating_function_dimension")) for r in sectors)!=ten or sum(int(req(r,"character_burnside_dimension")) for r in sectors)!=ten or any(int(req(r,"generating_function_dimension"))!=int(req(r,"character_burnside_dimension")) or int(req(r,"generating_function_dimension"))!=int(req(r,"reference_dimension")) for r in sectors):raise ValueError("exact sector dimension conservation")
  covered={req(r,k) for r in pairs for k in ("sector_index_plus","sector_index_minus")}
  if len({req(r,"pair_index") for r in pairs})!=10 or covered!={req(r,"sector_index") for r in sectors} or sum(int(req(r,"pair_basis_dimension_sum")) for r in pairs)!=ten:raise ValueError("exact pair dimension conservation")
  if len({req(r,"shard_id") for r in structural})!=10 or sum(int(req(r,"pair_basis_dimension_sum")) for r in structural)!=ten or any(int(req(r,"diagonal_configuration_count"))!=int(req(cm,"diagonal_configuration_count")) for r in structural):raise ValueError("structural census conservation")
  for k,o,n in (("ope_input_snapshot","finite_size_inputs.csv",5),("ope_continuum","continuum_diagnostics.csv",12),("ope_finite_fits","ope_finite_size_fits.csv",108),("spectrum_continuum","spectrum_continuum_diagnostics.csv",207),("spectrum_fits","spectrum_finite_size_fits.csv",1510),("trajectory_membership","spectrum_trajectory_membership.csv",1061)):
   x=rows(s[k]);x=[r for r in x if r.get("nm") in ("6","7","8","9","10")] if k=="ope_input_snapshot" else x
   if len(x)!=n:raise ValueError("continuum "+k)
   for r in x:r["envelope"]="nonstatistical"
   put(tmp/o,tagged(x,s[k],k))
  put(tmp/"normalization_and_comparability.csv",[{"normalization":"paper_unit_2pt","publication_status":"only publishable normalization","raw_projected_semantics":"raw candidates are not directly comparable to projected observables","bootstrap_comparability":"individual bootstrap OPE estimates are not directly comparable","fS_fT":"conditional only","mapping":"complete 2pt/CG/phase mapping not established","alternative":"unavailable","claim_class":"diagnostic","source_artifact_id":"comparability","source_sha256":sha(s["comparability"])}]);put(tmp/"systematics_and_claim_limits.csv",[{"item":"threshold_policy","status":"WARN","detail":"n10_ch_0012/n10_ch_0022/n10_ch_0030 policy-sensitive; never upgrade","claim_class":"diagnostic","source_artifact_id":"threshold_summary","source_sha256":sha(s["threshold_summary"])},{"item":"residuals","status":"WARN","detail":"inside <=7.88e-13; all <=2.27e-7","claim_class":"diagnostic","source_artifact_id":"level_inventory","source_sha256":sha(s["level_inventory"])},{"item":"Tprime_variance","status":"WARN","detail":"projected non-exact eigenstate; nonzero variance","claim_class":"diagnostic","source_artifact_id":"projected_ope","source_sha256":sha(s["projected_ope"])},{"item":"current_scale_calibration","status":"LIMIT","detail":"Delta_J=2 fixes alpha_current and is not an independent prediction","claim_class":"calibration","source_artifact_id":"projected_ope","source_sha256":sha(s["projected_ope"])},{"item":"stress_coupling_training","status":"LIMIT","detail":"Delta_stress is the finite-size coupling training condition and is not an independent holdout","claim_class":"calibration","source_artifact_id":"projected_ope","source_sha256":sha(s["projected_ope"])},{"item":"delta_s_bootstrap_tension","status":"LIMIT","detail":"the published bootstrap Delta_S comparison remains a physical-interpretation tension; the external target is not a bundled source, the nonstatistical continuum envelope does not resolve it, and it must not be used to retune this same dataset","claim_class":"interpretation","source_artifact_id":"comparability","source_sha256":sha(s["comparability"])},{"item":"run_metadata","status":"DISCLOSED","detail":"stale run.meta explicitly disclosed; exit_code=0, SUCCESS and validation PASS","claim_class":"provenance","source_artifact_id":"v4_run_meta","source_sha256":sha(s["v4_run_meta"])},{"item":"finite_vs_continuum","status":"LIMIT","detail":"finite N paper-grade; continuum conditional diagnostic","claim_class":"diagnostic","source_artifact_id":"ope_continuum","source_sha256":sha(s["ope_continuum"])}]);put(tmp/"source_ledger.csv",[dict(artifact_id=k,**v) for k,v in sorted(meta.items())]);put(tmp/"data_dictionary.csv",[{"table":p.name,"columns":",".join(rows(p)[0]),"meaning":"frozen publication-bundle table"} for p in sorted(tmp.glob("*.csv"))])
  m={"schema":"n10-publication-bundle-v1","builder_git_revision":a.builder_git_revision,"sources":meta,"scientific_files":{p.name:sha(p) for p in sorted(tmp.glob("*.csv"))}};(tmp/"artifact_manifest.json").write_text(json.dumps(m,sort_keys=True,indent=2)+"\n");(tmp/"receipt.json").write_text(json.dumps({"wall_seconds":None,"process_cpu_seconds":None,"allocated_cpus":None,"allocation_cpu_utilization_percent":None,"rss_bytes":None,"cgroup_memory_peak_bytes":None,"cgroup_swap_peak_bytes":None,"cgroup_cpu_stat":None,"cgroup_oom_kill":None},indent=2)+"\n");(tmp/"validation.json").write_text(json.dumps(validate(tmp),sort_keys=True)+"\n");(tmp/"SUCCESS").write_text("validated N=10 publication bundle\n");shutil.copy(Path(__file__).with_name("README.md"),tmp/"README.generated.md");(tmp/"PACKAGE.sha256").write_text("\n".join(sha(p)+"  "+p.name for p in sorted(tmp.iterdir()) if p.is_file() and p.name not in ("PACKAGE.sha256","receipt.json"))+"\n");tmp.replace(a.output)
 except Exception:shutil.rmtree(tmp,ignore_errors=True);raise
def validate(o):
 m=json.loads((o/"artifact_manifest.json").read_text());bad=[n for n,d in m["scientific_files"].items() if not (o/n).is_file() or sha(o/n)!=d]
 if bad or m.get("schema")!="n10-publication-bundle-v1" or len(m.get("builder_git_revision",""))!=40 or set(m.get("sources",{}))!=set(P):raise ValueError("scientific manifest/source mismatch "+",".join(bad))
 x=rows(o/"n10_spectrum_levels.csv");t=rows(o/"n10_threshold_summary.csv");scan=rows(o/"n10_threshold_scan.csv");counts=collections.Counter(req(r,"channel_id") for r in scan)
 expected={"n10_headline_observables.csv":12,"n10_ope_raw_projected.csv":5,"n10_kk_channel_diagnostics.csv":61,"n10_kk_coverage.csv":703,"n10_exact_sector_census.csv":20,"n10_exact_pair_census.csv":10,"n10_structural_estimates.csv":10,"finite_size_inputs.csv":5,"continuum_diagnostics.csv":12,"ope_finite_size_fits.csv":108,"spectrum_continuum_diagnostics.csv":207,"spectrum_finite_size_fits.csv":1510,"spectrum_trajectory_membership.csv":1061}
 if any(len(rows(o/n))!=c for n,c in expected.items()) or len(x)!=703 or sum(req(r,"analysis_window")=="inside_Delta_le_5p5" for r in x)!=206 or {int(req(r,"rank")) for r in x}!=set(range(1,704)) or len(t)!=9 or len(scan)!=207 or set(counts)!={req(r,"channel_id") for r in t} or set(counts.values())!={23} or sorted(req(r,"channel_id") for r in t if req(r,"threshold_robustness_status")=="WARN")!=["n10_ch_0012","n10_ch_0022","n10_ch_0030"]:raise ValueError("bundle invariant")
 return {"schema":"n10-publication-bundle-v1","valid":True,"scientific_file_count":len(m["scientific_files"])}
def main():
 p=argparse.ArgumentParser();s=p.add_subparsers(dest="cmd",required=True);b=s.add_parser("build");b.add_argument("--output",type=Path,required=True);b.add_argument("--builder-git-revision",required=True);b.add_argument("--testing-allow-unpinned",action="store_true")
 for k,v in DEFAULTS.items():b.add_argument("--"+k,default=v)
 q=s.add_parser("validate");q.add_argument("--output",type=Path,required=True);q=s.add_parser("verify-package");q.add_argument("--output",type=Path,required=True);a=p.parse_args()
 if a.cmd=="build":build(a)
 elif a.cmd=="validate":print(json.dumps(validate(a.output),sort_keys=True))
 else:
  for x in (a.output/"PACKAGE.sha256").read_text().splitlines():
   d,n=x.split("  ",1)
   if sha(a.output/n)!=d:raise ValueError("PACKAGE mismatch "+n)
  print("PACKAGE.sha256 OK")
if __name__=="__main__":
 try:main()
 except Exception as e:print("FAIL-CLOSED:",e,file=sys.stderr);sys.exit(2)
