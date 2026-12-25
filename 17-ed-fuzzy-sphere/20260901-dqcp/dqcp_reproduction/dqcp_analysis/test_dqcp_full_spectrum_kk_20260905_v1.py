#!/usr/bin/env python3
from __future__ import annotations
import csv, hashlib, importlib.util, shutil, unittest, uuid
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path

HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
TEST_TMP=HERE/"_test_tmp_full_kk_20260905_v1"
TEST_TMP.mkdir(exist_ok=True)
@contextmanager
def testdir():
 path=TEST_TMP/("case_"+uuid.uuid4().hex);path.mkdir()
 try:yield str(path)
 finally:shutil.rmtree(path)
def load(name,file):
 s=importlib.util.spec_from_file_location(name,HERE/file);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
builder=load("fullkk_builder","build_dqcp_full_spectrum_kk_plan_20260905_v1.py")
validator=load("fullkk_validator","validate_dqcp_full_spectrum_kk_20260905_v1.py")
cache_builder=load("fullkk_cache","build_dqcp_full_kk_cache_index_20260905_v1.py")
postprocessor=load("fullkk_post","postprocess_dqcp_full_spectrum_kk_20260905_v1.py")

FIELDS=("nm","rank","delta","energy","l2","ell","c2","so5_rep","particle_hole",
        "cartan_x1","cartan_x2","exchange_x","rotation_y","basis_dimension")
def write_csv(path,data):
 with path.open("w",newline="",encoding="utf-8") as f:
  w=csv.DictWriter(f,fieldnames=FIELDS);w.writeheader();w.writerows(data)
def row(rank,delta,energy,spin,c2,rep,p,z1,z2,x,ry):
 return dict(nm=5,rank=rank,delta=delta,energy=energy,l2=spin*(spin+1),ell=spin,c2=c2,
             so5_rep=rep,particle_hole=p,cartan_x1=z1,cartan_x2=z2,exchange_x=x,
             rotation_y=ry,basis_dimension=100)

class PlanTests(unittest.TestCase):
 def test_n5_synthetic_and_spin4(self):
  with testdir() as td:
   d=Path(td); normal=[row(1,0,1,0,0,"1",1,1,1,1,1),row(2,4,2,4,5,"14",1,1,1,1,1),
     row(3,3,1.8,1,2,"5",-1,1,1,1,-1),row(4,5.2,2.3,5,0,"1",1,1,1,1,-1),
     row(5,5.8,2.5,0,15,"C2=15.0",1,1,1,1,1)]
   sector=[]
   for item in normal[:3]:
    sector.extend([item,dict(item,rank=str(item["rank"])+"p",rotation_y=-item["rotation_y"])])
   write_csv(d/"n.csv",normal);write_csv(d/"s.csv",sector)
   result=builder.make_plan(5,d/"n.csv",d/"s.csv",d/"out",None,5.5,2e-7,8e-4)
   self.assertEqual(result["channels"],3);self.assertEqual(result["blocked"],0)
   ledger=validator.rows(d/"out"/"level_ledger.csv")
   self.assertIn("out_of_saved_window_Delta_gt_5p5",{r["kk_status"] for r in ledger})
   self.assertIn("no_lambda19_root_spin_gt4",{r["kk_status"] for r in ledger})
   self.assertIn(4,{int(r["spin"]) for r in validator.rows(d/"out"/"channel_plan.csv")})
   validator.validate_plan(d/"out")
 def test_inside_unresolved_rep_rejected(self):
  with testdir() as td:
   d=Path(td);bad=[row(1,5.0,2,0,15,"C2=15.0",1,1,1,1,1)]
   write_csv(d/"n.csv",bad);write_csv(d/"s.csv",bad)
   with self.assertRaisesRegex(ValueError,"unresolved"):
    builder.make_plan(5,d/"n.csv",d/"s.csv",d/"out",None,5.5,2e-7,8e-4)
 def test_real_plan_regressions(self):
  inputs=HERE/"full_spectrum_inputs_20260905_v1"
  cases={
   6:("n6_spectrum.csv","n6_spectrum_sector_states.csv","n6_existing_channel_diagnostics.csv",60,22,38),
   7:("n7_spectrum.csv","n7_spectrum_sector_states.csv","n7_existing_channel_diagnostics.csv",58,24,34),
   8:("n8_spectrum.csv","n8_spectrum_sector_states.csv","n8_existing_channel_diagnostics.csv",59,26,33),
   9:("so5_nm9_spectrum_normalized.csv","so5_nm9_full_spectrum_sector_states.csv",None,62,62,0),
   10:("nm10_spectrum_normalized_lossless.csv","nm10_spectrum_normalized_lossless.csv",None,61,61,0)}
  with testdir() as td:
   for nm,(normal,sector,existing,channels,computed,reused) in cases.items():
    out=Path(td)/f"n{nm}";builder.make_plan(nm,inputs/normal,inputs/sector,out,
      None,5.5,2e-7,8e-4,inputs/existing if existing else None)
    summary=validator.rows(out/"plan_summary.csv")[0]
    self.assertEqual((int(summary["channel_count"]),int(summary["computed_channel_count"]),
      int(summary["reused_channel_count"])),(channels,computed,reused))
    validator.validate_plan(out)
    self.assertTrue(all(abs(float(r["explicit_source_copy_fraction"])-1)<=1e-15
                        for r in validator.rows(out/"channel_plan.csv")))
    if nm in (6,7,8):
     channels={r["channel_id"]:r for r in validator.rows(out/"channel_plan.csv")}
     raw_by_channel=defaultdict(list)
     for r in validator.rows(inputs/f"existing_queue_n{nm}"/"raw_level_metrics.csv"):
      raw_by_channel[r["channel_id"]].append(r)
     energies=defaultdict(list)
     for r in validator.rows(out/"physical_multiplet_membership.csv"):
      energies[r["physical_multiplet_id"]].append(float(r["energy"]))
     used=set()
     for level in validator.rows(out/"level_ledger.csv"):
      if level["kk_status"]!="reuse_existing_classified":continue
      evidence_channel=channels[level["channel_id"]]["existing_channel_id"]
      expected=sum(energies[level["target_id"]])/len(energies[level["target_id"]])
      nearest=min(raw_by_channel[evidence_channel],key=lambda r:abs(float(r["energy"])-expected))
      self.assertLessEqual(abs(float(nearest["energy"])-expected),2e-6)
      identity=(evidence_channel,nearest["raw_index"])
      self.assertNotIn(identity,used);used.add(identity)
    if nm==10:
     self.assertEqual(len({r["physical_multiplet_id"] for r in validator.rows(out/"physical_multiplet_membership.csv")}),703)
     self.assertEqual(sum(float(r["delta"])<=5.5 and int(r["spin"])<=4 for r in validator.rows(out/"level_ledger.csv")),151)
     heavy=sorted(validator.rows(out/"shard_plan.csv"),key=lambda r:int(r["pair_basis_dimension_sum"]),reverse=True)
     self.assertEqual((heavy[0]["shard_id"],int(heavy[0]["pair_basis_dimension_sum"])),("n10_pair_05_06",43565189))
     self.assertEqual((heavy[1]["shard_id"],int(heavy[1]["pair_basis_dimension_sum"])),("n10_pair_15_16",43549313))
     self.assertEqual({r["resource_class"] for r in heavy[:2]},{"N10_intel_450G"})
     self.assertEqual({r["resource_class"] for r in heavy[2:]},{"N10_amd_360G"})
   classified=validator.rows(inputs/"n6_n8_existing_171_classified.csv")
   matched=[]
   for record in classified:
    ledger=validator.rows(Path(td)/f"n{record['norb']}"/"level_ledger.csv")
    candidates=[r for r in ledger if r["so5_rep"]==record["so5_rep"] and
      int(r["spin"])==int(record["spin"]) and r["parity"]==record["parity"] and
      abs(float(r["delta"])-float(record["delta"]))<=2e-6]
    self.assertEqual(len(candidates),1);self.assertEqual(candidates[0]["kk_status"],"reuse_existing_classified")
    matched.append(record["record_id"])
   self.assertEqual(len(set(matched)),171)

class CacheAndStaticTests(unittest.TestCase):
 def test_cache_manifest_parser_rejects_noncanonical(self):
  with testdir() as td:
   base=Path(td);results=base/"results";results.mkdir()
   for index,name in cache_builder.ROOTS.items():
    root=results/name;root.mkdir();state=f"zero_sector_{index:02d}_states.jls";meta=f"zero_sector_{index:02d}.csv"
    labels={1:(1,1,1,1,1),2:(1,1,1,1,-1),13:(-1,1,1,-1,1)}[index]
    metadata=("nm,nf,ne,u0,v0,state_count,particle_hole,cartan_x1,cartan_x2,exchange_x,rotation_y,states_file\n"
              f"10,4,20,1.0,-0.9437,50,{','.join(map(str,labels))},{state}\n").encode()
    (root/state).write_bytes(b"state");(root/meta).write_bytes(metadata)
    manifest=f"{hashlib.sha256(b'state').hexdigest()}  {state}\n{hashlib.sha256(metadata).hexdigest()}  {meta}\n"
    (root/"sha256.txt").write_bytes(manifest.encode("ascii"))
    marker=f"status=PASS\nmanifest_sha256={hashlib.sha256(manifest.encode()).hexdigest()}\n"
    (root/"SUCCESS").write_bytes(marker.encode("ascii"));(root/"VALIDATED").write_bytes(marker.encode("ascii"))
   old=__import__('sys').argv;__import__('sys').argv=["x","--results-root",str(results),"--out",str(base/"index.csv")]
   try:cache_builder.main()
   finally:__import__('sys').argv=old
   index_rows=validator.rows(base/"index.csv")
   self.assertEqual(len(index_rows),3)
   sector13=next(r for r in index_rows if r["state_path"].endswith("zero_sector_13_states.jls"))
   self.assertEqual((sector13["particle_hole"],sector13["cartan_x1"],sector13["cartan_x2"],
                     sector13["exchange_x"],sector13["rotation_y"]),("-1","1","1","-1","1"))
   (results/cache_builder.ROOTS[1]/"sha256.txt").write_bytes(("0"*64+" ../evil\n").encode("ascii"))
   __import__('sys').argv=["x","--results-root",str(results),"--out",str(base/"bad.csv")]
   try:
    with self.assertRaises(ValueError):cache_builder.main()
   finally:__import__('sys').argv=old
 def test_static_resource_and_model_contract(self):
  runner=(HERE/"dqcp_full_spectrum_kk_shard_20260905_v1.jl").read_text(encoding="utf-8")
  contract=(HERE/"dqcp_full_spectrum_kk_contract_20260905_v1.jl").read_text(encoding="utf-8")
  self.assertIn("spin in 0:4",runner);self.assertIn("(2spin - 1) / spin",contract)
  self.assertNotIn("k2=max(",runner);self.assertIn("raw K2 spectrum fails positivity",runner)
  self.assertIn("coefficient_real",runner);self.assertIn("eigensolver_cutoff_sensitive",runner)
  self.assertNotIn("Lambda23",runner+contract);self.assertNotIn("six-flavour",runner+contract)
  for name,memory in (("n6_v1","16G"),("n7_v1","48G"),("n8_v1","192G")):
   text=(HERE/f"clusterseu_20260905_dqcp_full_kk_{name}.slurm.sh").read_text()
   self.assertIn("--partition=7day",text);self.assertIn(f"--mem={memory}",text);self.assertIn("--cpus-per-task=64",text)
   self.assertNotIn("--exclusive",text)
  self.assertIn("--mem=320G",(HERE/"clusterseu_20260905_dqcp_full_kk_n9_v1.slurm.sh").read_text())
  self.assertIn("--mem=360G",(HERE/"clusterseu_20260905_dqcp_full_kk_n10_light_v1.slurm.sh").read_text())
  heavy=(HERE/"clusterseu_20260905_dqcp_full_kk_n10_heavy_pilot_v1.slurm.sh").read_text()
  self.assertIn("--cpus-per-task=96",heavy);self.assertIn("--array=3,8%1",heavy)
  manifest=(HERE/"build_dqcp_full_kk_deployment_manifest_20260905_v1.py").read_text()
  self.assertNotIn('clusterseu_20260905_dqcp_full_kk_n5_v1.slurm.sh",',manifest)
 def test_postprocess_preserves_raw57_and_exact_candidates(self):
  with testdir() as td:
   d=Path(td);merged=d/"merged";merged.mkdir()
   coverage=[dict(model_id="so5_dqcp_sp4_half_filled",nm=10,target_id="a",delta=3,so5_rep=14,
                  spin=2,parity="+",classification="K_primary_subspace_supported"),
             dict(model_id="so5_dqcp_sp4_half_filled",nm=10,target_id="b",delta=4,so5_rep=81,
                  spin=3,parity="+",classification="K_mixed"),
             dict(model_id="so5_dqcp_sp4_half_filled",nm=10,target_id="c",delta=2,so5_rep=5,
                  spin=0,parity="-",classification="K_descendant_dominated")]
   with (merged/"coverage_disposition.csv").open("w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=list(coverage[0]));w.writeheader();w.writerows(coverage)
   (merged/"sha256.txt").write_text("fixture\n",encoding="ascii")
   marker=f"status=PASS\nmanifest_sha256={validator.sha(merged/'sha256.txt')}\n"
   (merged/"VALIDATED").write_text(marker,encoding="ascii");(merged/"SUCCESS").write_text(marker,encoding="ascii")
   old=__import__('sys').argv;__import__('sys').argv=["x","--merge-dir",str(merged),
     "--lambda19-roots",str(HERE/"full_spectrum_inputs_20260905_v1/bootstrap_lambda19_roots.csv"),
     "--lambda19-raw57",str(HERE/"full_spectrum_inputs_20260905_v1/bootstrap_lambda19_roots_raw57.csv"),
     "--out",str(merged/"classification_counts.csv")]
   try:postprocessor.main()
   finally:__import__('sys').argv=old
   comparison={r["target_id"]:r for r in validator.rows(merged/"lambda19_exact_rep_spin_comparison.csv")}
   self.assertEqual(comparison["a"]["lambda19_root_count"],"4")
   self.assertEqual(comparison["b"]["comparison_disposition"],"unavailable_exact_rep_spin")
   raw57=validator.rows(merged/"lambda19_raw57_disposition.csv")
   self.assertEqual((len(raw57),sum(r["comparison_eligible"]=="False" for r in raw57)),(57,14))
   self.assertTrue((merged/"POSTPROCESSED").is_file())

if __name__=="__main__":unittest.main()
