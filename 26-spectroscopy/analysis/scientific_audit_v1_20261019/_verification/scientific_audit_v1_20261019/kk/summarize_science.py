"""Reproduce concise science inventories from audited CSVs; no source mutation."""
from pathlib import Path
import argparse, csv, json, math, unittest
from independent_kk_audit import HERE, readcsv, writecsv, writejson, sha

def sigma_counts(rows):
    for r in rows:
        if not all(math.isfinite(float(r[k])) and float(r[k])>=0 for k in ("sigmaE","sigma_Delta")):
            raise ValueError("nonfinite or negative energy spread")
    return dict(candidates=len(rows),sigmaE_le_0p05=sum(float(r["sigmaE"])<=.05 for r in rows),
                sigmaDelta_le_0p05=sum(float(r["sigma_Delta"])<=.05 for r in rows),
                max_sigmaDelta=max((float(r["sigma_Delta"]) for r in rows),default=0.))

class SummaryTests(unittest.TestCase):
    def test_units_positive(self):
        self.assertEqual(sigma_counts([dict(sigmaE=.08,sigma_Delta=.04)])["sigmaE_le_0p05"],0)
        self.assertEqual(sigma_counts([dict(sigmaE=.08,sigma_Delta=.04)])["sigmaDelta_le_0p05"],1)
    def test_threshold_boundary(self): self.assertEqual(sigma_counts([dict(sigmaE=.05,sigma_Delta=.05)])["sigmaE_le_0p05"],1)
    def test_nan_negative(self):
        with self.assertRaises(ValueError): sigma_counts([dict(sigmaE="nan",sigma_Delta=.01)])
    def test_negative_spread(self):
        with self.assertRaises(ValueError): sigma_counts([dict(sigmaE=.01,sigma_Delta=-.01)])

def tests():
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(SummaryTests))
    writejson(HERE/"summary_tool_test_receipt.json",dict(tests=result.testsRun,failures=len(result.failures),errors=len(result.errors),success=result.wasSuccessful(),tool_sha256=sha(__file__)))
    if not result.wasSuccessful(): raise SystemExit(1)

def build():
    t=json.loads((HERE/"summary_tool_test_receipt.json").read_text(encoding="utf-8"))
    if not t["success"] or t["tool_sha256"]!=sha(__file__): raise RuntimeError("test current summary tool first")
    c=readcsv(HERE/"corrected_generic_candidate_inventory.csv"); tracks=readcsv(HERE/"corrected_cross_N_tracks.csv"); s=readcsv(HERE/"structurally_automatic_lowK.csv")
    critical=["35prime|L0|P+1|r1","14|L2|P+1|r3","35|L2|P-1|r3","81|L2|P+1|r1","C2=20_ambiguous|L0|P-1|r1","35|L3|P+1|r2","35prime|L2|P-1|r1","30|L3|P-1|r2"]
    h=[r for r in c if r["N"]=="10" and r["operator_key"] in critical]; writecsv(HERE/"highlighted_N10_modes.csv",h)
    Ds=[r for r in c if r["original_paper_PD"]=="D"]; writecsv(HERE/"paper_D_lowK_conflicts.csv",Ds)
    blanks=[r for r in tracks if r["corrected_category"]=="paper_blank_primary_candidate" and r["all_thresholds_all_N5_10"]=="True"]; writecsv(HERE/"paper_blank_four_threshold_all_N_tracks.csv",blanks)
    mainkeys={(r["N"],r["sector"],r["L"],r["raw_index"]) for r in c}
    sm=[r for r in s if (r["N"],r["sector"],r["L"],r["raw_index"]) in mainkeys]; writecsv(HERE/"structural_zero_main_candidates.csv",sm)
    ns=[dict(N=n,**sigma_counts([r for r in c if r["N"]==str(n)]),structural_zero_main=sum(r["N"]==str(n) for r in sm)) for n in range(5,11)]
    cn=[r for r in tracks if r["default_all_N5_10"]=="True" and r["corrected_category"] in ("paper_blank_primary_candidate","outside_paper_track_inventory")]
    sc=sigma_counts(c)
    summary=dict(default_candidate_N_rows=len(c),legacy_sigmaE_le_0p05=sc["sigmaE_le_0p05"],sigmaDelta_le_0p05=sc["sigmaDelta_le_0p05"],max_sigmaDelta=sc["max_sigmaDelta"],by_N=ns,paper_D_candidate_N_rows=len(Ds),paper_D_candidate_tracks=len({r["track_id"] for r in Ds}),structural_zero_main_N_rows=len(sm),structural_zero_main_tracks=len({r["track_id"] for r in sm}),common_new_tracks=len(cn),common_new_irrep_ambiguous=[r for r in cn if r["irrep_unambiguous"]=="False"],highlighted_N10=h)
    writejson(HERE/"science_metrics.json",summary)
    print(json.dumps({k:v for k,v in summary.items() if k not in ("highlighted_N10","common_new_irrep_ambiguous")},ensure_ascii=False,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(); p.add_argument("command",choices=["test","build"]); args=p.parse_args()
    tests() if args.command=="test" else build()
