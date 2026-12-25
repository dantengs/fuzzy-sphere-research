"""Independent finite-window KK audit. Stdlib CSV joins + NumPy linear algebra.

Usage: python independent_kk_audit.py test|audit|primitives [--export DIR]
All outputs are beside this file. Source data are never changed.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, math, unittest
from collections import Counter, defaultdict
from pathlib import Path
import tomllib
import numpy as np

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1] / "Nle10_stable_release_20261019"
KKROOT = RELEASE / "inputs" / "kk_diagnostics"
SPECTRUM = RELEASE / "results" / "kk_update_20261019" / "spectrum"
OLD = RELEASE / "results" / "kk_update_20261019" / "kk_candidates"
ENERGY_ATOL, C2_ATOL, ARITH_RTOL = 1e-8, 1e-5, 1e-10
THRESHOLDS = (.05, .1, .25, .5)

def readcsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def writecsv(path, rows):
    rows = list(rows)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with Path(path).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fields); w.writeheader(); w.writerows(rows)

def writejson(path, obj):
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def yes(x): return str(x).lower() in ("true", "1", "yes")
def num(x):
    try: return float(x)
    except (ValueError, TypeError): return math.nan
def integer(x):
    y=num(x)
    if not math.isfinite(y) or abs(y-round(y)) > 1e-7: raise ValueError(f"noninteger {x!r}")
    return int(round(y))
def rawkey(r): return integer(r["N"]),r["sector"],integer(r["L"]),integer(r.get("raw_index",r.get("index")))
def modekey(r, field="mode"):
    return integer(r["N"]),r["sector"],integer(r["L"]),integer(r["C2"]),float(r["threshold"]),integer(r[field])
def unique(rows, key):
    ans={}
    for r in rows:
        k=key(r)
        if k in ans: raise ValueError(f"duplicate exact key {k}")
        ans[k]=r
    return ans
def require_close(a,b,atol):
    a,b=float(a),float(b)
    if not math.isfinite(a+b) or abs(a-b)>atol: raise ValueError(f"mismatch {a} {b}, atol {atol}")
def arithmetic_error(a,b):
    """Frobenius/scalar relative error, denominator max(1, norms).
    The unit floor is explicit because exact-zero norms otherwise lack a relative error.
    """
    a,b=np.asarray(a),np.asarray(b)
    if a.shape != b.shape or not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)):
        return math.inf
    return float(np.linalg.norm(a-b)/max(1.,float(np.linalg.norm(a)),float(np.linalg.norm(b))))
def exact_raw_join(d, raw):
    r=raw[rawkey(d)]  # no approximate energy search
    require_close(d["raw_energy"],r["energy"],ENERGY_ATOL)
    require_close(d["C2"],r["C2"],C2_ATOL)
    return r
def paper_inventory(rows): return unique(rows, lambda r:r["N10_track_id"])
def paper_category(state, paper):
    if yes(state.get("is_calibration_anchor")): return "vacuum_or_calibration_anchor"
    p=paper.get(state["track_id"])
    if p is None: return "outside_paper_track_inventory"
    if not yes(p["transfer_authorized"]): return "paper_entry_exists_identity_unresolved"
    return {"P":"published_P_supported", "D":"published_D_KK_conflict_diagnostic", "":"paper_blank_primary_candidate"}[p["paper_PD"]]

def source_guard(source_E, target_E, target_full, target_frontier, atol=ENERGY_ATOL):
    """All energies below E_source-atol are represented if full or frontier covers it.
    This assumes target_frontier is a certified converged-energy frontier, not max(saved E).
    """
    return np.ones(len(source_E),dtype=bool) if target_full else np.asarray(source_E)-atol <= target_frontier

def reconstruct_k2(edges, coefficients, source_ids, source_E, source_C2, li):
    """Construct K=sum c_a M_a, impose lowering and same-internal-irrep masks,
    then sum (2lf+1)/(2li+1) K†K. source_ids use 1-based cache convention.
    """
    ids=np.asarray(source_ids,dtype=int)-1
    E=np.asarray(source_E,float); C=np.asarray(source_C2,float)
    if len(set(ids.tolist())) != len(ids) or np.any(ids<0) or np.any(ids>=len(E)):
        raise ValueError("invalid or duplicate source ids")
    coeff=np.asarray(coefficients,float)
    k2=np.zeros((len(ids),len(ids)),dtype=complex); details=[]
    for edge in edges:
        if edge["li"] != li: raise ValueError("edge li mismatch")
        ee=np.asarray(edge["source_E"],float); cc=np.asarray(edge["source_C2"],float)
        if arithmetic_error(ee,E)>ARITH_RTOL or np.max(np.abs(cc-C),initial=0)>C2_ATOL:
            raise ValueError("edge source mismatch")
        M=np.asarray(edge["overlaps"])
        if M.ndim!=3 or M.shape[0]!=len(coeff) or M.shape[2]!=len(E):
            raise ValueError("primitive overlap dimensions")
        target_E=np.asarray(edge["target_E"],float); target_C=np.asarray(edge["target_C2"],float)
        if M.shape[1] != len(target_E) or len(target_C)!=len(target_E): raise ValueError("target dimensions")
        A=np.tensordot(coeff,M,axes=(0,0))[:,ids]
        mask=(target_E[:,None] < E[ids][None,:]-edge["energy_atol"])
        mask &= (np.abs(target_C[:,None]-C[ids][None,:])<=C2_ATOL)
        K=np.where(mask,A,0.)
        weight=(2*edge["lf"]+1)/(2*li+1)
        k2 += weight*(K.conj().T@K)
        details.append(dict(lf=edge["lf"],weight=weight,lowering_entries=int(mask.sum()),
                            squared_norm=float(np.linalg.norm(K)**2),
                            all_sources_guarded=bool(np.all(source_guard(E[ids],target_E,edge["target_full"],edge["target_frontier"],edge["energy_atol"])))))
    return np.real_if_close(k2),details

def mode_metrics(Q,K2,E):
    Q,K2,E=np.asarray(Q),np.asarray(K2),np.asarray(E)
    if Q.ndim!=2 or Q.shape[0]!=len(E) or K2.shape!=(len(E),len(E)): raise ValueError("mode dimensions")
    energy=np.real(np.sum(Q.conj()*(E[:,None]*Q),axis=0))
    sigma=np.sqrt(np.maximum(0.,np.real(np.sum(np.abs(Q)**2*(E[:,None]-energy[None,:])**2,axis=0))))
    return dict(orthogonality=arithmetic_error(Q.conj().T@Q,np.eye(Q.shape[1])),
                K2=np.real(np.diag(Q.conj().T@K2@Q)),energy=energy,sigmaE=sigma,
                lowK_weight=np.sum(np.abs(Q)**2,axis=1))

def support(d, state, mode):
    if not yes(state["raw_quality_pass"]): return "raw_quality_gate_failed"
    if not yes(d["guarded"]): return "raw_source_not_guarded"
    if d["missing_L"]: return "missing_lowering_L"
    if mode is None: return "no_saved_lowK_mode"
    fields=("lowK_weight","best_mode_weight","best_mode_sigmaE","best_mode_K2")
    if not all(math.isfinite(num(d[f])) for f in fields): return "nonfinite_KK_diagnostic"
    if num(d["lowK_weight"])<.9: return "lowK_subspace_weight_below_0p9"
    if num(d["best_mode_weight"])<.9: return "lowK_overlap_distributed_across_modes"
    if integer(mode["dominant_raw_index"])!=integer(d["raw_index"]): return "mode_dominant_raw_index_mismatch"
    if num(d["best_mode_K2"])>num(d["threshold"])+1e-6: return "projected_K2_above_threshold"
    if num(d["best_mode_sigmaE"])> .05: return "strong_lowK_support_with_energy_mixing"
    return "guarded_nearly_pure_lowK_candidate" if num(d["best_mode_sigmaE"])<=1e-8 else "guarded_mixed_lowK_candidate"

class GeneralToolsTests(unittest.TestCase):
    def test_exact_join_positive(self):
        r=dict(N=5,sector="a",L=0,index=3,energy=2.,C2=4)
        d=dict(N=5,sector="a",L=0,raw_index=3,raw_energy=2.+5e-9,C2=4+2e-6)
        self.assertIs(exact_raw_join(d,unique([r],rawkey)),r)
    def test_exact_join_negative_nearest_energy(self):
        r=dict(N=5,sector="a",L=0,index=3,energy=2.,C2=4)
        d=dict(N=5,sector="a",L=0,raw_index=4,raw_energy=2.,C2=4)
        with self.assertRaises(KeyError): exact_raw_join(d,unique([r],rawkey))
    def test_exact_join_negative_energy(self):
        r=dict(N=5,sector="a",L=0,index=3,energy=2.,C2=4)
        with self.assertRaises(ValueError): exact_raw_join(dict(r,raw_index=3,raw_energy=2.+2e-8),unique([r],rawkey))
    def test_exact_join_negative_C2(self):
        r=dict(N=5,sector="a",L=0,index=3,energy=2.,C2=4)
        with self.assertRaises(ValueError): exact_raw_join(dict(r,raw_index=3,raw_energy=2.,C2=4+2e-5),unique([r],rawkey))
    def test_duplicates_rejected(self):
        with self.assertRaises(ValueError): unique([dict(x=1),dict(x=1)],lambda r:r["x"])
    def test_paper_existence_not_transfer_positive(self):
        paper=paper_inventory([dict(N10_track_id="amb",paper_id="original91",transfer_authorized=False,paper_PD="P")])
        self.assertEqual(paper_category(dict(track_id="amb",paper_id="",is_calibration_anchor=False),paper),"paper_entry_exists_identity_unresolved")
    def test_paper_existence_negative_absent(self):
        self.assertEqual(paper_category(dict(track_id="absent",is_calibration_anchor=False),{}),"outside_paper_track_inventory")
    def test_k2_analytic_positive(self):
        e=dict(li=0,lf=1,source_E=[2,3],source_C2=[4,4],target_E=[0,2.5],target_C2=[4,4],
               overlaps=[[[1,2],[3,4]],[[2,-1],[0,2]]],energy_atol=1e-8,target_full=True,target_frontier=math.inf)
        K2,_=reconstruct_k2([e],[2,-1],[1,2],[2,3],[4,4],0)
        np.testing.assert_allclose(K2,[[0,0],[0,183]],atol=1e-12)
    def test_k2_selection_negative(self):
        e=dict(li=0,lf=1,source_E=[2],source_C2=[4],target_E=[0],target_C2=[20],overlaps=[[[9.]]],
               energy_atol=1e-8,target_full=True,target_frontier=math.inf)
        self.assertEqual(float(reconstruct_k2([e],[1],[1],[2],[4],0)[0][0,0]),0.)
    def test_k2_dimensions_negative(self):
        e=dict(li=0,lf=1,source_E=[2],source_C2=[4],target_E=[0],target_C2=[4],overlaps=[[[1,2]]],
               energy_atol=1e-8,target_full=True,target_frontier=math.inf)
        with self.assertRaises(ValueError): reconstruct_k2([e],[1],[1],[2],[4],0)
    def test_incomplete_target_negative(self):
        np.testing.assert_equal(source_guard([2,3],[0,2.5],False,2.5),[True,False])
    def test_mixture_positive(self):
        q=np.array([[1,1],[1,-1]])/np.sqrt(2)
        x=mode_metrics(q,np.diag([0,2]),[2,4])
        np.testing.assert_allclose(x["energy"],[3,3]); np.testing.assert_allclose(x["sigmaE"],[1,1]); self.assertLess(x["orthogonality"],1e-14)
    def test_relative_arithmetic_negative(self): self.assertGreater(arithmetic_error([1],[1.00001]),ARITH_RTOL)
    def test_kinematic_zero_is_not_cft_proof(self):
        e=dict(li=0,lf=1,source_E=[2],source_C2=[4],target_E=[3],target_C2=[4],overlaps=[[[9.]]],
               energy_atol=1e-8,target_full=True,target_frontier=math.inf)
        self.assertEqual(float(reconstruct_k2([e],[1],[1],[2],[4],0)[0][0,0]),0.)

def run_tests():
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(GeneralToolsTests)
    import io
    buf=io.StringIO(); result=unittest.TextTestRunner(stream=buf,verbosity=2).run(suite)
    (HERE/"tool_tests.txt").write_text(buf.getvalue(),encoding="utf-8")
    writejson(HERE/"tool_test_receipt.json",dict(tests=result.testsRun,failures=len(result.failures),errors=len(result.errors),success=result.wasSuccessful(),
             test_scope="synthetic positive and negative fixtures only; before formal inputs",tool_sha256=sha(__file__)))
    print(buf.getvalue())
    if not result.wasSuccessful(): raise SystemExit(1)

def audit():
    test=json.loads((HERE/"tool_test_receipt.json").read_text(encoding="utf-8"))
    if not test["success"] or test["tool_sha256"] != sha(__file__): raise RuntimeError("test current tools before formal processing")
    paths=[SPECTRUM/"raw_state_catalog.csv",SPECTRUM/"paper_identity_audit.csv",SPECTRUM/"catalog.csv"]
    raw=unique(readcsv(paths[0]),rawkey); paper=paper_inventory(readcsv(paths[1])); catalog=unique(readcsv(paths[2]),lambda r:r["track_id"])
    modes=[]; diagnostics=[]; cal={}
    for n in range(5,11):
        cpath=RELEASE/"inputs"/"physics"/f"N{n}"/"ope3.toml"; paths.append(cpath)
        c=tomllib.loads(cpath.read_text(encoding="utf-8-sig")); cal[n]={"alpha":c["alpha"],"E0":c["E0"]}
        for name, dest in (("projected_modes.csv",modes),("raw_kk_diagnostics.csv",diagnostics)):
            p=KKROOT/f"N{n}"/name; dest.extend(readcsv(p)); paths.append(p)
        mpath=KKROOT/f"N{n}"/"export_manifest.toml"; paths.append(mpath)
        manifest=tomllib.loads(mpath.read_text(encoding="utf-8-sig"))
        if sha(KKROOT/f"N{n}"/"projected_modes.csv")!=manifest["modes_sha256"] or sha(KKROOT/f"N{n}"/"raw_kk_diagnostics.csv")!=manifest["raw_sha256"]: raise ValueError("export sha mismatch")
    ml=unique(modes,modekey); unique(diagnostics,lambda r:rawkey(r)+(float(r["threshold"]),))
    allrows=[]; anomalies=[]; maxima=defaultdict(float)
    for d in diagnostics:
        s=exact_raw_join(d,raw); n=int(d["N"]); alpha,E0=cal[n]["alpha"],cal[n]["E0"]
        de=abs(float(d["raw_energy"])-float(s["energy"])); dc=abs(float(d["C2"])-float(s["C2"]))
        maxima["raw_energy_absolute"]=max(maxima["raw_energy_absolute"],de); maxima["C2_absolute"]=max(maxima["C2_absolute"],dc)
        require_close(alpha*(float(s["energy"])-E0),s["Delta"],ENERGY_ATOL)
        mode=ml.get(modekey(d,"best_mode")) if integer(d["best_mode"]) else None
        if mode:
            for a,b in (("best_mode_energy","energy"),("best_mode_sigmaE","sigmaE"),("best_mode_K2","K2")):
                er=arithmetic_error(float(d[a]),float(mode[b])); maxima[a+"_relative"]=max(maxima[a+"_relative"],er)
                if er>ARITH_RTOL: anomalies.append(dict(key=str(rawkey(d)),threshold=d["threshold"],kind=a+"_mode_arithmetic",error=er))
            if mode["source_sha"]!=d["source_sha"] or mode["projection_sha"]!=d["projection_sha"]: raise ValueError("mode hash binding")
            if num(d["best_mode_weight"])>=.9:
                er=arithmetic_error(num(d["best_mode_weight"]),num(mode["dominant_weight"])); maxima["dominant_weight_relative"]=max(maxima["dominant_weight_relative"],er)
                if er>ARITH_RTOL: anomalies.append(dict(key=str(rawkey(d)),threshold=d["threshold"],kind="dominant_weight_arithmetic",error=er))
        st=support(d,s,mode); cand=st.startswith("guarded_") or st=="strong_lowK_support_with_energy_mixing"
        p=paper.get(s["track_id"]); cat=paper_category(s,paper)
        oldcat=("vacuum_or_calibration_anchor" if yes(s["is_calibration_anchor"]) else "published_P_supported" if s["paper_PD"]=="P" else "published_D_KK_conflict_diagnostic" if s["paper_PD"]=="D" else "paper_blank_primary_candidate" if s["paper_id"] else "outside_paper_primary_candidate")
        rec={"N":n,"track_id":s["track_id"],"operator_key":s["operator_key"],"sector":s["sector"],"L":integer(s["L"]),"P":integer(s["P"]),"C2":integer(s["C2"]),"raw_index":integer(d["raw_index"]),"raw_Delta":float(s["Delta"]),"threshold":float(d["threshold"]),"guarded":yes(d["guarded"]),"missing_L":d["missing_L"],"support_status":st,"finite_N_candidate":cand,"inside_release_window":float(s["Delta"])<=6.6+1e-12 and int(s["L"])<=4,"old_category":oldcat,"corrected_category":cat,"generic_paper_exists":p is not None,"original_paper_id":p["paper_id"] if p else "","original_paper_rep_printed":p["paper_rep_printed"] if p else "","original_paper_PD":p["paper_PD"] if p else "","paper_transfer_authorized":yes(p["transfer_authorized"]) if p else False,"released_paper_id":s["paper_id"],"released_paper_PD":s["paper_PD"],"irrep_unambiguous":catalog[s["track_id"]]["irrep_unambiguous"],"raw_K2":d["raw_K2"],"lowK_weight":d["lowK_weight"],"mode_weight":d["best_mode_weight"],"mode_K2":d["best_mode_K2"],"projected_Delta":alpha*(num(d["best_mode_energy"])-E0) if mode else "","sigma_Delta":alpha*num(d["best_mode_sigmaE"]) if mode else "","sigmaE":d["best_mode_sigmaE"],"best_mode":integer(d["best_mode"]),"source_status":d["status"],"source_sha":d["source_sha"],"projection_sha":d["projection_sha"],"identity_scope":"same_C2_L_P_rank_track_hypothesis;paper_existence_does_not_authorize_label_transfer"}
        allrows.append(rec)
    writecsv(HERE/"raw_exact_audit.csv",allrows); writecsv(HERE/"arithmetic_anomalies.csv",anomalies)
    groups=defaultdict(list)
    for r in allrows: groups[(r["N"],r["track_id"],r["threshold"])].append(r)
    def priority(r): return (r["finite_N_candidate"],r["support_status"].startswith("guarded_"),r["guarded"],not bool(r["missing_L"]),num(r["mode_weight"]) if math.isfinite(num(r["mode_weight"])) else -1,-num(r["sigmaE"]) if math.isfinite(num(r["sigmaE"])) else -math.inf,num(r["lowK_weight"]) if math.isfinite(num(r["lowK_weight"])) else -1)
    selected=[max(rs,key=priority) for _,rs in sorted(groups.items())]
    writecsv(HERE/"physical_level_threshold_inventory.csv",selected)
    candidates=[r for r in selected if r["threshold"]==.25 and r["finite_N_candidate"] and r["inside_release_window"]]
    writecsv(HERE/"corrected_generic_candidate_inventory.csv",candidates)
    changed=[r for r in selected if r["old_category"]!=r["corrected_category"] and not (r["old_category"]=="outside_paper_primary_candidate" and r["corrected_category"]=="outside_paper_track_inventory")]
    writecsv(HERE/"paper_existence_label_corrections.csv",changed)
    counts=[]
    for n in range(5,11):
        for t in THRESHOLDS:
            rs=[r for r in selected if r["N"]==n and r["threshold"]==t and r["finite_N_candidate"] and r["inside_release_window"]]
            c=Counter(r["corrected_category"] for r in rs); old=Counter(r["old_category"] for r in rs)
            counts.append(dict(N=n,threshold=t,total_candidates=len(rs),legacy_sigmaE_le_0p05=sum(num(r["sigmaE"])<=.05 for r in rs),**dict(c),old_outside_paper=old["outside_paper_primary_candidate"],old_paper_blank=old["paper_blank_primary_candidate"]))
    writecsv(HERE/"corrected_counts_per_N_threshold.csv",counts)
    tracks=[]
    for tid in sorted({r["track_id"] for r in selected}):
        rs=[r for r in selected if r["track_id"]==tid]; ds=[r for r in rs if r["threshold"]==.25]
        supported=[r["N"] for r in ds if r["finite_N_candidate"] and r["inside_release_window"]]
        robust=[n for n in range(5,11) if all(any(r["N"]==n and r["threshold"]==t and r["finite_N_candidate"] and r["inside_release_window"] for r in rs) for t in THRESHOLDS)]
        z=ds[-1]; tracks.append(dict(track_id=tid,operator_key=z["operator_key"],corrected_category=z["corrected_category"],generic_paper_exists=z["generic_paper_exists"],original_paper_id=z["original_paper_id"],original_paper_rep_printed=z["original_paper_rep_printed"],original_paper_PD=z["original_paper_PD"],paper_transfer_authorized=z["paper_transfer_authorized"],released_paper_id=z["released_paper_id"],released_paper_PD=z["released_paper_PD"],irrep_unambiguous=z["irrep_unambiguous"],default_support_Ns=";".join(map(str,supported)),all_threshold_support_Ns=";".join(map(str,robust)),default_all_N5_10=len(supported)==6,all_thresholds_all_N5_10=len(robust)==6))
    writecsv(HERE/"corrected_cross_N_tracks.csv",tracks)
    common=[r for r in tracks if r["default_all_N5_10"]]; robust=[r for r in tracks if r["all_thresholds_all_N5_10"]]
    writejson(HERE/"inventory_summary.json",dict(raw_diagnostics=len(diagnostics),raw_exact_joins=len(allrows),projected_modes=len(modes),arithmetic_anomalies=len(anomalies),maxima=dict(maxima),tolerances=dict(raw_energy_absolute=ENERGY_ATOL,C2_absolute=C2_ATOL,arithmetic_relative=ARITH_RTOL,arithmetic_denominator="max(1,norm(a),norm(b))"),counts=counts,common_default_categories=dict(Counter(r["corrected_category"] for r in common)),common_four_threshold_categories=dict(Counter(r["corrected_category"] for r in robust)),paper_existence_correction_rows=len(changed),paper_existence_correction_tracks=sorted({r["track_id"] for r in changed}),source_mutation=False,new_eigensolve=False))
    writecsv(HERE/"source_manifest.csv",[dict(path=str(p),sha256=sha(p)) for p in paths])
    print(json.dumps(dict(raw_exact_joins=len(allrows),arithmetic_anomalies=len(anomalies),counts=[r for r in counts if r["threshold"]==.25],common_default_categories=dict(Counter(r["corrected_category"] for r in common)),common_four_threshold_categories=dict(Counter(r["corrected_category"] for r in robust))),ensure_ascii=False,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(); p.add_argument("command",choices=["test","audit"]); args=p.parse_args()
    run_tests() if args.command=="test" else audit()
