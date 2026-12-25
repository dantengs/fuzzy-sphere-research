"""Small deterministic synthetic validation; no ED input or cluster access."""
import unittest
import numpy as np
from cluster import fss_g_cal_analysis as f
from cluster.run_cpp_fss_calibration import build_suite,compare_ed,compare_finite_theta_ed


def synthetic_results(seed=17,chains=40):
    rng=np.random.default_rng(seed);out=[]
    for n in (12,16,20,24,32,48):
        for g in np.linspace(.8,1.2,9):
            x=(g-1)*n**(.65/2)
            s0=n**(-.62)*np.exp(-.5*(g-1)*n**.35)
            r=.55+.2*x+.02*x*x
            shared=rng.normal(0,.002,chains);shape=rng.normal(0,.0007,chains)
            s=np.zeros((chains,5));s[:,0]=s0*(1+shared)
            s[:,1]=s[:,0]*(1-r+shape)
            s[:,2]=s0*.03;s[:,3]=s0*.01;s[:,4]=s0*.003
            # l0 current is excluded by definition.
            j=s.copy();j[:,0]=0
            out.append({"n":n,"g":float(g),"fss_chain_means":{
                "weights":rng.uniform(.5,1.5,chains).tolist(),"s_para":s.tolist(),"s_perp":s.tolist(),"s_curr":j.tolist(),
                "m2":s[:,0].tolist(),"m5_pow4":((2+.2*x)*s[:,0]**2).tolist()}})
    return out


def uncertainty_calibration(seeds=(11,17,29,41,59,83),bootstrap=32):
    zscores={"gc":[],"invnu":[],"DeltaPhi":[]};cases=[]
    for seed in seeds:
        report=f.analyze_calibration(synthetic_results(seed),bootstrap=bootstrap,seed=seed+1000,windows=[])
        case={"seed":seed,"parameters":{}}
        for key,target,method in (("gc",1.,"R_perp"),("invnu",.65,"R_perp"),("DeltaPhi",.62,"rg_zero_drift")):
            m=report["methods"][method];error=m["bootstrap"][key]["se"]
            z=(m[key]-target)/error if error is not None and error>0 else None
            zscores[key].append(z)
            case["parameters"][key]={"method":method,"truth":target,"estimate":m[key],"bootstrap_se":error,"z":z}
        cases.append(case)
    return {"independent_dataset_seeds":list(seeds),"bootstrap_per_dataset":bootstrap,"cases":cases,
            "diagnostics":{key:{"z_scores":values,"mean_z":float(np.mean(values)),"rms_z":float(np.sqrt(np.mean(np.square(values)))),
                                "within_2_5_sigma":sum(abs(z)<2.5 for z in values),"datasets":len(values)} for key,values in zscores.items()},
            "interpretation":"finite fixed-seed calibration check of correctly specified Rperp and RG; six datasets cannot establish nominal asymptotic coverage"}


class Tests(unittest.TestCase):
    def test_weighted_joint_draw(self):
        d=f.chain_data(synthetic_results(chains=4)[0]);ix=np.array([0,0,1,3]);m=f.weighted_means(d,ix)
        expected=np.average(d["s_perp"][ix],axis=0,weights=d["weights"][ix])
        np.testing.assert_allclose(m["s_perp"],expected)
        np.testing.assert_allclose(m["s_para"],m["s_perp"])

    def test_exact_numerator_resampling(self):
        from so5_sphere_qmc.angular import summarize_fss
        source=synthetic_results(chains=4)[0]["fss_chain_means"]
        packed=np.column_stack([source["s_para"],source["s_perp"],source["s_curr"],source["m5_pow4"]])
        summary=summarize_fss(packed,lmax=4,already_chain_means=True,chain_weights=source["weights"])
        d=f.chain_data(summary);ix=np.array([1,1,2,3])
        exact=f.weighted_means(d,ix)
        expected=np.average(packed[ix],weights=np.array(source["weights"])[ix],axis=0)
        np.testing.assert_allclose(exact["s_perp"],expected[5:10],rtol=1e-14)
        self.assertAlmostEqual(exact["m5_pow4"],expected[-1])
        # Presentation weights may overflow while their exact binary pairs remain usable.
        summary["fss_chain_means"]["weights"]=[float("inf")]*4
        d2=f.chain_data(summary)
        np.testing.assert_equal(f.weighted_means(d2,ix)["s_perp"],exact["s_perp"])

    def test_authoritative_three_scale_cancellation(self):
        width=2;terms=np.zeros((3,3*width+1),dtype=object)
        huge=2**400;mid=2**200
        terms[:,0]=[huge+mid+1,-huge,-mid]
        terms[:,2]=terms[:,0]
        chain={"s_para":[[0.,0.]]*3,"s_perp":[[0.,0.]]*3,"s_curr":[[0.,0.]]*3,
               "m2":[0.]*3,"m5_pow4":[0.]*3,"weights":[3.]*3,
               "exact_dyadic":{"weight_terms":["3"]*3,"weight_exponent":0,
                                "wy_terms":[[str(v) for v in row] for row in terms],"wy_exponent":0}}
        means=f.weighted_means(f.chain_data({"fss_chain_means":chain}))
        self.assertEqual(means["m2"],1/9)
        self.assertEqual(means["s_perp"][0],1/9)

    def test_gate_and_degenerate(self):
        self.assertTrue(f.projection_gate(.009))
        self.assertFalse(f.projection_gate(.01))
        self.assertFalse(f.projection_gate(.001,.0001,max_snr=3))
        self.assertEqual(f.collapse_fit([],"R_perp")["status"],"insufficient_data")
        self.assertNotEqual(f.rg_drift([])["status"],"ok")

    def test_invalid_gaps_never_create_crossings(self):
        points=[dict(n=n,g=g,DeltaJ=d,CJ=c) for n in (12,16)
                for g,d,c in ((.8,1.8,-1.),(.9,1.9,0.),(1.,2.,1.),(1.1,2.1,0.),(1.2,2.2,-1.))]
        current=f.current_diagnostic(points)
        self.assertNotEqual(current["status"],"ok")
        self.assertTrue(all(not row["roots"] for row in current["sizes"]))
        rg=[{"n":n,"g":g,"S0":n**(-.62)*np.exp(-.5*(g-1)*n**.35) if g!=1. else np.nan}
            for n in (12,16,20,24,32,48) for g in (.8,1.,1.2)]
        self.assertNotEqual(f.rg_drift(rg)["status"],"ok")
        points=[{"n":n,"g":g,"R_perp":.5+(g-1)*n*.01 if g!=1. else np.nan}
                for n in (12,16) for g in (.8,.85,.9,1.,1.1,1.15,1.2)]
        cross=f.crossing_analysis(points,"R_perp")
        self.assertNotEqual(cross["status"],"ok")
        self.assertEqual(cross["grid_segments"]["12"]["invalid_g"],[1.])

    def test_observables(self):
        m={"s_para":np.array([2.,.4]),"s_perp":np.array([2.,.4]),"s_curr":np.array([0.,1.]),"m2":2.,"m5_pow4":12.}
        o=f.observables(m,5)
        self.assertAlmostEqual(o["R_perp"],.8)
        self.assertAlmostEqual(o["R_tilde"],.7)
        self.assertAlmostEqual(o["Binder"],3.)
        self.assertAlmostEqual(o["lambda_pi2"],.4)

    def test_synthetic_bootstrap(self):
        # Full raw chain covariance -> repeated gc, inverse nu, Delta_phi.
        report=f.analyze_calibration(synthetic_results(),bootstrap=32,windows=[])
        s=report["summary"]
        # A correct Rperp/RG synthetic model does not certify the other
        # observables or family agreement. Preserve estimates, require evidence.
        self.assertEqual(report["methods"]["R_perp"]["status"],"ok")
        self.assertEqual(report["methods"]["rg_zero_drift"]["status"],"ok")
        self.assertEqual(s["status"],"incomplete_evidence",s)
        self.assertFalse(report["tuning_frozen"])
        self.assertIn("realspace",s["consensus"]["family_evidence"])
        self.assertAlmostEqual(s["gc"],1.,delta=.015)
        self.assertAlmostEqual(s["invnu"],.65,delta=.08)
        self.assertAlmostEqual(s["DeltaPhi"],.62,delta=.025)
        self.assertGreater(s["gc_stat"],0)
        self.assertGreaterEqual(report["methods"]["R_perp"]["bootstrap"]["gc"]["valid"],6)
        self.assertEqual(len(s["gc_bracket"]),3)
        self.assertAlmostEqual(s["gc_bracket"][1],s["gc"])
        self.assertGreaterEqual(s["dg"],2*s["gc_stat"])
        self.assertGreaterEqual(s["dg"],s["gc_variant_spread"])
        self.assertIn("crossings",report["methods"]["S0_rescaled"])
        self.assertNotIn("R_tilde",s["consensus"]["families"]["dimensionless"])
        self.assertIn("bootstrap",report["methods"]["R_tilde"])
        self.assertFalse(report["full_spectrum_all_points"])

    def test_collapse_size_cut_and_full_spectrum(self):
        rows=synthetic_results(chains=8)
        for row in rows:
            for field in ("s_para","s_perp","s_curr"):
                row["fss_chain_means"][field]=np.pad(row["fss_chain_means"][field],((0,0),(0,row["n"]-5))).tolist()
        window={"nmin":12,"gmin":.8,"gmax":1.2}
        report=f.analyze_calibration(rows,bootstrap=2,collapse_n_min=16,windows=[window])
        self.assertTrue(report["full_spectrum_all_points"])
        self.assertNotIn("truncation",report["methods"]["current"]["warning"])
        for key in ("R_perp","R_iso","R_tilde","lambda_pi2","lambda_2pi3","Binder","S0_rescaled"):
            self.assertTrue(all(int(n)>=16 for n in report["methods"][key]["crossings"]["grid_segments"]))
            self.assertIn("12",report["windows"][0]["methods"][key]["crossings"]["grid_segments"])
        baseline=f.rg_drift(report["points"])
        self.assertEqual(report["methods"]["rg_zero_drift"]["gc"],baseline["gc"])
        self.assertEqual(report["collapse_n_min"],16)

    def test_r_tilde_failures_do_not_change_consensus(self):
        from unittest.mock import patch
        original=f.collapse_fit
        def run(intermittent):
            calls=0
            def fit(points,key,**kwargs):
                nonlocal calls
                if key!="R_tilde":return original(points,key,**kwargs)
                calls+=1
                return ({"status":"failed_diagnostic"} if intermittent and calls%2==0 else
                        {"status":"ok","gc":.9,"invnu":.5})
            with patch.object(f,"collapse_fit",side_effect=fit):
                return f.analyze_calibration(synthetic_results(chains=8),bootstrap=4,windows=[])
        stable,intermittent=run(False),run(True)
        self.assertEqual(stable["summary"],intermittent["summary"])
        self.assertLess(intermittent["methods"]["R_tilde"]["bootstrap"]["gc"]["valid"],4)

    def test_repeated_dataset_uncertainty_calibration(self):
        # Coverage is checked on independent data sets, not on bootstrap draws
        # of a single favorable data set. Rtilde has a known finite-N correction
        # here, so statistical calibration uses the correctly specified Rperp
        # family and RG DeltaPhi; consensus reports the variant spread separately.
        calibration=uncertainty_calibration()
        for key,diagnostic in calibration["diagnostics"].items():
            values=diagnostic["z_scores"]
            self.assertGreaterEqual(sum(abs(z)<2.5 for z in values),4,(key,values))
            self.assertLess(abs(np.mean(values)),1.5,(key,values))

    def test_plans(self):
        pilot=build_suite();self.assertEqual(len(pilot),50)
        self.assertTrue(all(t["slices"]%2==0 and t["fss_lmax"]==t["n"]-1 for t in pilot))
        self.assertTrue(all(t["fss_lmax"]==min(12,t["n"]-1) for t in build_suite(fss_lmax=12)))
        for bad in (0,-1,True,1.5):
            with self.assertRaises(ValueError):build_suite(fss_lmax=bad)
        production=build_suite("production",include_n36=True,extra_g=[.99])
        self.assertEqual(len(production),77)
        byid={t["task_id"]:t for t in production}
        self.assertTrue(all(byid[t["task_id"]]["seed"]==t["seed"] for t in pilot))
        self.assertEqual(len(build_suite("ed_verify")),12)
        self.assertEqual(build_suite("fss_pilot"),pilot)
        self.assertGreater(build_suite(c_theta=3.)[0]["theta"],pilot[0]["theta"])
        with self.assertRaises(ValueError):compare_ed({},["never-read.json"])
        with self.assertRaises(ValueError):build_suite(extra_g=[4.1])
        dense=build_suite("smoke",extra_g=[.950000001,.950000002])
        self.assertEqual(len({t["task_id"] for t in dense}),len(dense))
        base=build_suite("smoke",extra_g=[.950000001])
        for task in base:
            self.assertEqual(task["task_id"],next(t["task_id"] for t in dense if (t["n"],t["g"])==(task["n"],task["g"])))

    def test_plan_forwards_options(self):
        import json
        import tempfile
        from pathlib import Path
        from cluster.run_cpp_fss_calibration import main
        with tempfile.TemporaryDirectory() as tmp:
            plan=Path(tmp)/"plan.json"
            self.assertEqual(main(["--suite","smoke","--out-dir",tmp,"--write-plan",str(plan),
                                   "--workers","4","--fss-lmax","2","--collapse-n-min","16"]),0)
            data=json.loads(plan.read_text())
        for cmd in data["production_commands"]+[data["merge_command"],data["analysis_command"]]:
            self.assertEqual(cmd.count("--workers"),1)
            self.assertEqual(cmd[cmd.index("--workers")+1],"4")
            self.assertEqual(cmd[cmd.index("--fss-lmax")+1],"2")
        self.assertEqual(data["analysis_command"][-2:],["--collapse-n-min","16"])
        self.assertTrue(all(r["task"]["fss_lmax"]==2 for r in data["sampled_table"]))

    def test_slurm_worker_default_is_not_duplicated(self):
        import json
        import os
        import shutil
        import subprocess
        import sys
        import tempfile
        from pathlib import Path
        bash=(Path(os.environ.get("ProgramFiles","C:/Program Files"))/"Git/bin/bash.exe"
              if os.name=="nt" else Path(shutil.which("bash") or "/nonexistent"))
        if not bash.is_file():self.skipTest("Bash unavailable for template argument verification")
        template=Path(__file__).with_name("epyc9755_fss_g_cal.sbatch").resolve()
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/"cluster").mkdir()
            (root/"cluster/run_cpp_fss_calibration.py").write_text("import json, sys; print(json.dumps(sys.argv[1:]))\n")
            env={**os.environ,"PQMC_WORKDIR":root.as_posix(),"PQMC_PYTHON":Path(sys.executable).as_posix(),"SLURM_CPUS_PER_TASK":"192"}
            for supplied,expected in (([],["--workers","192"]),(["--workers","4"],["--workers","4"]),(["--workers=7"],["--workers=7"])):
                output=subprocess.check_output([str(bash),template.as_posix(),*supplied],env=env,text=True)
                self.assertEqual(json.loads(output),expected)

    def test_explicit_ed_product_state_reference(self):
        # At zero projection, occupied flavors 0 and 3 give M5=2 exactly.
        # This checks the finite-Theta trial convention against a closed result.
        cfg={"n":3,"g":1.,"theta":0.,"fss_lmax":2,"dt":.05,"propagator":"strang4","task_id":"test"}
        row={"provenance":{"task":cfg},"m2":4.,"m2_se":.1,"fss":{"m5_pow4":16.,"m5_pow4_se":.2}}
        report=compare_finite_theta_ed([row])
        comp=report["rows"][0]["comparisons"]
        self.assertAlmostEqual(comp["m2"]["ed"],4.)
        self.assertAlmostEqual(comp["m5_pow4"]["ed"],16.)
        self.assertAlmostEqual(comp["m2"]["z"],0.)

    def test_input_validation(self):
        row=synthetic_results(chains=4)[0]
        self.assertEqual(f.result_config({"cfg":{"N":12,"g":.8}}),(12,.8))
        for bad in (float("nan"),0.,-1.):
            with self.assertRaises(ValueError):f.analyze_calibration([],max_anisotropy_snr=bad)
        with self.assertRaises(ValueError):f.analyze_calibration([],bootstrap=2.5)
        for bad in (True,0,1,1.5):
            with self.assertRaises(ValueError):f.analyze_calibration([],collapse_n_min=bad)
        row["fss_chain_means"]["m2"][0]+=1
        with self.assertRaises(ValueError):f.chain_data(row)

    def test_current_dimension_root_bootstrap(self):
        rows=synthetic_results(chains=12)
        theta=7*np.pi/9;x=np.cos(theta);tan=np.tan(theta/2)
        c=[];d=[]
        for ell in (1,2):
            basis=np.zeros(ell+1);basis[ell]=2*ell+1
            c.append(f.leg.legval(x,basis));d.append(-np.sin(theta)*f.leg.legval(x,f.leg.legder(basis)))
        rng=np.random.default_rng(321)
        for row in rows:
            target=2+(row["g"]-1)*row["n"]**.3+rng.normal(0,.003,12)
            coeff=(-target*c[0]-tan*d[0])/(tan*d[1]+target*c[1])
            spectra=np.zeros((12,5));spectra[:,1]=1;spectra[:,2]=coeff
            self.assertTrue(np.all(spectra>=0))
            row["fss_chain_means"]["s_curr"]=spectra.tolist()
        report=f.analyze_calibration(rows,bootstrap=8,windows=[])
        current=report["methods"]["current"]
        self.assertEqual(current["status"],"ok")
        self.assertAlmostEqual(current["gc"],1.,delta=.005)
        for row in current["sizes"]:
            self.assertGreater(row["bootstrap"]["gc_se"],0)
        self.assertTrue(all(p["CJ"]<0 for p in report["points"]))


if __name__=="__main__":
    import sys
    if len(sys.argv)==3 and sys.argv[1]=="--write-report":
        from cluster.run_cpp_high_rank_spectrum import atomic_json
        report=f.analyze_calibration(synthetic_results(17),bootstrap=200,seed=20261205)
        report["synthetic_validation"]={"truth":{"gc":1.,"invnu":.65,"DeltaPhi":.62},"data_seed":17,
                                         "calibration":uncertainty_calibration()}
        atomic_json(sys.argv[2],report)
        print(sys.argv[2])
    else:unittest.main()
