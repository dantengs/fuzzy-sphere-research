"""Synthetic positive/negative gates before corrected-release processing.
Run with the explicit bundled Python 3.12 runtime; no production inputs read.
"""
from __future__ import annotations
import csv, io, math, sys, tempfile, unittest
from contextlib import contextmanager, redirect_stdout
from pathlib import Path
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import numpy as np
import pandas as pd
import spectrum
import kk_classification as kk
from kk_candidate_fits import build_candidate_fits
from family_diagnostics import build_family_diagnostics, expected_descendant_parity

def save(path,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fields);w.writeheader();w.writerows(rows)

def paper91():
    return dict(paper_id='fixture91',rep='91',paper_rep_printed='91',paper_PD='P',
                paper_L='0',paper_parity='-',paper_sector_energy_rank='1',paper_Delta='5.406')

def good_lowK(**updates):
    r=dict(raw_quality_pass=True,guarded=True,missing_L='',mode_exists=True,
           lowK_weight=.99,best_mode_weight=.99,best_mode_sigmaE=.1,
           best_mode_K2=.001,mode_raw_dominance_confirmed=True,threshold=.25)
    r.update(updates);return r

def raw_states(n):
    ans=[]
    for i,c2,delta in ((1,20,5.406),(2,0,5.2+1/n)):
        ans.append(dict(N=n,g=.9,raw_state_id=f'N{n}:s0_s0:L0:raw_i{i}:X+1',
            raw_source=f'N{n}:fixture:{i}',sector='s0_s0',sA=0,sB=0,L=0,P=-1,X=1,
            raw_index=i,index=i,energy=2*delta,Delta=delta,H_res=0.,C2_res=0.,parity_res=0.,
            C2=c2,raw_quality_pass=True))
    return ans

@contextmanager
def synthetic_spectrum():
    with tempfile.TemporaryDirectory(prefix='synthetic_spectrum_',dir=ROOT/'tests') as td:
        base=Path(td);inputs=base/'inputs';paper=base/'paper';out=base/'spectrum'
        for n in range(5,11):
            folder=inputs/f'N{n}';folder.mkdir(parents=True)
            for name in ('spectrum.tsv','parity.csv','parity_kk.csv','kk_channel_coverage.csv','kk_projected_states.csv','coverage_run.toml'):
                (folder/name).write_text('synthetic fixture; never a production input\n',encoding='utf-8')
        save(paper/'table_vi_paper_inventory.csv',[paper91()])
        def load(_folder,n,*_args):
            return raw_states(n),[],dict(N=n,alpha_current=.5,vacuum_energy=0.)
        with patch.object(spectrum,'_load_size',side_effect=load),patch.object(spectrum,'_kk_links',return_value=[]):
            spectrum.build_spectrum(inputs,paper,out)
        yield base,out

def synthetic_KK(base,spec):
    kr=base/'kk_inputs';physical=base/'physical';out=base/'kk_output'
    for n in range(5,11):
        folder=physical/f'N{n}';folder.mkdir(parents=True)
        (folder/'ope3.toml').write_text('alpha = 0.5\nE0 = 0.0\n',encoding='utf-8')
        modes=[];raw=[]
        for s in raw_states(n):
            for t in (.05,.1,.25,.5):
                common=dict(N=n,sector='s0_s0',L=0,C2=s['C2'],threshold=t,projection_sha='fixture_projection',source_sha='fixture_source')
                modes.append(dict(common,mode=1,energy=s['energy'],sigmaE=.1,K2=.001,
                                  dominant_raw_index=s['index'],dominant_weight=1.,status='partial_source_coverage',missing_L=''))
                raw.append(dict(common,raw_index=s['index'],raw_energy=s['energy'],guarded=True,
                                status='partial_source_coverage',missing_L='',raw_K2=.001,lowK_weight=1.,
                                best_mode=1,best_mode_weight=1.,best_mode_energy=s['energy'],best_mode_sigmaE=.1,best_mode_K2=.001))
        save(kr/f'N{n}'/'projected_modes.csv',modes);save(kr/f'N{n}'/'raw_kk_diagnostics.csv',raw)
    with redirect_stdout(io.StringIO()):
        kk.build_candidates(kr,spec,out,dict(calibration_root=physical))
    return out

class ScientificCorrectionFixtures(unittest.TestCase):
    def test_original_paper_ambiguous_irrep_exists_without_transfer(self):
        with tempfile.TemporaryDirectory(prefix='paper_fixture_',dir=ROOT/'tests') as td:
            p=Path(td);save(p/'table_vi_paper_inventory.csv',[paper91()])
            level=dict(N=10,C2=20,L=0,P=-1,rank=1,Delta=5.4062638,irrep_unambiguous=False,
                       unresolved_same_block_degeneracy=False,track_id='amb',level_id='N10|amb')
            inventory,by,_=spectrum._paper_matches(p,[level],.000500001)
            e=spectrum.paper_evidence_fields(by['amb'])
            self.assertTrue(e['generic_paper_exists']);self.assertEqual(e['original_paper_id'],'fixture91')
            self.assertEqual(e['original_paper_rep_printed'],'91');self.assertEqual(e['original_paper_PD'],'P')
            self.assertFalse(e['paper_transfer_authorized']);self.assertEqual(e['paper_id'],'');self.assertEqual(e['PD_label'],'unknown')
            self.assertEqual(kk.category(e),'paper_entry_exists_identity_unresolved')
            self.assertEqual(inventory[0]['paper_PD'],'P')
    def test_printed_energy_mismatch_blocks_transfer_preserves_existence(self):
        p=dict(paper91(),transfer_authorized=False,N10_rounding_agrees=False)
        e=spectrum.paper_evidence_fields(p);self.assertTrue(e['generic_paper_exists']);self.assertEqual(e['PD_label'],'unknown')
    def test_blank_published_PD_remains_unknown(self):
        e=spectrum.paper_evidence_fields(dict(paper91(),paper_PD='',transfer_authorized=True))
        self.assertEqual(e['PD_label'],'unknown');self.assertEqual(kk.category(e),'paper_blank_primary_candidate')
    def test_original_absence_is_separate(self):
        e=spectrum.paper_evidence_fields();self.assertFalse(e['generic_paper_exists'])
        self.assertEqual(kk.category(e),'outside_paper_primary_candidate');self.assertEqual(e['PD_label'],'unknown')
    def test_missing_generic_inventory_is_unverified_not_outside(self):
        self.assertEqual(kk.category(dict(paper_id='',paper_PD='')),'original_paper_existence_unverified')
    def test_false_CFT_certification_input_cannot_override(self):
        e=spectrum.explicit_PD_fields(dict(paper91(),generic_paper_exists=True,paper_transfer_authorized=True,
                                        CFT_primary_certified=True,CFT_descendant_certified=True))
        self.assertEqual(e['PD_label'],'P');self.assertFalse(e['CFT_primary_certified']);self.assertFalse(e['CFT_descendant_certified'])
    def test_dataframe_row_preserves_original_fields(self):
        e=spectrum.explicit_PD_fields(pd.Series(dict(paper91(),generic_paper_exists=True,paper_transfer_authorized=False)))
        self.assertEqual(e['original_paper_PD'],'P');self.assertFalse(e['paper_transfer_authorized'])
    def test_Sminus_uses_raw_parity_not_mode(self):
        self.assertEqual(spectrum.parity_aware_name(0,0,-1,1),'S_minus_raw_rank1')
        self.assertEqual(spectrum.parity_aware_name(0,0,1,3),'S_even_raw_rank3')
        self.assertNotIn('prime',spectrum.parity_aware_name(0,0,1,3).lower())
        self.assertNotEqual(spectrum.parity_aware_name(0,0,-1,1),spectrum.parity_aware_name(0,0,1,3))
    def test_high_K_does_not_assign_D(self):
        self.assertEqual(kk.classify(good_lowK(best_mode_K2=.7)),'projected_K2_above_threshold')
        e=spectrum.paper_evidence_fields();self.assertEqual(e['PD_label'],'unknown');self.assertFalse(e['CFT_descendant_certified'])
    def test_incomplete_targets_do_not_pass_candidate_gate(self):
        self.assertEqual(kk.classify(good_lowK(guarded=False)),'raw_source_not_guarded')
        self.assertEqual(kk.classify(good_lowK(missing_L='1')),'missing_lowering_L')
    def test_mixed_sigma_units_separate(self):
        self.assertEqual(kk.classify(good_lowK()),'strong_lowK_support_with_energy_mixing')
        e=kk.projected_energy_fields(.6,10.,18.,.1,4.7)
        self.assertAlmostEqual(e['projected_Delta'],4.8);self.assertAlmostEqual(e['sigma_Delta'],.06)
        self.assertFalse(e['sigma_Delta_included_in_err_main']);self.assertNotIn('err_main',e)
    def test_negative_sigma_rejected(self):
        with self.assertRaises(ValueError):kk.projected_energy_fields(.6,10,18,-.1,4.7)
    def test_invalid_calibration_rejected(self):
        with self.assertRaises(ValueError):kk.projected_energy_fields(0,10,18,.1,4.7)
    def test_parameterized_weight_gate_keeps_frozen_default(self):
        self.assertEqual(kk.kk_parameters()['weight_gate'],.9)
        self.assertEqual(kk.classify(good_lowK(lowK_weight=.85,best_mode_weight=.85),dict(kk_weight_gate=.8)),'strong_lowK_support_with_energy_mixing')
        with self.assertRaises(ValueError):kk.kk_parameters(dict(kk_weight_gate=1.1))
    def test_frozen_join_tolerances(self):
        kk.validate_close(2.,2.+5e-9,'energy',1e-8,0.)
        with self.assertRaises(ValueError):kk.validate_close(2.,2.+2e-8,'energy',1e-8,0.)
        kk.validate_close(20.,20.+5e-6,'C2',1e-5,0.)
        with self.assertRaises(ValueError):kk.validate_close(20.,20.+2e-5,'C2',1e-5,0.)
    def test_same_main_model_comparison_excludes_N5_outlier(self):
        v={n:2+1/n+3/n**2 for n in range(5,11)};v[5]+=10.
        f=spectrum.extrapolate_delta(v,dict(sizes=list(range(5,11)),main_sizes=list(range(6,11))))
        self.assertEqual(f['fit_Ns'],f['same_main_quadratic_Ns']);self.assertEqual(f['fit_Ns'],f['same_main_sqrt_Ns'])
        self.assertAlmostEqual(f['same_main_quadratic_intercept'],2.,places=10)
        self.assertNotAlmostEqual(f['all_sizes_quadratic_intercept'],2.,places=3)
        self.assertEqual(f['error_unit'],'Delta');self.assertEqual(f['route_diff'],'');self.assertEqual(f['route_diff_status'],'not_applicable')
    def test_missing_fit_errors_stay_unavailable(self):
        f=spectrum.extrapolate_delta({6:1.,7:1.,8:1.},dict(sizes=list(range(5,11)),main_sizes=list(range(6,11))))
        self.assertTrue(math.isnan(f['SE']));self.assertTrue(math.isnan(f['err_main']))
    def test_project_parity_convention_preserved(self):
        self.assertEqual(expected_descendant_parity(-1,1),-1)
        self.assertEqual(expected_descendant_parity(1,2),1)
        with self.assertRaises(ValueError):expected_descendant_parity(0,1)
        with self.assertRaises(ValueError):expected_descendant_parity(1,.5)
    def test_synthetic_spectrum_KK_candidate_fits_end_to_end(self):
        with synthetic_spectrum() as (base,spec):
            cat=pd.read_csv(spec/'catalog.csv').fillna('')
            amb=cat[cat.C2==20].iloc[0]
            self.assertTrue(amb.generic_paper_exists);self.assertFalse(amb.identity_supported);self.assertFalse(amb.paper_transfer_authorized)
            self.assertEqual(amb.original_paper_PD,'P');self.assertEqual(amb.PD_label,'unknown')
            self.assertEqual(cat[cat.C2==0].iloc[0].parity_aware_name,'S_minus_raw_rank1')
            self.assertTrue((cat.same_main_quadratic_Ns==cat.main_sizes).all())
            kr=synthetic_KK(base,spec)
            cross=pd.read_csv(kr/'cross_N_support.csv').fillna('')
            self.assertEqual(cross[cross.C2==20].iloc[0].candidate_category,'paper_entry_exists_identity_unresolved')
            self.assertTrue((cross.PD_label=='unknown').all());self.assertFalse(cross.CFT_primary_certified.any())
            fitout=base/'candidate_fits';build_candidate_fits(kr,spec,fitout,dict(sizes=list(range(5,11)),main_sizes=list(range(6,11))))
            fits=pd.read_csv(fitout/'projected_candidate_fits.csv').fillna('')
            self.assertEqual(len(fits),2);self.assertTrue((fits.fit_quantity=='projected_KK_mode_Delta').all())
            self.assertTrue((fits.error_unit=='Delta').all());self.assertTrue((fits.same_main_quadratic_Ns==fits.fit_Ns).all())
            np.testing.assert_allclose(fits.max_sigma_Delta,.05)
            self.assertFalse(fits.CFT_primary_certified.any());self.assertFalse(fits.raw_spectrum_fit_replaced.any())
    def test_synthetic_family_uses_exported_P_and_never_certifies(self):
        with tempfile.TemporaryDirectory(prefix='family_fixture_',dir=ROOT/'tests') as td:
            p=Path(td);spec=p/'spectrum';out=p/'family'
            rows=[dict(track_id='phi',core_name='phi',C2=2,L=0,P=-1,rank=1,paper_PD='P',paper_id='parent',numerically_stable=True),
                  dict(track_id='sameP',core_name='',C2=2,L=1,P=-1,rank=1,paper_PD='D',paper_id='child',numerically_stable=True),
                  dict(track_id='oppositeP',core_name='',C2=2,L=1,P=1,rank=1,paper_PD='D',paper_id='wrongbranch',numerically_stable=True)]
            save(spec/'catalog.csv',rows)
            save(spec/'spectra_all.csv',[dict(N=n,track_id=tid,Delta=.6+shift+1/n) for n in range(5,11) for tid,shift in [('phi',0),('sameP',1.05),('oppositeP',1.)]])
            build_family_diagnostics(spec,out,dict(sizes=list(range(5,11)),main_sizes=list(range(6,11)),spectrum_delta_max=6.6))
            f=pd.read_csv(out/'conditional_family_spacing.csv').iloc[0]
            self.assertEqual(f.child_track_id,'sameP');self.assertAlmostEqual(f.residual_infinity,.05)
            self.assertFalse(f.conformal_family_identity_certified);self.assertEqual(f.error_unit,'Delta')

if __name__=='__main__': unittest.main(verbosity=2)
