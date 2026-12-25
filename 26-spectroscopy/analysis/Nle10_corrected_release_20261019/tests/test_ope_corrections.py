"""Correction-v1 positive/negative gate plus archived-row regression.

Run --fixtures-only before generating certificates or processing formal inputs.
The full suite additionally consumes the frozen 107-row audit fixture.
"""
from __future__ import annotations
import argparse
import copy
import csv
import hashlib
import json
import math
import platform
import sys
import tempfile
import unittest
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import numpy as np
import ope
import signed_cg as scg

TOL=1e-10

def close(a,b):
    return math.isfinite(float(a)) and abs(float(a)-float(b))<=TOL*max(1.,abs(float(b)))

def small_cg():
    fs={'14|14|14|s0_s0':1/math.sqrt(3),'14|14|14|half':1/(2*math.sqrt(3)),
        '14|14|14|s1_s1':1/(3*math.sqrt(3)),'5|14|5|s0_s0':2/math.sqrt(14),
        '5|14|5|half':1/(2*math.sqrt(14)),'5|1|5|s0_s0':1.,
        '5|5|1|s0_s0':1/math.sqrt(5),'14|14|55|s0_s0':.5}
    return {'factors':{k:{'status':'supported','factor':v} for k,v in fs.items()},
            'rep_dims':ope.DIM,'trace_K':{'14|14|14':math.sqrt(189/10),'1|5|5':math.sqrt(5),'5|1|5':math.sqrt(5),'5|5|1':math.sqrt(5)},
            'exchange_parity':{'14|14|14':{'sign':1,'status':'supported'}}}

def row(**kw):
    r={'N':6,'sector':'s0_s0','insertion':'tensorG','rank':0,'X_label':'kk_C2_5_m1',
       'Z_label':'kk_C2_5_m1','X_C2':5,'Z_C2':5,'me_1':.4,'me_2':.1,
       'X_parity_verified_exact':True,'Z_parity_verified_exact':True,'X_P_exact':1,'Z_P_exact':1}
    return {**r,**kw}

def norm():return {'phi_normalization':2.,'Z_T':1.,'beta':[2.,3.],'gates':{'Z_S_raw':-2.},'vacuum_expectation_Os':8.}

class TestPositiveNegativeFixtures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cg=small_cg();entries={}
        for name,rank,basis in [('5',1,np.eye(5)),('14',2,scg.stf2_basis().reshape(14,25).T)]:
            result=scg.certify_rep(name,rank,basis,cls.cg)
            entries.update(result['entries'])
        cls.cert={'schema':scg.SCHEMA,'all_geometry_checks_passed':True,'entries':entries}

    def test_cg_positive_and_negative_sector_geometry(self):
        expected={('5','s0_s0'):2/math.sqrt(14),('5','half'):-1/(2*math.sqrt(14)),
                  ('14','s0_s0'):1/math.sqrt(3),('14','half'):1/(2*math.sqrt(3)),
                  ('14','s1_s1'):-1/(3*math.sqrt(3))}
        for (rep,sector),v in expected.items():
            actual,status,_=scg.signed_factor(self.cert,rep,sector)
            self.assertEqual(status,'certified_unique_invariant');self.assertTrue(close(actual,v))

    def test_signed_negative_component_corrects_before_fit(self):
        f=1/(3*math.sqrt(3));raw=row(sector='s1_s1',me_1=-f,me_2=0.)
        out=ope.normalize(raw,norm(),self.cg,True,signed_cg=self.cert)
        self.assertTrue(close(out['lambda_iso_route'],1.));self.assertTrue(close(out['lambda_iso_component_signed'],-1.))
        self.assertTrue(out['signed_invariant_certified']);self.assertTrue(out['signed'])

    def test_signed_positive_component(self):
        f=1/math.sqrt(3);out=ope.normalize(row(me_1=f,me_2=0),norm(),self.cg,signed_cg=self.cert)
        self.assertTrue(close(out['lambda_iso_route'],1.));self.assertEqual(out['cg_sign_status'],'certified_unique_invariant')

    def test_raw_components_are_never_mutated(self):
        raw=row(me_1=-.3,me_2=.1);before=copy.deepcopy(raw)
        ope.normalize(raw,norm(),self.cg,signed_cg=self.cert)
        self.assertEqual(raw,before)

    def test_unknown_signed_cg_remains_magnitude_only(self):
        f=1/math.sqrt(3);out=ope.normalize(row(me_1=-2*f,me_2=0),norm(),self.cg,signed_cg={})
        self.assertTrue(close(out['lambda_iso_route'],2.));self.assertTrue(close(out['lambda_iso_component_signed'],-2.))
        self.assertFalse(out['signed']);self.assertFalse(out['physical_publication_allowed'])
        self.assertEqual(out['coefficient_kind'],'magnitude_only_unknown_signed_CG')

    def test_wrong_signed_magnitude_is_rejected(self):
        bad=copy.deepcopy(self.cert);bad['entries']['14|14|14|s0_s0']['signed_factor']=.2
        bad['entries']['14|14|14|s0_s0']['factor']=.2
        with self.assertRaisesRegex(ValueError,'magnitude_mismatch'):ope.normalize(row(),norm(),self.cg,signed_cg=bad)

    def test_bad_certificate_internal_magnitude_is_rejected(self):
        bad=copy.deepcopy(self.cert);bad['entries']['14|14|14|s0_s0']['factor']=.2
        with self.assertRaisesRegex(ValueError,'invalid_signed_CG_factor'):scg.signed_factor(bad,'14','s0_s0')

    def test_multiplicity_is_blocked_and_not_zero(self):
        cg={'factors':{'35|14|35|s1_s1':{'factor':.2,'status':'supported'}}}
        cert={'entries':{'35|14|35|s1_s1':{'status':'irrep_multiplicity_unresolved','multiplicity':2}}}
        out=ope.normalize(row(sector='s1_s1',X_C2=6,Z_C2=6),norm(),cg,signed_cg=cert)
        self.assertEqual(out['normalization_status'],'CG_irrep_multiplicity_unresolved');self.assertNotIn('lambda_3j',out)

    def test_missing_norm_is_rejected(self):
        out=ope.normalize(row(),{},self.cg,signed_cg=self.cert)
        self.assertEqual(out['normalization_status'],'missing_normalization_parameter')

    def test_zero_norm_is_rejected(self):
        out=ope.normalize(row(),{**norm(),'Z_T':0.},self.cg,signed_cg=self.cert)
        self.assertEqual(out['normalization_status'],'zero_or_invalid_normalization')

    def test_wrong_norm_detected_by_unit_calibration(self):
        f=1/math.sqrt(3);out=ope.normalize(row(me_1=f,me_2=0),{**norm(),'Z_T':2.},self.cg,signed_cg=self.cert)
        self.assertFalse(close(out['lambda_iso_route'],1.));self.assertTrue(close(out['lambda_iso_route'],.5))

    def test_S_even_forbidden_is_constructed_zero(self):
        raw=row(insertion='singlet',X_C2=2,Z_C2=2,X_label='a',Z_label='b',X_P_exact=1,Z_P_exact=-1,me_1=3,me_2=7)
        out=ope.normalize(raw,norm(),self.cg,signed_cg=self.cert)
        self.assertEqual(out['operator_projection_factor'],0);self.assertTrue(close(out['me'],0));self.assertTrue(close(out['lambda_3j'],0))

    def test_S_unverified_parity_is_rejected(self):
        out=ope.normalize(row(insertion='singlet',X_parity_verified_exact=False),norm(),self.cg,signed_cg=self.cert)
        self.assertEqual(out['normalization_status'],'singlet_projection_parity_unresolved')

    def test_signed_S_vacuum_and_negative_Z(self):
        raw=row(insertion='singlet',X_C2=2,Z_C2=2,me_1=3.,me_2=0.)
        out=ope.normalize(raw,norm(),self.cg,signed_cg=self.cert)
        self.assertTrue(close(out['me'],-2.));self.assertTrue(close(out['lambda_iso_route'],1.))

    def test_half_diagonal_S_also_subtracts_identity(self):
        cg=copy.deepcopy(self.cg);cg['factors']['5|1|5|half']={'status':'supported','factor':1.}
        out=ope.normalize(row(sector='half',insertion='singlet',X_C2=2,Z_C2=2,me_1=3.,me_2=0.),norm(),cg)
        self.assertTrue(close(out['me'],-2.));self.assertEqual(out['identity_overlap_for_subtraction'],1.)

    def test_odd_T_keeps_both_diagnostics_and_never_global_certifies(self):
        raw=row(rank=1,Z_label='target',Z_C2=14,me_1=.2,me_2=.1)
        out=ope.normalize(raw,norm(),self.cg,True,signed_cg=self.cert)
        self.assertTrue(math.isfinite(out['lambda_3j']));self.assertFalse(out['physical_publication_allowed'])
        self.assertTrue(close(out['lambda_3j_tensor_plus_diagnostic'],3*out['lambda_3j_tensor_minus_diagnostic']))
        self.assertEqual(out['tensor_sign_status'],'odd_tensor_global_physical_unverified')

    def test_spin2_and_dimension_factors(self):
        raw=row(insertion='gamma2',rank=2,X_C2=2,Z_C2=0,X_label='phi',Z_label='stress',me_1=.2,me_2=0)
        out=ope.normalize(raw,norm(),self.cg)
        expected=math.sqrt(15/2)*.1*math.sqrt(5)
        self.assertTrue(close(out['lambda_3j'],expected));self.assertFalse(close(out['lambda_3j'],.1))

    def test_unfixed_phase_abs_is_taken_before_fit(self):
        rows=[{'N':n,'signed':False,'signed_invariant_certified':False,'lambda_3j':(-1)**n*(1+.5/n)} for n in range(5,11)]
        values,policy=ope.route_fit_values(rows);self.assertEqual(policy,'magnitude_phase_not_fixed')
        self.assertTrue(all(v>0 for v in values.values()));self.assertTrue(close(ope.extrapolate(values)['lambda_3j_inf'],1.))

    def test_signed_negative_intercept_is_preserved(self):
        rows=[{'N':n,'signed':True,'signed_invariant_certified':True,'lambda_3j':-1.+.5/n} for n in range(5,11)]
        values,policy=ope.route_fit_values(rows);self.assertEqual(policy,'signed_invariant_certified')
        self.assertTrue(close(ope.extrapolate(values)['lambda_3j_inf'],-1.))

    def test_route_diff_does_not_abs_negative_intercept(self):
        a={'sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':1/n-.05 for n in range(6,11)}}
        b={'sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':.1 for n in range(6,11)}}
        out=ope.compare_routes(a,b,list(range(6,11)))
        self.assertTrue(close(out['intercept_A'],-.05));self.assertTrue(close(out['route_diff'],.15))
        self.assertTrue(out['negative_common_magnitude_intercept'])

    def test_route_diff_signed_policy(self):
        a={'sign_convention':'signed_invariant_certified',**{f'lambda_3j_N{n}':-1+.5/n for n in range(6,11)}}
        b={'sign_convention':'signed_invariant_certified',**{f'lambda_3j_N{n}':1+.5/n for n in range(6,11)}}
        out=ope.compare_routes(a,b,list(range(6,11)));self.assertTrue(close(out['route_diff'],2.))

    def test_route_diff_uses_matched_Ns(self):
        a={'sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':1+.5/n for n in range(6,11)}}
        b={'sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':2+.5/n for n in [6,7,8,10]}}
        out=ope.compare_routes(a,b,list(range(6,11)));self.assertEqual(out['common_Ns'],'6;7;8;10');self.assertTrue(close(out['route_diff'],1.))

    def test_pair_type_same_insertion_keeps_metric_without_route_claim(self):
        a={'route':'T','sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':1.+.5/n for n in range(6,11)}}
        b={**a};out=ope.compare_routes(a,b,list(range(6,11)))
        self.assertEqual(out['comparison_type'],'same_insertion_reverse_consistency');self.assertTrue(close(out['route_diff'],0.))

    def test_reverse_only_zero_is_not_route_uncertainty(self):
        route={'namespace':'integer_KK','channel_key':'test','directed_route_key':'T_forward','C_rep':'14','trace_K':2.}
        pair={'namespace':'integer_KK','channel_key':'test','route_A':'T_forward','route_B':'T_reverse',
              'comparison_type':'same_insertion_reverse_consistency','route_diff':0.}
        out=ope.aggregate_route_comparisons(route,[pair])
        self.assertTrue(math.isnan(out['route_diff']));self.assertTrue(math.isnan(out['lambda_trace_route_diff']))
        self.assertEqual(out['route_diff_status'],'no_different_insertions_comparison')
        self.assertTrue(close(out['reverse_consistency_diff'],0.));self.assertTrue(close(out['lambda_iso_reverse_consistency_diff'],0.))

    def test_different_insertion_zero_is_an_available_comparison(self):
        a={'route':'phi','sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':1.+.5/n for n in range(6,11)}}
        b={**a,'route':'S'};pair={**ope.compare_routes(a,b,list(range(6,11))),
            'namespace':'integer_KK','channel_key':'test','route_A':'phi_route','route_B':'S_route'}
        route={'namespace':'integer_KK','channel_key':'test','directed_route_key':'phi_route','C_rep':'1','trace_K':math.sqrt(5)}
        out=ope.aggregate_route_comparisons(route,[pair])
        self.assertEqual(pair['comparison_type'],'different_insertions');self.assertTrue(close(out['route_diff'],0.))
        self.assertEqual(out['route_diff_status'],'different_insertions_available');self.assertTrue(math.isnan(out['reverse_consistency_diff']))

    def test_reverse_difference_does_not_inflate_insertion_error_and_units_scale(self):
        route={'namespace':'integer_KK','channel_key':'test','directed_route_key':'T_forward','C_rep':'14','trace_K':2.}
        base={'namespace':'integer_KK','channel_key':'test','route_A':'T_forward'}
        pairs=[{**base,'route_B':'T_reverse','comparison_type':'same_insertion_reverse_consistency','route_diff':4.},
               {**base,'route_B':'S_route','comparison_type':'different_insertions','route_diff':.4}]
        out=ope.aggregate_route_comparisons(route,pairs)
        self.assertTrue(close(out['route_diff'],.4));self.assertTrue(close(out['reverse_consistency_diff'],4.))
        self.assertTrue(close(out['lambda_3j_route_diff'],.4));self.assertTrue(close(out['lambda_trace_route_diff'],.2))
        self.assertTrue(close(out['lambda_iso_route_diff'],.4/math.sqrt(14)))
        self.assertTrue(close(out['lambda_trace_reverse_consistency_diff'],2.));self.assertTrue(close(out['lambda_iso_reverse_consistency_diff'],4/math.sqrt(14)))

    def test_different_insertions_without_common_fit_stay_missing(self):
        a={'route':'T','sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':.7 for n in [6,7,8]}}
        b={'route':'S','sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':.65 for n in [8,9,10]}}
        pair={**ope.compare_routes(a,b,list(range(6,11))),'namespace':'integer_KK','channel_key':'test','route_A':'T_route','route_B':'S_route'}
        route={'namespace':'integer_KK','channel_key':'test','directed_route_key':'T_route','C_rep':'14','trace_K':math.sqrt(14)}
        out=ope.aggregate_route_comparisons(route,[pair]);self.assertTrue(math.isnan(out['route_diff']))
        self.assertEqual(out['route_diff_status'],'different_insertions_insufficient_common_sizes')

    def test_TTS_distinct_insertion_difference_remains_numeric(self):
        a={'route':'T','sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':.7+.5/n for n in range(6,11)}}
        b={'route':'S','sign_convention':'magnitude_phase_not_fixed',**{f'lambda_3j_N{n}':.65+.5/n for n in range(6,11)}}
        pair={**ope.compare_routes(a,b,list(range(6,11))),'namespace':'integer_KK','channel_key':'ttS','route_A':'T_route','route_B':'S_route'}
        route={'namespace':'integer_KK','channel_key':'ttS','directed_route_key':'T_route','C_rep':'1','trace_K':math.sqrt(14)}
        out=ope.aggregate_route_comparisons(route,[pair]);self.assertTrue(close(out['route_diff'],.05))

    def test_same_main_model_difference_excludes_N5(self):
        values={n:1.+.5/n for n in range(6,11)};values[5]=1e4
        out=ope.extrapolate(values)
        self.assertTrue(close(out['same_main_quadratic_intercept'],1.));self.assertEqual(out['quadratic_Ns'],'6;7;8;9;10')
        self.assertGreater(abs(out['all_sizes_quadratic_intercept']-1),1.)

    def test_all_error_units_and_intercepts_scale(self):
        r={'lambda_3j_inf':8.,'lambda_3j_N5':12.,'SE':2.,'sys_window':3.,'err_main':math.sqrt(13),
           'model_diff':4.,'same_main_quadratic_intercept':16.,'same_main_quadratic_SE':6.,
           'same_main_sqrt_intercept':20.,'same_main_sqrt_SE':7.,'quadratic_model_shift':8.,'sqrt_model_shift':12.}
        ope.scale_fit_fields(r,'trace',.25,[5])
        for k,v in [('inf',2.),('N5',3.),('SE',.5),('model_diff',1.),('same_main_quadratic_intercept',4.),('same_main_quadratic_SE',1.5),('same_main_sqrt_intercept',5.),('same_main_sqrt_SE',1.75),('quadratic_model_shift',2.)]:
            self.assertTrue(close(r['lambda_trace_'+k],v),k)

    def test_missing_error_stays_nan(self):
        r={'lambda_3j_inf':1.};ope.scale_fit_fields(r,'trace',np.nan,[5])
        self.assertTrue(math.isnan(r['lambda_trace_inf']));self.assertTrue(math.isnan(r['lambda_trace_model_diff']))

    def test_fullQ_protocol_positive(self):
        ope.validate_fullq_row({'source_profile':'full_saved_KK_Q_sources_no_tail_drop_v1','source_captured_weight':1.,'source_discarded_weight':0.,'source_coeff_norm2':1.})

    def test_aliases_are_candidate_scoped_without_key_changes(self):
        for name in ['phi_prime','phi_double_prime','T_prime','T_double_prime','S_prime']:
            info=ope.name_metadata(name)
            self.assertEqual(info['name_status'],'rank_based_KK_candidate_alias')
            self.assertIn('not_certified_CFT_primary',info['alias_scope'])
        self.assertEqual(ope.NAMES[('1',0,-1,1)],'S_minus')
        self.assertIn('separate_spectrum_PD_evidence',ope.name_metadata('S_minus')['alias_scope'])

    def test_Casimir_tolerance_rejects_bad_representation(self):
        self.assertEqual(ope.rep(5+1e-6),'14');self.assertIsNone(ope.rep(5+1e-4))

    def test_clipped_source_and_missing_capture_rejected(self):
        for r in [{'source_profile':'legacy_tail_le1e-6'},{'source_profile':'full_saved_KK_Q_sources_no_tail_drop_v1'},
                  {'source_profile':'full_saved_KK_Q_sources_no_tail_drop_v1','source_captured_weight':1.,'source_discarded_weight':1e-6,'source_coeff_norm2':1.}]:
            with self.assertRaises(ValueError):ope.validate_fullq_row(r)

    def test_certificate_schema_and_hash_rejected(self):
        with tempfile.TemporaryDirectory(dir=ROOT/'tests') as tmp:
            p=Path(tmp)/'cert.json';cg=Path(tmp)/'cg.json';cg.write_text('{}',encoding='utf-8')
            p.write_text(json.dumps({'schema':'wrong','all_geometry_checks_passed':True}),encoding='utf-8')
            with self.assertRaises(ValueError):scg.load_certificates(p,cg)
            p.write_text(json.dumps({**self.cert,'magnitude_cg_sha256':'wrong'}),encoding='utf-8')
            with self.assertRaises(ValueError):scg.load_certificates(p,cg)

    def test_synthetic_build_keeps_odd_response_and_blank_physical(self):
        with tempfile.TemporaryDirectory(dir=ROOT/'tests') as tmp:
            root=Path(tmp);cgfile=root/'cg.json';cg=self.cg
            cg['factors']['14|14|14|s0_s0']={'status':'supported','factor':1/math.sqrt(3)}
            cgfile.write_text(json.dumps(cg),encoding='utf-8')
            cert={**self.cert,'magnitude_cg_sha256':hashlib.sha256(cgfile.read_bytes()).hexdigest()}
            cp=root/'signed_cg_certificates.json';cp.write_text(json.dumps(cert),encoding='utf-8')
            for n in range(5,11):
                phy=root/'physics'/f'N{n}';fq=root/'fullQ'/f'N{n}';phy.mkdir(parents=True);fq.mkdir(parents=True)
                (phy/'ope3.toml').write_text('phi_normalization=2.0\nZ_T=1.0\nbeta=[2.0,3.0]\nvacuum_expectation_Os=8.0\n[gates]\nZ_S_raw=-2.0\n',encoding='utf-8')
                with (phy/'parity_kk.csv').open('w',encoding='utf-8',newline='') as f:
                    w=csv.DictWriter(f,['sA','sB','L','threshold','C2','mode','energy','Delta','sigmaE','K2','P_expectation','P']);w.writeheader()
                    for l,delta in [(0,1.5),(1,4.)]:w.writerow(dict(sA=0,sB=0,L=l,threshold=.25,C2=5,mode=1,energy=delta,Delta=delta,sigmaE=0,K2=0,P_expectation=1,P=1))
                rows=[]
                for l in [0,1]:
                    rows.append(dict(N=n,sector='s0_s0',insertion='tensorG',rank=l,X_label='kk_C2_5_m1',X_C2=5,X_Delta=1.5,X_K2=0,X_sigmaE=0,
                       Z_label='kk_C2_5_m1',Z_C2=5,Z_Delta=1.5 if l==0 else 4.,Z_K2=0,Z_sigmaE=0,
                       me_1=.2+.1/n,me_2=.1,source_profile='full_saved_KK_Q_sources_no_tail_drop_v1',source_captured_weight=1.,source_discarded_weight=0.,source_coeff_norm2=1.))
                with (fq/'xy_blocks_raw.csv').open('w',encoding='utf-8',newline='') as f:
                    w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
            summary=ope.build_ope(root/'physics',root/'fullQ',None,cgfile,None,root/'out',{'signed_cg_file':str(cp)})
            with (root/'out/routes.csv').open(encoding='utf-8') as stream:
                routes=list(csv.DictReader(stream))
            odds=[r for r in routes if r['spin']=='1'];self.assertEqual(len(odds),1)
            self.assertTrue(math.isfinite(float(odds[0]['lambda_3j_inf'])));self.assertEqual(odds[0]['physical_lambda_3j_inf'],'')
            self.assertEqual(odds[0]['physical_publication_allowed'],'False');self.assertTrue('Bose_primary_forbidden' in odds[0]['physical_publication_status'])
            self.assertEqual(odds[0]['route_diff'],'');self.assertEqual(odds[0]['reverse_consistency_diff'],'')
            self.assertFalse(summary['tensor_odd_sign_validated']);self.assertEqual(summary['certified_CFT_coefficients'],0)


class TestFrozen107Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cgfile=ROOT/'inputs/cg/cg_factors.json'
        cls.cert=scg.load_certificates(ROOT/'inputs/cg/signed_cg_certificates.json',cls.cgfile)
        with (ROOT/'audit_inputs/ope/affected_signed_tensor_components.csv').open(encoding='utf-8-sig',newline='') as f:cls.rows=list(csv.DictReader(f))

    def test_all107_and77_archived_components_have_general_certificates(self):
        self.assertEqual(len(self.rows),107);self.assertEqual(sum(r['selected_for_route_fit']=='True' for r in self.rows),77)
        for r in self.rows:
            f,status,_=scg.signed_factor(self.cert,r['X_rep'],r['sector'])
            self.assertEqual(status,'certified_unique_invariant',r['raw_row_id'])
            self.assertTrue(close(abs(f),float(r['cg_magnitude'])),r['raw_row_id'])

    def test_all60_previous_sign_proofs_and24_negative_cases_match(self):
        known=[r for r in self.rows if r['independent_signed_CG_sign']]
        self.assertEqual(len(known),60);self.assertEqual(sum(float(r['independent_signed_CG_sign'])<0 for r in known),24)
        for r in known:
            f,_,_=scg.signed_factor(self.cert,r['X_rep'],r['sector'])
            self.assertEqual(1 if f>0 else -1,int(r['independent_signed_CG_sign']))

    def test_frozen_components_recompute_signed_reduction(self):
        cg=json.loads(self.cgfile.read_text(encoding='utf-8'))
        for r in self.rows:
            raw=row(sector=r['sector'],X_C2={v:k for k,v in ope.REP.items()}[r['X_rep']],Z_C2={v:k for k,v in ope.REP.items()}[r['X_rep']],
                    X_label=r['X_label'],Z_label=r['Z_label'],me_1=float(r['component_me']),me_2=0.)
            out=ope.normalize(raw,{**norm(),'Z_T':float(r['normalization_Z'])},cg,signed_cg=self.cert)
            f,_,_=scg.signed_factor(self.cert,r['X_rep'],r['sector'])
            expected=float(r['reported_signed_lambda3j'])/(1 if f>0 else -1)
            self.assertTrue(close(out['lambda_3j'],expected),r['raw_row_id'])

    def test_high_multiplicities_remain_blocked(self):
        for rep in ['35','81']:
            for sector in ['half','s1_s1']:
                f,status,_=scg.signed_factor(self.cert,rep,sector)
                self.assertIsNone(f);self.assertEqual(status,'irrep_multiplicity_unresolved')

    def test_numeric_basis_digest(self):
        path=ROOT/'inputs/cg'/self.cert['numeric_basis_file']
        self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),self.cert['numeric_basis_sha256'])


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--fixtures-only',action='store_true');args=parser.parse_args()
    loader=unittest.TestLoader();suite=unittest.TestSuite([loader.loadTestsFromTestCase(TestPositiveNegativeFixtures)])
    if not args.fixtures_only:suite.addTests(loader.loadTestsFromTestCase(TestFrozen107Evidence))
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    receipt={'stage':'synthetic_positive_negative_gate' if args.fixtures_only else 'full_correction_tests',
      'tests':result.testsRun,'failures':len(result.failures),'errors':len(result.errors),'passed':result.wasSuccessful(),
      'python':platform.python_version(),'numpy':np.__version__,'fixture_source':'synthetic only' if args.fixtures_only else 'synthetic + frozen 107-row audit evidence',
      'test_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
      'ope_sha256':hashlib.sha256((ROOT/'code/ope.py').read_bytes()).hexdigest(),
      'signed_cg_sha256':hashlib.sha256((ROOT/'code/signed_cg.py').read_bytes()).hexdigest()}
    review=ROOT/'review';review.mkdir(exist_ok=True)
    (review/('OPE_fixture_gate.json' if args.fixtures_only else 'OPE_test_receipt.json')).write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    raise SystemExit(0 if result.wasSuccessful() else 1)
