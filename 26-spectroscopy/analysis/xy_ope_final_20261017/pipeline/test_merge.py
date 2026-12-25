"""Small adversarial checks for the substantive scientific corrections."""
import math
from pathlib import Path
import unittest
import numpy as np
import pandas as pd
from merge_analyze import extrapolate,load_catalog,match_state,normalize,bose_proof,scaled_normalizations,enumerate_expected

class Corrections(unittest.TestCase):
    def test_windows_use_actual_sizes_and_do_not_fallback(self):
        values={n:2+3/n for n in range(5,12) if n!=10}
        fit=extrapolate(values)
        self.assertEqual(fit['fit_Ns'],'6;7;8;9;11')
        self.assertFalse(fit['main_window_complete'])
        self.assertAlmostEqual(fit['lambda_3j_inf'],2,places=12)
        self.assertTrue(math.isnan(extrapolate({5:1,6:2,7:3,8:4})['lambda_3j_inf']))

    def test_quadratic_sensitivity_does_not_enter_main_error(self):
        values={n:2+3/n+7/n**2 for n in range(5,12)}
        fit=extrapolate(values)
        self.assertGreater(fit['quadratic_sensitivity'],0)
        self.assertAlmostEqual(fit['err_main'],math.hypot(fit['SE'],max(abs(fit['linear_N5_10']-fit['lambda_3j_inf']),abs(fit['linear_N7_11']-fit['lambda_3j_inf']))))

    def test_near_degenerate_rows_are_not_rounded_away_and_ids_win(self):
        folder=Path(__file__).parent/'test_fixture'
        folder.mkdir(exist_ok=True)
        if True:
            p=folder/'p.csv'
            pd.DataFrame([dict(sA=0,sB=0,L=0,threshold=.25,C2=0,mode=m,Delta=d,sigmaE=0,K2=0,P=parity)
                          for m,d,parity in [(1,0,1),(2,2.8,1),(3,5.321,-1),(4,5.8887,1),(5,5.8888,1)]]).to_csv(p,index=False)
            cat=load_catalog(p,11)
            self.assertEqual(len(cat),5)
            self.assertEqual(cat.loc[cat.P==-1,'name'].iloc[0],'S_minus')
            rr=dict(X_label='kk_C2_0_m4',X_C2=0,X_Delta=5.8887,sector='s0_s0',rank=0)
            self.assertEqual(match_state(cat,rr,'X',11)['name'],'S_prime')
            rr['X_label']='raw_4'
            self.assertEqual(match_state(cat,rr,'X',11)['status'],'matching_ambiguity')

    def test_scalar_vacuum_subtraction_and_signed_normalization(self):
        rr=dict(insertion='singlet',rank=0,me_1=2.,me_2=3.,X_label='same',Z_label='same',sector='s0_s0',X_C2=5,Z_C2=5)
        o3=dict(beta=[2.,-1.],gates=dict(Z_S_raw=-2.),vacuum_expectation_Os=2.)
        cg=dict(factors={'14|1|14|s0_s0':dict(factor=1,status='supported')},rep_dims={'14':14})
        out=normalize(rr,o3,cg)
        self.assertAlmostEqual(out['lambda_iso'],.5)
        self.assertAlmostEqual(out['lambda_3j'],.5*math.sqrt(14))
        cg['factors']['14|1|14|s0_s0']['status']='irrep_multiplicity_unresolved'
        self.assertEqual(normalize(rr,o3,cg)['normalization_status'],'CG_irrep_multiplicity_unresolved')

    def test_bose_requires_identical_operator_not_only_rep(self):
        cg={'exchange_parity':{'5|5|10':{'sign':-1,'status':'supported'},'5|5|14':{'sign':1,'status':'supported'}}}
        self.assertIsNone(bose_proof(cg,'5|L0|P-1|r1','phi','10',1))
        self.assertIsNotNone(bose_proof(cg,'5|L0|P-1|r1','phi','14',1))
        self.assertIsNone(bose_proof(cg,'5|L0|P-1|r2','phi','14',1))

    def test_errors_follow_the_quoted_normalization(self):
        record=dict(C_rep='14',trace_K=2.,err_main=4.,route_diff=2.,err_with_route=math.sqrt(20),quadratic_sensitivity=6.,lambda_3j_N11=8.)
        scaled=scaled_normalizations(record,{'rep_dims':{'14':14}})
        self.assertAlmostEqual(scaled['lambda_iso_err_main'],4/math.sqrt(14))
        self.assertAlmostEqual(scaled['lambda_trace_err_main'],2.)
        self.assertAlmostEqual(scaled['lambda_trace_N11'],4.)
        self.assertAlmostEqual(scaled['lambda_trace_quadratic_sensitivity'],3.)
        record['trace_K']=np.nan
        self.assertTrue(math.isnan(scaled_normalizations(record,{'rep_dims':{'14':14}})['lambda_trace_err_main']))

    def test_forbidden_product_is_not_a_missing_component(self):
        key='1|L0|P+1|r2'
        cat=pd.DataFrame([dict(N=11,sector='s0_s0',rep='1',L=0,P=1,name='S',operator_key=key,Delta=2.8)])
        factors={f'1|5|1|{sector}':{'status':'representation_forbidden' if sector=='s0_s0' else 'sector_component_absent_or_nonunique'}
                 for sector in ['s0_s0','s1_s1','half','s2_s2']}
        raw=pd.DataFrame(columns=['N','channel_key','route','status'])
        expected=enumerate_expected(cat,raw,{'factors':factors},{key:2.8},{11:{'xy_blocks_raw.csv':'present'}})
        phi=expected[expected.route=='phi'].iloc[0]
        self.assertEqual(phi.status,'selection_forbidden')
        self.assertEqual(phi.reason,'SO5_tensor_product_forbidden')

if __name__=='__main__': unittest.main()
