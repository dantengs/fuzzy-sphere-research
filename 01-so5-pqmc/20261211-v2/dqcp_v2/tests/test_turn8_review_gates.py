"""Regression tests for the restored and fail-closed validation gates."""
import unittest
from unittest.mock import patch
import numpy as np
from scipy.stats import norm
from dqcp_v2.turn8_gates import fit_readiness,raw_bonferroni,exact_window_consistency
from dqcp_v2.report_turn8 import compare_spectral_fits,singlet_window_comparisons,control_window_comparisons,paired_window_stability,assess_primary_channel_windows


def fit(value=5.,snr=2.,rank=2):
    return {'status':'CONDITIONAL','E_S':value,'se':.1,'central_rank':rank,
            'snr':{'status':'CONDITIONAL_PASS','snr':[snr,snr]},
            'train_loo':np.array([value-.02,value,value+.02]),
            'validation_loo':np.array([value-.03,value,value+.03])}


def complete_family(n):
    def row(shape):return {'value':np.zeros(shape),'se':np.ones(shape),'finite_theta_ED':np.zeros(shape)}
    d=2 if n==4 else 3
    q={'singlet':row((40,d,d)),'energy':row(()),'m2':row(()),'S_L':row((3,))}
    for name in ('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT','phi_para'):q['channel_'+name]=row((40,))
    return q


class ReviewGateTests(unittest.TestCase):
    def test_control_readiness_status_snr_rank_and_boundaries(self):
        good=fit();self.assertEqual(fit_readiness(good,rank=2)['status'],'CONDITIONAL_PASS')
        self.assertEqual(compare_spectral_fits(good,fit(snr=1.327),1.,rank=2)['status'],'UNRESOLVED_FIT_OR_SNR')
        self.assertEqual(compare_spectral_fits(good,fit(rank=1),1.,rank=2)['status'],'UNRESOLVED_FIT_OR_SNR')
        bad=fit();bad['status']='UNRESOLVED_GEVP_OR_JACKKNIFE'
        self.assertEqual(fit_readiness(bad,rank=2)['status'],'UNRESOLVED_FIT')
        bad=fit();bad['snr']={'status':'CONDITIONAL_PASS','snr':[]}
        self.assertEqual(fit_readiness(bad)['status'],'UNRESOLVED_SIGNAL_TO_NOISE')
        bad=fit();bad['se']=float('nan')
        self.assertEqual(fit_readiness(bad)['status'],'UNRESOLVED_NONFINITE_FIT')
        self.assertEqual(compare_spectral_fits(good,fit(value=7.),1.,rank=2)['status'],'UNRESOLVED')

    def test_bonferroni_fwer_and_invalid_variance(self):
        q=complete_family(4);threshold=norm.isf(.01/(2*485));q['singlet']['value'][0,0,0]=threshold-.001
        self.assertEqual(raw_bonferroni(q,n=4,pair_count=40)['status'],'CONDITIONAL_PASS')
        self.assertEqual(raw_bonferroni(q,n=4,pair_count=40)['tests'],485)
        self.assertEqual(raw_bonferroni(complete_family(5),n=5,pair_count=40)['tests'],685)
        q['singlet']['value'][0,0,0]=threshold+.001
        self.assertEqual(raw_bonferroni(q,n=4,pair_count=40)['status'],'UNRESOLVED_FWER')
        q['singlet']['se'][0,0,0]=0
        self.assertEqual(raw_bonferroni(q,n=4,pair_count=40)['status'],'UNRESOLVED_INVALID_ERRORS')

    def test_bonferroni_adversarial_offdiagonal_and_omitted_channel(self):
        q=complete_family(5);q['singlet']['value'][17,0,2]=100.
        self.assertEqual(raw_bonferroni(q,n=5,pair_count=40)['status'],'UNRESOLVED_FWER')
        q=complete_family(5);q['channel_phi_para']['value'][13]=100.
        self.assertEqual(raw_bonferroni(q,n=5,pair_count=40)['status'],'UNRESOLVED_FWER')
        self.assertEqual(raw_bonferroni(q,n=5,pair_count=39)['status'],'UNRESOLVED_INCOMPLETE_FAMILY')
        del q['channel_phi_para']
        self.assertEqual(raw_bonferroni(q,n=5,pair_count=40)['status'],'UNRESOLVED_INCOMPLETE_FAMILY')

    def test_exact_ed_pointwise_gap_counterexample(self):
        t=np.arange(7)*.1;curve=np.exp(-4*t)+0.1652988882
        c=np.zeros((len(t),2,2));c[:,0,0]=np.exp(-t);c[:,1,1]=curve
        r=exact_window_consistency(t,c,4,[{'label':'test','window':(.3,.6)}],2.)
        q=r['windows']['test'];self.assertAlmostEqual(q['exact_fit_gap'],2.,places=8)
        np.testing.assert_allclose(q['pointwise_gaps'],[2.39349,2.,1.60651],atol=2e-5)
        self.assertFalse(q['pointwise_pass']);self.assertEqual(r['status'],'UNRESOLVED_ED_WINDOW')

    def test_primary_channel_late_window_snr_counterexample(self):
        labels=['early','middle','late'];channels=('phi_perp','current_J','tensor_T')
        def channel(snr):return {'status':'CONDITIONAL','value':5.,'se':.1,'loo':np.array([4.9,5.,5.1]),'snr':{'status':'CONDITIONAL_PASS','snr':[snr]}}
        data={label:{k:channel(5.) for k in channels} for label in labels}
        self.assertTrue(assess_primary_channel_windows(data,labels,1.)['signal_ready'])
        data['late']['current_J']=channel(1.327)
        r=assess_primary_channel_windows(data,labels,1.)
        self.assertFalse(r['signal_ready']);self.assertEqual(r['plateau']['current_J']['status'],'UNRESOLVED_FIT_OR_SNR')

    def test_exact_ed_subspace_and_pedestal_obstruction(self):
        t=np.arange(7)*.1
        c=np.array([np.diag([2.,np.exp(-2*x),np.exp(-4*x)]) for x in t])
        defs=[{'label':'x','window':(.3,.6),'t0':.1,'td':.2}]
        r=exact_window_consistency(t,c,5,defs,2.)
        self.assertEqual(r['status'],'CONDITIONAL_PASS')
        self.assertAlmostEqual(r['windows']['x']['exact_fit_gap'],2.)
        self.assertTrue(r['windows']['x']['full_basis_gap'] is None or r['windows']['x']['full_basis_gap']<.1)
        c[:,1,1]=3.+np.exp(-2*t)
        self.assertEqual(exact_window_consistency(t,c,5,defs,2.)['status'],'UNRESOLVED_ED_WINDOW')
        c[0,1,1]=np.nan
        self.assertEqual(exact_window_consistency(t,c,5,defs,2.)['status'],'UNRESOLVED_INVALID_ED_REFERENCE')

    def test_all_three_pairs_include_primary_and_fail_closed(self):
        labels=['early','late_short','late_long']
        data={k:{'heldout_V2V4':fit()} for k in labels}
        result=singlet_window_comparisons(data,labels,1.,n=5)
        self.assertEqual(len(result),3)
        self.assertTrue(all(q['status']=='CONDITIONAL_PASS' for q in result.values()))
        data['early']['heldout_V2V4']=fit(value=8.)
        result=singlet_window_comparisons(data,labels,1.,n=5)
        self.assertEqual(result['early__vs__late_short']['status'],'UNRESOLVED_WINDOW_DEPENDENCE')
        self.assertEqual(result['late_short__vs__late_long']['status'],'CONDITIONAL_PASS')
        data['late_long']['heldout_V2V4']=fit(snr=1.999)
        result=singlet_window_comparisons(data,labels,1.,n=5)
        self.assertEqual(result['early__vs__late_long']['status'],'UNRESOLVED_FIT_OR_SNR')
        self.assertEqual(result['late_short__vs__late_long']['status'],'UNRESOLVED_FIT_OR_SNR')
        del data['early']
        self.assertEqual(singlet_window_comparisons(data,labels,1.,n=5)['early__vs__late_short']['status'],'UNRESOLVED_FIT_OR_SNR')
        bad=fit();bad['train_loo'][0]=np.nan
        self.assertEqual(paired_window_stability(bad,fit(),1.,stratified=True)['status'],'UNRESOLVED_JACKKNIFE')

    def test_missing_control_plateau_fails_closed(self):
        with patch('dqcp_v2.report_turn8.Path.exists',return_value=False):
            r=control_window_comparisons(4,[{'label':'a'},{'label':'b'}],{'J':{'gap':1.}})
        self.assertEqual(r['half']['status'],'UNRESOLVED_MISSING_CONTROL')
        self.assertEqual(r['shallow']['status'],'UNRESOLVED_MISSING_CONTROL')


if __name__=='__main__':unittest.main()
