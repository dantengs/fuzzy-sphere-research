"""Plateau-sensitive, explicitly selected singlet GEVP tests."""
import unittest
import numpy as np
from dqcp_v2 import validate_ed,analysis,report_final

class SubspaceTests(unittest.TestCase):
    def test_integrated_gate_can_pass_and_missing_controls_fail(self):
        fit={'status':'CONDITIONAL','value':2.,'se':.001}
        summary={'fits':{k:fit for k in ('phi_perp','current_J','tensor_T')},
          'equal':{'energy':{'value':2.,'se':.001},'m2':{'value':1.,'se':.001}},
          'drift':{'energy':{'z':0.},'m2':{'z':0.}},'reweight_ess_fraction':.99,
          'autocorrelation':{'energy':{'status':'CONDITIONAL'},'m2':{'status':'CONDITIONAL'}},
          'descendant_gls':{'status':'CONDITIONAL_PASS'}}
        point={'N':5,'summary':summary,'fit_window':(.1,.3),'training_t0':.01,'training_td':.05,
          'main_subspace':{'gevp':fit},'plateau_gate':{'status':'CONDITIONAL_PASS'},
          'ed_curve_gate':{'status':'CONDITIONAL_PASS'},'high_precision':{'status':'EMPIRICALLY_VERIFIED_HIGH_PREC'},
          'bridge_high_precision':{'status':'EMPIRICALLY_VERIFIED_HIGH_PREC'},
          'ed_main_subspace':{'status':'AVAILABLE_EXACT_FINITE_THETA','times':[.1,.2,.3,.4],
                              'effective_gaps':[2.,2.,2.]}}
        primary={'gevp':{'E_S':2.,'se':.001},'gevp_plateau':{'status':'CONDITIONAL_PASS'},'gevp_snr':{'status':'CONDITIONAL_PASS'}}
        ed={k:{'gap':2.} for k in ('phi','J','T','S')}
        self.assertEqual(report_final.summary_gate(point,ed,primary,point,point)['status'],'PASS')
        self.assertEqual(report_final.summary_gate(point,ed,primary,None,point)['status'],'UNRESOLVED_REQUIRED_GATES')

    def test_signal_gate_rejects_low_snr(self):
        t=np.arange(6)*.1;curve=np.ones(6);offset=np.linspace(-.01,.01,8)
        good=np.stack([curve+a for a in offset]);bad=np.stack([curve+100*a for a in offset])
        self.assertEqual(analysis.signal_to_noise_gate(t,curve,good,(.1,.5))['status'],'CONDITIONAL_PASS')
        self.assertEqual(analysis.signal_to_noise_gate(t,curve,bad,(.1,.5))['status'],'UNRESOLVED_SIGNAL_TO_NOISE')

    def test_constant_pedestal_and_heldout_subspace(self):
        dt=.1;times=np.arange(11)*dt;pairs=tuple((0,i) for i in range(len(times)))
        matrices=np.array([np.diag([np.exp(-.05*t),2*np.exp(-7*t),np.exp(-10*t)]) for t in times])
        chains=np.stack([matrices*(1+.01*i) for i in range(8)])
        b={'weight_numerator':np.ones(8),'one_numerator':np.zeros((8,11,3)),
           'late_one_numerator':np.zeros((8,11,3)),'two_numerator':chains}
        blocks={x:b for x in ('B1','B2','B3')};kw=dict(fit_window=(.4,.8),operator_index=2,
            training_chain_ids=(0,1,2,3),gevp_times=(.2,.3),include_diff=True)
        full=validate_ed.singlet_diagnostics(blocks,tuple(range(8)),pairs,dt,gevp_indices=(0,1,2),**kw)
        main=validate_ed.singlet_diagnostics(blocks,tuple(range(8)),pairs,dt,gevp_indices=(1,2),required_gevp_rank=2,**kw)
        self.assertEqual(full['gevp']['status'],'CONDITIONAL');self.assertAlmostEqual(full['gevp']['value'],.05,places=10)
        self.assertEqual(main['gevp']['status'],'CONDITIONAL');self.assertAlmostEqual(main['gevp']['value'],7.,places=10)
        self.assertEqual(main['gevp_diff_diagnostic']['status'],'CONDITIONAL');self.assertAlmostEqual(main['gevp_diff_diagnostic']['value'],7.,places=10)
        self.assertEqual(main['gevp']['model']['rank'],2)

    def test_rank_gate_refuses_truncated_subspace(self):
        dt=.1;times=np.arange(11)*dt;pairs=tuple((0,i) for i in range(len(times)))
        matrices=np.array([np.diag([1.,np.exp(-t),0.]) for t in times]);chains=np.stack([matrices*(1+.01*i) for i in range(8)])
        b={'weight_numerator':np.ones(8),'one_numerator':np.zeros((8,11,3)),
           'late_one_numerator':np.zeros((8,11,3)),'two_numerator':chains}
        r=validate_ed.singlet_diagnostics({x:b for x in ('B1','B2','B3')},tuple(range(8)),pairs,dt,
            fit_window=(.4,.8),operator_index=1,training_chain_ids=(0,1,2,3),gevp_times=(.2,.3),
            gevp_indices=(1,2),required_gevp_rank=2)
        self.assertEqual(r['gevp']['status'],'UNRESOLVED_GEVP_OR_JACKKNIFE')

if __name__=='__main__':unittest.main()
