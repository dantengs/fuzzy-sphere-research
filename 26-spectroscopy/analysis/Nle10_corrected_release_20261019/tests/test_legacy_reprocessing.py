import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from legacy_reprocessing import checked_index,component_match,key,outside_scope_curve

class LegacyReprocessingTests(unittest.TestCase):
    def setUp(self):
        self.old=dict(N=10,sector='s0_s0',insertion='tensorG',rank=0,X_label='x',Z_label='z')
        self.new={**self.old,'namespace':'integer_KK','source_discarded_weight':0,'source_profile':'full_saved_KK_Q_sources_no_tail_drop_v1','me_1':1,'me_2':2}
    def test_exact(self):self.assertEqual(component_match(self.old,{key(self.old):self.new},{5,6,7,8,9,10})[1],'matched_exact_fullQ_component')
    def test_no_old_fallback(self):
        with self.assertRaises(ValueError):component_match(self.old,{},set(range(5,11)))
    def test_tail_rejected(self):
        self.new['source_discarded_weight']=1e-9
        with self.assertRaises(ValueError):component_match(self.old,{key(self.old):self.new},set(range(5,11)))
    def test_wrong_profile(self):
        self.new['source_profile']='legacy_clipped'
        with self.assertRaises(ValueError):component_match(self.old,{key(self.old):self.new},set(range(5,11)))
    def test_N11_excluded(self):
        self.old['N']=11
        self.assertIsNone(component_match(self.old,{},set(range(5,11)))[0])
    def test_duplicate_rejected(self):
        with self.assertRaises(ValueError):checked_index([self.old,self.old],key)
    def test_duplicate_extended_curve_size_rejected(self):
        other={**self.old,'sector':'s1_s1'}
        with self.assertRaises(ValueError):checked_index([self.old,other],lambda r:int(r['N']))
    def test_N11_only_curve_preserved_without_invented_values(self):
        r=outside_scope_curve(dict(channel_key='c',channel='channel',historical_preferred_route='T'),[11],dict(sizes=[5,6,7,8,9,10],main_sizes=[6,7,8,9,10]))
        self.assertEqual(r['status'],'historical_N11_only_outside_N_le_10_release')
        self.assertEqual(r['fit_status'],'insufficient_points');self.assertEqual(r['excluded_historical_Ns'],'11')

if __name__=='__main__':unittest.main(verbosity=2)
