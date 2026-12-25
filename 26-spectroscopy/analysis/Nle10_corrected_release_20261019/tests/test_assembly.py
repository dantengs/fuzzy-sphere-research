import sys,unittest
from pathlib import Path
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from assemble_results import preferred_routes

def row(route,**changes):
    return dict(namespace='integer_KK',channel_key='c',fit_status='ok',main_window_complete=True,common_all_sizes=True,
        physical_publication_allowed=True,route=route,directed_route_key=route,lambda_3j_inf=0.,**changes)

class AssemblyTests(unittest.TestCase):
    def test_route_priority_and_zero(self):
        d=preferred_routes(pd.DataFrame([row('S'),row('phi'),row('T')]))
        self.assertEqual(d.iloc[0].route,'phi');self.assertEqual(d.iloc[0].lambda_3j_inf,0)
    def test_namespaces_not_merged(self):
        a=row('phi');b={**a,'namespace':'half_projected_local'}
        self.assertEqual(len(preferred_routes(pd.DataFrame([a,b]))),2)
    def test_complete_fit_over_failed(self):
        a=row('phi');a['fit_status']='insufficient_points'
        self.assertEqual(preferred_routes(pd.DataFrame([a,row('T')])).iloc[0].route,'T')
    def test_diagnostic_flag_preserved(self):
        a=row('T');a['physical_publication_allowed']=False
        self.assertFalse(preferred_routes(pd.DataFrame([a])).iloc[0].physical_publication_allowed)

if __name__=='__main__':unittest.main(verbosity=2)
