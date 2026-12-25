"""Independent public route-error aggregation policy: distinct insertions only."""
import math,unittest,json,io
from pathlib import Path

def finite(x):
    try:return math.isfinite(float(x))
    except (TypeError,ValueError):return False

def aggregate(pairs,route_key):
    cross=[];reverse=[]
    for p in pairs:
        if route_key not in (p['route_A'],p['route_B']) or not finite(p['difference']):continue
        dest=cross if p['insertion_A']!=p['insertion_B'] else reverse
        dest.append(float(p['difference']))
    return (max(cross) if cross else None,max(reverse) if reverse else None)

class AggregationTests(unittest.TestCase):
    def test_reverse_only_is_not_independent_insertion(self):
        p=dict(route_A='Ta',route_B='Tb',insertion_A='T',insertion_B='T',difference=0)
        self.assertEqual(aggregate([p],'Ta'),(None,0))
    def test_cross_route_not_diluted_or_replaced(self):
        ps=[dict(route_A='Ta',route_B='Tb',insertion_A='T',insertion_B='T',difference=10),dict(route_A='Ta',route_B='S',insertion_A='T',insertion_B='S',difference=.3)]
        self.assertEqual(aggregate(ps,'Ta'),(.3,10))
    def test_missing_comparable_insertion_stays_blank(self):
        p=dict(route_A='T',route_B='S',insertion_A='T',insertion_B='S',difference=float('nan'))
        self.assertEqual(aggregate([p],'T'),(None,None))
    def test_real_cross_zero_remains_zero(self):
        p=dict(route_A='T',route_B='S',insertion_A='T',insertion_B='S',difference=0)
        self.assertEqual(aggregate([p],'T'),(0,None))
    def test_route_membership(self):
        p=dict(route_A='T',route_B='S',insertion_A='T',insertion_B='S',difference=.3)
        self.assertEqual(aggregate([p],'phi'),(None,None))

def fixtures():
    buf=io.StringIO();r=unittest.TextTestRunner(stream=buf,verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(AggregationTests));print(buf.getvalue())
    dest=Path(__file__).parent/'route_aggregation_fixture_receipt.json'
    dest.write_text(json.dumps(dict(tests=r.testsRun,failures=len(r.failures),errors=len(r.errors),passed=r.wasSuccessful()),indent=2),encoding='utf8')
    if not r.wasSuccessful():raise SystemExit(1)

if __name__=='__main__':fixtures()
