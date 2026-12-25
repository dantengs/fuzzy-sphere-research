"""Independent algebra checks plus actual low-N and accepted-N12 matrix regressions."""
import copy,hashlib,json,math,shutil,unittest,uuid
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from primary_analysis import Analysis,GSTAR
HERE=Path(__file__).resolve().parent
OLD=HERE.parents[1]/'n12_gstar_20261008/code/post_tests'
INPUT=HERE.parent/'inputs'

def add(a,b):
    c=dict(a)
    for m,v in b.items():c[m]=c.get(m,F(0))+v
    return {m:v for m,v in c.items() if v}
def derivative(p,i):
    q={}
    for m,v in p.items():
        if m[i]:
            n=list(m);n[i]-=1;q[tuple(n)]=v*m[i]
    return q
def mulx(p,i):
    q={}
    for m,v in p.items():n=list(m);n[i]+=1;q[tuple(n)]=v
    return q
def lower(p,i,delta):
    # K_i=2(Delta+p.d/dp)d_i-p_i d^2, represented by exact polynomials.
    out={}
    for m,v in derivative(p,i).items():out[m]=2*(delta+sum(m))*v
    lap={}
    for j in range(3):lap=add(lap,derivative(derivative(p,j),j))
    return add(out,{m:-v for m,v in mulx(lap,i).items()})
def inner(a,b,delta):
    result=F(0)
    for powers,v in a.items():
        q=dict(b)
        for i,n in enumerate(powers):
            for _ in range(n):q=lower(q,i,delta)
        result+=v*q.get((0,0,0),F(0))
    return result

class Algebra(unittest.TestCase):
    def test_three_dimensional_ward_and_scalar_level_two(self):
        d=F(14,5);one={(0,0,0):F(1)};p1=mulx(one,0);p2={}
        for i in range(3):p2=add(p2,mulx(mulx(one,i),i))
        self.assertEqual(inner(p2,p2,d),24*d*(d-F(1,2)))
        down=sum(inner(lower(p2,i,d),lower(p2,i,d),d) for i in range(3))/inner(p2,p2,d)
        self.assertEqual(down,4*(d-F(1,2)))
        for p,level in ((one,0),(p1,1),(p2,2)):
            up=sum(inner(mulx(p,i),mulx(p,i),d) for i in range(3))
            low=sum(inner(lower(p,i,d),lower(p,i,d),d) for i in range(3))
            self.assertEqual((up-low)/inner(p,p,d),6*(d+level))
        self.assertAlmostEqual(3*(math.sqrt(float(down)/3))**2,float(down))

class ActualData(unittest.TestCase):
    def old(self,n):return Analysis(OLD/f'N{n}_final_v2_post',OLD/f'N{n}_final_v2_current',n,.95,OLD/f'audit_n{n}_complete.json')
    def test_N4_N6_real_exports_and_no_input_mutation(self):
        for n in (4,6):
            a=self.old(n);before=[e['M'].copy() for e in a.edges]
            rows,_=a.raw();modes,_=a.modes();a.perturbations()
            self.assertEqual(a.original_source_count,39 if n==4 else 40)
            self.assertEqual(sum(r['threshold']==.25 for r in modes),18)
            for b,e in zip(before,a.edges):self.assertTrue(np.array_equal(b,e['M']))
            self.assertTrue(all(r['raw_K2'] is None or r['raw_K2']>=0 for r in rows))
    def test_N12_reverse_inferred_scalar_evidence(self):
        a=Analysis(INPUT/'full_post',INPUT/'current_kk',12,GSTAR,INPUT/'complete_independent_audit.json')
        rows,links=a.raw();chains={r['state']:r for r in a.scalar_chains(rows,links)}
        self.assertAlmostEqual(chains['s0_s0_L0_i12']['raw_K2'],8.989444742912884,places=8)
        self.assertAlmostEqual(chains['s0_s0_L0_i12']['level2_K2_ratio'],.9704299563105385,places=8)
        self.assertLess(chains['s0_s0_L0_i14']['raw_K2'],1e-20)
        self.assertFalse(chains['s0_s0_L0_i20']['lowering_complete'])
        self.assertEqual(sum(len(c['E']) for c in a.catalog.values()),177)
        with self.assertRaises(ValueError):Analysis(INPUT/'full_post',INPUT/'current_kk',12,.9753477137817606,INPUT/'complete_independent_audit.json')
    def test_actual_N6_extended_and_postverification_mutation_rejection(self):
        extended=HERE.parent/'ope/tests/N6';a=self.old(6);a.extend(extended)
        rows,links=a.raw();joined=a.annotated_ope(rows,a.scalar_chains(rows,links))
        self.assertTrue(any(r['C2']=='0' and int(r['state_key'].rsplit(':',1)[1])>10 for r in joined))
        out=HERE/'test_receipts'/uuid.uuid4().hex;shutil.copytree(extended,out)
        file=out/'phi_phi_scalar_tower.csv';file.write_bytes(file.read_bytes()+b'\n')
        with self.assertRaises(ValueError):self.old(6).extend(out)

if __name__=='__main__':unittest.main(verbosity=2)
