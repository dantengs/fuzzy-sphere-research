import unittest, math

# Generic epistemic guardrails, independent of release code.
def paper_status(listed, transfer):
    return 'unlisted' if not listed else ('listed_verified' if transfer else 'listed_unresolved')
def primary_certified(k_saved_sq, omitted_sq, eigen_variance):
    return k_saved_sq + omitted_sq < 1e-20 and eigen_variance < 1e-20

def ols_intercept(x,y):
    xm=sum(x)/len(x); ym=sum(y)/len(y)
    b=sum((a-xm)*(c-ym) for a,c in zip(x,y))/sum((a-xm)**2 for a in x)
    return ym-b*xm

class ReviewFixtures(unittest.TestCase):
    def test_paper_positive_and_negative(self):
        self.assertEqual(paper_status(False,False),'unlisted')
        self.assertEqual(paper_status(True,True),'listed_verified')
        self.assertNotEqual(paper_status(True,False),'unlisted')
    def test_projected_kernel_positive_and_negative(self):
        self.assertTrue(primary_certified(0,0,0))
        self.assertFalse(primary_certified(0,1,0)) # truncation can hide K action
        self.assertFalse(primary_certified(0,0,1)) # non-energy eigenvector
    def test_rank_positive_and_negative(self):
        self.assertEqual(sorted([('A',1),('B',2)],key=lambda p:p[1])[0][0],'A')
        self.assertNotEqual(sorted([('A',2),('B',1)],key=lambda p:p[1])[0][0],'A')
    def test_phase_and_block_norm(self):
        self.assertEqual(abs(-2),abs(2))
        self.assertNotEqual(-2,2)
        self.assertAlmostEqual(math.hypot(3,4),math.hypot(0,5))
        self.assertNotEqual((3,4),(0,5))
    def test_paired_intercept_linearity(self):
        x=[1/n for n in range(6,11)]
        parent=[2+3*z+2*z*z for z in x]; child=[p+1+z*z for p,z in zip(parent,x)]
        self.assertAlmostEqual(ols_intercept(x,[c-p-1 for p,c in zip(parent,child)]),ols_intercept(x,child)-ols_intercept(x,parent)-1)
        self.assertGreater(abs(ols_intercept(x,child)-ols_intercept(x,parent)-1),0)
    def test_zero_fit_residual_not_zero_systematic(self):
        # Smooth finite-N deformation agrees exactly on observed sizes and differs at infinity.
        x=[1/n for n in range(5,11)]
        f=lambda t: math.prod(t-z for z in x)/math.prod(-z for z in x)
        self.assertTrue(all(f(z)==0 for z in x))
        self.assertEqual(f(0),1)

if __name__=='__main__': unittest.main(verbosity=2)
