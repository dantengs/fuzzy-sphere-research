"""Regression checks for the optional physics stop and six-sweep diagnostic."""
from pathlib import Path
import sys
import unittest

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent),str(HERE.parents[2]/"v0.3.0")]
sys.path[:0]=[str(HERE.parent/p) for p in ("cal14","fastg","physics_jt","calibration")]
from solve14 import choose
from confirm import LADDERS,TASKS,start
from plans import supported


def sample(m,step):
    return dict(g=.86,M=m,sweeps=step,stable=step>2,drift=0. if step>2 else None,
                energy=[1.,2.],L2=[0.,0.],C2=[0.,0.],slope=[1.,1.])


class Test(unittest.TestCase):
    def test_unchanged_default(self):
        p=dict(N=10,caps=dict(pair=[3000]))
        x=sample(3000,4)
        x["L2"]=[.02018,.1]
        self.assertEqual(choose(p,"pair",x),"finish")
        p["spectral_gate"]=True
        self.assertEqual(choose(p,"pair",x,[sample(3000,2)]),"repeat")
        self.assertEqual(choose(p,"pair",dict(x,sweeps=6),[sample(3000,2),x]),"unresolved")
        self.assertEqual(choose(p,"pair",sample(3000,4),[sample(3000,2)]),"finish")
        with self.assertRaises(ValueError):
            choose(p,"pair",dict(x,energy=[2.,1.]),[sample(3000,2)])

    def test_not_a_second_noisy_return(self):
        p=dict(N=10,spectral_gate=True,caps=dict(stress=[6000]))
        y=dict(g=.86,M=6000,sweeps=2,energy=[3.],slope=[1.],L2=[6.],C2=[0.],aux=3.,noise=[1e-5,1e-6])
        z=dict(y,sweeps=4,noise=[0.,0.])
        self.assertEqual(choose(p,"stress",z,[y]),"repeat")
        self.assertEqual(choose(p,"stress",dict(z,sweeps=6),[y,z]),"finish")
        with self.assertRaises(ValueError):
            choose(p,"stress",dict(z,aux=4.),[y])

    def test_only_explicit_sizes_and_names(self):
        for n in TASKS:
            self.assertEqual(start(n,"cold"),(TASKS[n][1],1410714+n))
            self.assertTrue(supported("cold",n))
        for n in (8,10):
            self.assertFalse(supported("mid",n))
        self.assertFalse(supported("cold",16))
        self.assertTrue(supported("mid",14))
        with self.assertRaises(ValueError):
            start(10,"typo")

    def test_fixed_and_raised(self):
        for n in TASKS:
            fixed,raised,rb,fb=[start(n,k) for k in LADDERS]
            self.assertEqual((fixed[1],fb[1]),(raised[1],rb[1]))
            self.assertNotEqual(fixed[1],fb[1])
            self.assertEqual(fixed[0],raised[0][1:])
            for caps,_ in (fixed,raised):
                p=dict(N=n,ladder_test=True,spectral_gate=True,parent=None,caps=dict(pair=caps))
                x=sample(caps[0],2)
                y=sample(caps[-1],4 if len(caps)==1 else 2)
                z=sample(caps[-1],y["sweeps"]+2)
                self.assertEqual(choose(p,"pair",x),"repeat" if len(caps)==1 else "raise")
                self.assertEqual(choose(p,"pair",y,[x]),"repeat")
                self.assertEqual(choose(p,"pair",z,[x,y]),"finish")
                self.assertEqual(choose(p,"pair",dict(z,L2=[0.,.01]),[x,y]),"unresolved")


if __name__=="__main__":
    unittest.main()
