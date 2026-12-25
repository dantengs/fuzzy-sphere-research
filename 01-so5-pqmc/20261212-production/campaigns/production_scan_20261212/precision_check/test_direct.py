"""Small deterministic algebra check for the independent reference path."""
import sys
import unittest
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'dqcp_standalone/reference'))
sys.path.insert(0,str(ROOT/'dqcp_standalone'))
from dqcp_v2.propagator import QuadratureStrang2
from dqcp_v2.model import trial_frames
from dqcp_v2.high_precision import mpmath_layers_from_fields,_eval_mpmath
from spot_check import serial_result,compare
import mpmath as mp

class DirectTest(unittest.TestCase):
    def test_n3_g3_against_numpy_direct(self):
        p=QuadratureStrang2(3,3.,.04,backend='numpy')
        fields=np.random.default_rng(770).normal(size=(2,p.n_fields))
        trial=trial_frames(3)[0]
        ref=[]
        for precision in (30,50):
            mat=mpmath_layers_from_fields(fields,p,dps=precision)
            ref.append(serial_result(_eval_mpmath(mat,trial,1,2,precision),mp))
        layers=p.layer(fields);r=layers[0]@trial;l=trial;u=layers[1]
        ov=l.conj().T@u@r;h=r@np.linalg.inv(ov)@l.conj().T
        d1=h@u;d2=u@h;g=u-d2@u
        with mp.workdps(70):
            for name,value in (('density_t1',d1),('density_t2',d2),('G_t2_t1',g),('H_t1_t2',h)):
                self.assertLess(float(compare(ref[1][name],value,mp)['max_abs']),2e-11)
                self.assertLess(float(compare(ref[1][name],ref[0][name],mp)['max_abs']),2e-25)
            self.assertLess(abs(float(ref[1]['log_weight'])-2*np.linalg.slogdet(ov)[1]),2e-11)

if __name__=='__main__':unittest.main()
