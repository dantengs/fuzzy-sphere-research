"""Exhaustively check the table-precision sensitivity for the 12 fixed-power fits."""
import csv
from pathlib import Path
from itertools import product
import numpy as np
home=Path(__file__).resolve().parent
N,g,y=np.loadtxt(home/'table6.csv',delimiter=',',skiprows=1).T
ncheck=0
with (home/'fits.csv').open(encoding='utf8') as file:
    for row in csv.DictReader(file):
        n0=int(row['Nmin'])
        t=N>=n0
        z=(n0/N[t])**float(row['p'])
        D,a,b=[float(row[k]) for k in ['D','a','b']]
        pred=D+a*z+b*z**2
        if n0==9 and (b!=0 or row['model']=='free_power'):
            np.testing.assert_array_equal(np.round(pred,3),y[t])
            print('table precision match',row['model'],D,max(abs(pred-y[t])))
        if not row['max_rounding_shift_D']: continue
        M=np.vander(z,2+(b!=0),increasing=True)
        points=y[t]+.0005*np.array(list(product([-1,1],repeat=t.sum())))
        vals=np.linalg.lstsq(M,points.T,rcond=None)[0][0]
        radius=float(row['max_rounding_shift_D'])
        np.testing.assert_allclose([min(vals),max(vals)],[D-radius,D+radius],atol=1e-11,rtol=0)
        ncheck+=len(vals)
assert ncheck==1344
print('verified',ncheck,'rounding corners')
