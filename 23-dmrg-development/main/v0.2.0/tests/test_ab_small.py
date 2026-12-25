"""SU(2)_A x SU(2)_B block2 prototype vs Fock ED (N=4)."""
import os, sys, time
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from fsdmrg import model as M, ed, ab  # noqa

nm = int(sys.argv[1]) if len(sys.argv) > 1 else 4
g = 0.9
H = M.hamiltonian(nm, g)
SA2 = M.su2_segment_square(nm, (0, 2)); SB2 = M.su2_segment_square(nm, (1, 3))
parts, rep = ab.decompose(H, nm, "H")
print(rep)
for (ta, tb, lz2) in [(0, 0, 0), (1, 1, 0), (2, 2, 0), (2, 0, 2), (0, 0, 4)]:
    # ED reference: lowest state in sector with exactly sA=ta/2, sB=tb/2
    st = ed.sector_states(nm, (2 * nm, lz2, ta, tb))
    Hm, A, B = ed.matrix(H, st), ed.matrix(SA2, st), ed.matrix(SB2, st)
    sa = ta / 2 * (ta / 2 + 1); sb = tb / 2 * (tb / 2 + 1)
    import scipy.sparse as sps
    I = sps.eye(st.size)
    Hp = Hm + 7.0 * ((A - sa * I) @ (A - sa * I)) + 7.0 * ((B - sb * I) @ (B - sb * I))
    e, v = ed.lowest(Hp.tocsr(), 1)
    x = v[:, 0]
    eref = x @ Hm @ x
    for pair_sign in (0,):
        d = ab.make_driver(nm, ta, tb, lz2, scratch=f"/tmp/dmrg-example/ab/s{ta}{tb}{lz2}", n_threads=2)
        mpo, rp = ab.build_mpo(d, H, name="H", return_report=True); print(rp)
        ket = d.get_random_mps(tag="KET", bond_dim=200, nroots=1)
        E = d.dmrg(mpo, ket, n_sweeps=12, bond_dims=[200] * 12, noises=[1e-5] * 4 + [0] * 8, thrds=[1e-10] * 12, iprint=0)
        print(f"sector 2sA={ta} 2sB={tb} 2Lz={lz2}: DMRG {E:.10f}  ED {eref:.10f}  diff {E - eref:+.2e}  (pair_sign {pair_sign})")
