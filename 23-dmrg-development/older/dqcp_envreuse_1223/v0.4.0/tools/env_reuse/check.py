"""Every orbital and both directions. Compare against uncompiled Block.grow."""
import json
import sys

import numpy as np

from views import Views
from spin_dmrg.channels import Model
from spin_dmrg.environment import Block, layout, partner
from spin_dmrg.env_share import Advancing
from spin_dmrg import fastenv
from test_action import spaces


def compare(left, right):
    if (left.names!=right.names or left.dims!=right.dims
            or left.mat.keys()!=right.mat.keys()):
        raise AssertionError("inconsistent channel coverage")
    err = 0.
    for key,x in left.mat.items():
        y = right.mat[key]
        delta = float(np.max(np.abs(x-y)))
        if x.shape!=y.shape or not delta<1e-10:
            raise ArithmeticError((key,delta))
        err = max(err,delta)
    return err


def support_test(n):
    """Reuse both complete incoming prefix frames, including empty tails."""
    from test_truncate import test_expansion
    from spin_dmrg.expand import restrict
    from spin_dmrg.truncate import select
    test_expansion()
    rng = np.random.default_rng(97189+n)
    x = {q:rng.normal(size=(2,2*n+q,n+q)) for q in range(3)}
    x[0][:,n:,:] = 0.
    x[0][:,:,n-1:] = 0.
    x[1][:,2:,:] *= 1e-15
    y = {q:rng.normal(size=a.shape) for q,a in x.items()}
    y[3] = rng.normal(size=(2,3,5))  # residual-only sector
    worst = 0.
    for residual in (y,{q:np.zeros_like(a) for q,a in x.items()}):
        for extra in (1,2*n,1000):
            pair = {}
            for right in (True,False):
                opt = dict(tol=1e-12,right=right)
                frames,info = select(x,1000,**opt)
                for a in frames.values():
                    a.flags.writeable = False
                opt.update(residual=residual,extra=extra)
                cap = info["used"]+extra
                ref,diagnostic = select(x,cap,**opt)
                test,actual = select(x,cap,_incoming=frames,_joint_right=pair.get(True),**opt)
                pair[right] = test
                if not right:
                    joint = sum(np.einsum("ijk,ijk->i",a,a) for a in
                                restrict(residual,ref,pair[True]).values())
                    worst = max(worst,float(np.max(abs(actual.pop("joint_weight")-joint))))
                if list(ref)!=list(test) or actual.keys()!=diagnostic.keys():
                    raise AssertionError("lost a support label or diagnostic")
                for q in ref:
                    np.testing.assert_array_equal(ref[q],test[q])
                for key in diagnostic:
                    worst = max(worst,float(np.max(abs(np.asarray(actual[key])-diagnostic[key]))))
                with np.testing.assert_raises(ValueError):
                    select(x,cap+1,_incoming=frames,**opt)
    if not worst<1e-11:
        raise ArithmeticError("support diagnostics changed")
    print("SUPPORT",json.dumps(dict(N=n,frames_identical=True,max_error=worst)),flush=True)


def local_test(n,g):
    """For every cut check the exact ordered action with either side partial."""
    from spin_dmrg.action import paths as factors
    model = Model(n,g,8.)
    expected = spaces(n)
    rng = np.random.default_rng(4523+n)
    batch = Views()
    pairs = []
    removed = 0
    for rev in (False,True):
        parent = Block()
        history = {}
        for site in (range(n-1,0,-1) if rev else range(n-1)):
            k = site+int(not rev)
            wanted = {partner(q,n) for q in expected[k]} if rev else expected[k]
            paths,dims = layout(parent.dims,site,n,wanted)
            args = model,site,rev,paths,dims
            frames = {q:np.linalg.qr(rng.normal(size=(d,min(d,3))))[0] for q,d in dims.items()}
            for w in (None,frames):
                full = batch.grow(parent,*args,frames=w)
                half = batch.grow(parent,*args,frames=w,local_only=True)
                if (full.dims!=half.dims or full.names!=half.names
                        or not half.mat.keys()<=full.mat.keys()):
                    raise AssertionError("local block layout")
                for key,value in half.mat.items():
                    np.testing.assert_array_equal(full.mat[key],value)
                removed += len(full.mat)-len(half.mat)
                with np.testing.assert_raises(ValueError):
                    half.project({})
                with np.testing.assert_raises(ValueError):
                    batch.grow(half,*args)
                with np.testing.assert_raises(ValueError):
                    batch.grow(parent,*args,inputs=frames,local_only=True)
                history[k,w is None] = full,half
            parent = full
        pairs.append(history)
    count = 0
    for key,(l,lo) in pairs[0].items():
        k,_ = key
        r,ro = pairs[1][key]
        original = list(factors(model,k,l,r,l.dims))
        for left,right in ((lo,r),(l,ro),(lo,ro)):
            candidate = list(factors(model,k,left,right,l.dims))
            if len(candidate)!=len(original):
                raise AssertionError("lost action path")
            for ref,test in zip(original,candidate):
                if ref[:2]!=test[:2]:
                    raise AssertionError("path order")
                for a,b in zip(ref[2:],test[2:]):
                    if (a is None)!=(b is None):
                        raise AssertionError("identity factor")
                    if a is not None:
                        np.testing.assert_array_equal(a,b)
            with np.testing.assert_raises(ValueError):
                next(factors(model,k,left,right,l.dims,rect=True))
            count += len(candidate)
    if not count or not removed:
        raise ArithmeticError("local case was not exercised")
    print("LOCAL",json.dumps(dict(N=n,g=g,paths=count,removed=removed)),flush=True)


def check(n,g):
    if n not in (4,6):
        raise ValueError(n)
    a,h = Model(n,g,8.),Model(n,g,0.)
    fastenv.pair_tables(a,h)
    share = Advancing(a,h)
    expected = spaces(n)
    batch = Views()
    rng = np.random.default_rng(67324+n)
    worst = 0.
    poisoned = 0
    for reverse in (False,True):
        aa,hh,ref = Block(),Block(),Block()
        distrust = set()
        control = None
        for i in (range(n-1,0,-1) if reverse else range(n-1)):
            k = i+int(not reverse)
            wanted = {partner(q,n) for q in expected[k]} if reverse else expected[k]
            paths,dims = layout(ref.dims,i,n,wanted)
            args = i,reverse,paths,dims
            frames,small,basis = {},{},{}
            for q,d in dims.items():
                u = np.linalg.qr(rng.normal(size=(d,min(d,5))))[0]
                w = u @ np.linalg.qr(rng.normal(size=(u.shape[1],min(3,d))))[0]
                frames[q],small[q],basis[q] = w,u.T@w,u
            ref = ref.grow(h,*args).project(frames)
            aa = batch.grow(aa,a,*args,frames=basis).project(small)
            inp = hh,h,*args
            hh = share.advance(batch.grow,inp,frames,basis,small,aa)
            worst = max(worst,compare(hh,ref))
            if (0,0) in share.transfers(i,reverse):
                raise AssertionError("internal Hamiltonian marked common")
            if not all(m is aa.mat[key] and not m.flags.writeable
                       for key,m in hh.mat.items() if key in aa.mat and np.shares_memory(m,aa.mat[key])):
                raise AssertionError("mutable alias")
            # Force a broken local frame, then follow its charge paths one
            # step further. Inject wrong values into the suspect auxiliary
            # rows and columns: every one must be rebuilt from physical data.
            bad = dict(small)
            if k==n//2:
                q = next(q for q,p in hh.mat if hh.mat[q,p] is aa.mat.get((q,p)))
                bad[q] = 0*small[q]
                distrust = {q}
                control = inp[0]
            elif distrust:
                distrust = {q for q in frames if {p for p,_,_ in paths[q]} & distrust}
            if distrust:
                damaged = Block(aa.dims,aa.names,dict(aa.mat))
                for key,m in aa.mat.items():
                    if distrust.intersection(key):
                        damaged.mat[key] = np.full_like(m,77.)
                        poisoned += m.size
                control = share.advance(batch.grow,(control,h,*args),frames,basis,bad,damaged)
                if control.direct_labels!=distrust:
                    raise AssertionError("bad-parent closure")
                worst = max(worst,compare(control,ref))
    tables = sum(fastenv._CACHE[m].hits for m in (a,h))
    if (not tables or share.local_labels!=2 or not share.inherited_labels
            or not poisoned or not share.shared_bytes or not batch.tiles):
        raise AssertionError("incomplete exercise")
    print("ORACLE",json.dumps(dict(N=n,g=g,max_error=worst,shared=share.shared_bytes,
          tables=tables,fallback=share.fallbacks,tiles=batch.tiles,cuts=2*(n-1),
          poisoned=poisoned,inherited=share.inherited_labels)),flush=True)


if __name__=="__main__":
    from test_fastenv import check as reference
    support_test(int(sys.argv[1]))
    for penalty in (0.,8.):
        rows = reference(int(sys.argv[1]),penalty,Views().grow,project=True)["rows"]
        print("FRAMES",penalty,max(r["fused_err"] for r in rows),
              max(r["rect_err"] for r in rows),flush=True)
    for coupling in (.957361,2.):
        check(int(sys.argv[1]),coupling)
        local_test(int(sys.argv[1]),coupling)
