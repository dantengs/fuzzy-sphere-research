"""Stream the last two AB validation sites by sector, then by shared middle channel.

Specialization of fsdmrg.verify_reduced._advance/_products/_join to one
singlet, one real scalar MPO and no particle-hole transform. The row basis
at either last site is the identity: no final-site QR or rank truncation.
"""
from collections import defaultdict
import numpy as np

from fsdmrg import verify_reduced as qr
from fsdmrg.verify_state import _label


def _side(state, target, mpo, reverse, *, assemble=None, cut=None):
    n = len(state)
    if cut is None:
        cut = n//2
    if not 1 <= cut < n:
        raise ValueError("both validation chains must have a terminal site")
    last = cut if reverse else cut-1
    q0 = target if reverse else qr._ZERO
    env = {(b,0,q0,0): {q0:np.ones((1,1))} for b in (0,1)}
    for i in (range(n-1,last,-1) if reverse else range(last)):
        opts = {} if assemble is None else {"assemble": assemble}
        env = qr._advance(env,[state],i,reverse,qr._op_blocks(mpo,i),False,None,
                          skip_wide=True,**opts)
    # Index the remaining contractions, retaining only references to the
    # preceding isometries. Matching virtual channels must interfere.
    site = state[last]
    z = qr._ZERO
    identity = ((0,0,z,z,x,x,z,1.) for x in site)
    groups = defaultdict(lambda:defaultdict(list))
    for branch,edges in enumerate((identity,qr._op_blocks(mpo,last))):
        for l,r,b,d,x,v,y,f in edges:
            for a,c,A in site.get(x,()):
                src,dst = (a,l),(c,r)
                if reverse:
                    src,dst = dst,src
                for before,R in env.get((branch,0,*src),{}).items():
                    for after in (qr._couple(a,b) if reverse else qr._couple(c,d)):
                        u,w = (after,before) if reverse else (before,after)
                        if w not in qr._couple(u,v):
                            continue
                        weight = f*qr._factor(a,x,c,b,y,d,u,v,w) if branch else 1.
                        if weight:
                            groups[after][(branch,*dst)].append(((before,v[0]),R,A,weight))
    return groups


def _rows(side, keys):
    offsets, h = {}, 0
    for k in keys:
        for row,R,_,_ in side[k]:
            if row not in offsets:
                offsets[row] = slice(h,h+R.shape[0])
                h += R.shape[0]
    return offsets,h


def _batches(keys, left, limit):
    group, width = [], 0
    for k in keys:
        d = left[k][0][2].shape[1]
        if width and width+d>limit:
            yield group,width
            group,width = [],0
        group.append((k,slice(width,width+d)))
        width += d
    if group:
        yield group,width


def _form(side, offsets, h, group, width, reverse):
    out = np.zeros((h,width))
    for k,col in group:
        for row,R,A,w in side[k]:
            out[offsets[row],col] += w * (R @ (A.T if reverse else A))
    return out


def _append(acc,left,right):
    keys = [k for k in left if k in right]
    if not keys:
        return acc
    rows,h = _rows(left,keys)
    cols,w = _rows(right,keys)
    # Keep ~16 MiB of paired columns and ~64 MiB of output tiles.
    limit = max(1,(1<<21)//(h+w))
    tile = max(1,(1<<21)//w)
    for i in range(0,h,tile):
        t = min(h-i,tile)
        joined = np.zeros((2,t,w))
        for b in (0,1):
            for group,width in _batches((k for k in keys if k[0]==b),left,limit):
                L = _form(left,rows,h,group,width,False)
                R = _form(right,cols,w,group,width,True)
                joined[b] += L[i:i+t] @ R.T
                del L,R
        acc = np.linalg.qr(np.vstack((acc,joined.reshape(2,-1).T)),mode='r')
    return acc


def columns(states,target,mpo,*,skip_wide=True):
    if (len(states)!=1 or len(states[0])!=mpo.n_sites or len(states[0])%2
            or target!=(mpo.n_sites,0,0,0) or _label(mpo.op.q_label)!=qr._ZERO
            or not skip_wide):
        raise ValueError('expected a single real half-filled scalar and a scalar MPO')
    a,b = (_side(states[0],target,mpo,rev) for rev in (False,True))
    acc = np.empty((0,2))
    while a:
        q,left = a.popitem()
        if q in b:
            acc = _append(acc,left,b.pop(q))
    x,y = acc[:,:1],acc[:,1:]
    return x,y+float(mpo.const_e)*x
