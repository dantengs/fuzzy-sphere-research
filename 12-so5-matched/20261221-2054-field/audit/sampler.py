"""Replay two complete sweeps per selected measurement using numpy PCG64, dense matrix
exponentials and batched unpivoted QR with fresh log determinants."""
import numpy as np
from hashlib import sha256
from math import sqrt
from validation.path import bridges,layers
from frontend.rng import words

def logwt(batch):
    a=batch+np.log([1.,.125,.125])
    return np.logaddexp.reduce(a)

def qr(b,v,scale):
    q,r=np.linalg.qr(b@v)
    return q,scale+2*np.linalg.slogdet(r)[1]

def paths(x):
    B=layers(5,1.,.04,x)
    b=np.broadcast_to(B[:,None],(200,3,10,10)).copy()
    b[99]=np.array(bridges(5,.9))@B[99]
    return b

def initial():
    return np.broadcast_to(np.eye(10)[:,::2],(3,10,5)),np.zeros(3)

def log_prob(b):
    f=initial()
    for p in b:f=qr(p,*f)
    logs=f[1]+2*np.linalg.slogdet(f[0][:,::2])[1]
    return logwt(logs),np.exp(logs[0]-logwt(logs))

def sweep(data,x,i):
    state=np.random.PCG64(0)
    a,b,c,d=map(int,data["rng_words"][i-1])
    info=state.state;info["state"]=dict(state=a+(b<<64),inc=c+(d<<64))
    state.state=info; rng=np.random.Generator(state)
    h=data["slice_steps"][i-1]; g=data["collective_step"][i-1]
    y=np.empty_like(x)
    u=np.empty(len(x))
    for t in range(len(x)):
        y[t]=sqrt(1-h*h)*x[t]+h*rng.standard_normal(x.shape[1])
        u[t]=np.log(rng.random())
    old=paths(x);new=paths(y)
    past=initial();future=[initial()]
    for bt in old[::-1]:future.append(qr(bt.conj().swapaxes(-1,-2),*future[-1]))
    end=old.copy(); signs=[]; slack=[]
    for t in range(len(x)):
        q,s=future[-2-t]
        def score(bt):
            v,z=qr(bt,*past)
            return logwt(z+s+2*np.linalg.slogdet(q.conj().swapaxes(-1,-2)@v)[1]),(v,z)
        o,keep=score(old[t]);p,proposal=score(new[t])
        take=(u[t]<p-o)
        slack.append(abs(p-o-u[t])); signs.append(take)
        if take:
            x[t]=y[t];end[t]=new[t];past=proposal
        else:past=keep
    if not np.array_equal(signs,data["accepted"][i]):raise RuntimeError("wrong Metropolis decisions")
    inv=1/sqrt(len(x))
    z=sum(x)*inv
    move=((sqrt(1-g*g)*z+g*rng.standard_normal(x.shape[1]))-z)*inv
    newfield=x+move
    oldprob,_=log_prob(end)
    newprob,_=log_prob(paths(newfield))
    u=np.log(rng.random())
    jump=u<newprob-oldprob
    if int(jump)!=data["collective_accept"][i] or not np.array_equal(words(state.state),data["rng_words"][i]):
        raise RuntimeError("collective or generator mismatch")
    x=newfield if jump else x
    err=abs((newprob if jump else oldprob)-data["target"][i])
    return x,min(min(slack),abs(newprob-oldprob-u)),err

def verify(data,x,idx,expect):
    if idx<1:return {}
    stats=[]
    for i in [1024+idx*2,1025+idx*2]:
        x,margin,err=sweep(data,x,i)
        stats.append((margin,err))
    if not np.array_equal(x,expect):raise RuntimeError("field reconstruction")
    return dict(local_decisions=400,jumps=2,min_margin=min(a for a,b in stats),target_err=max(b for a,b in stats))
