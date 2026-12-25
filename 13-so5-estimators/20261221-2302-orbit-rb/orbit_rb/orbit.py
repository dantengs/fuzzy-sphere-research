"""N5 fixed paths, raw orbit conditionals and separate denominator."""
import subprocess
import numpy as np

SHAPES={"one":(12,3),"late":(12,3),"two":(12,3,3),"jm":(12,3),"j":(12,),"energy":()}


def require(ok,message):
    if not ok:
        raise RuntimeError(message)


def flip(x):
    y=x.copy()
    # Both visits use channel positions 1 and 2 for x,y, in opposite order.
    y[:100].reshape(100,90,4)[:,:,1:3]*=-1.
    return y


def evaluate(exe,config,blas,x,mode="layers"):
    require(mode in ("layers","fields"),"mode")
    full=mode=="fields"
    expected=(200,360) if full else (200,10,10)
    x=np.ascontiguousarray(x)
    require(x.dtype==np.dtype("<f8" if full else "<c16") and len(x)>0 and
            x.shape[1:]==expected and np.isfinite(x).all(),"fixed path layout")
    raw=subprocess.check_output([exe,config,blas,mode],input=x.tobytes())
    rows=np.frombuffer(raw,dtype="<f8").reshape(len(x),-1)
    require(np.isfinite(rows).all(),"nonfinite raw values")
    start=0
    def take(shape,real=False):
        nonlocal start
        width=int(np.prod(shape))*(1 if real else 2)
        block=rows[:,start:start+width].copy()
        start+=width
        return (block if real else block.view("<c16")).reshape((len(x),)+shape)
    path=[]
    for _ in range(2):
        part={k:take((),real=True) for k in ("logW","ratio","logw","condition",
                                             "spread","qr","projector","promoted","refined")}
        part.update({k:take(v) for k,v in SHAPES.items()})
        if full:
            part.update(layers=take((200,10,10)),greens=take((12,4,10,10)))
        path.append(part)
    factors=take((3,),real=True)
    numerator={k:take(v) for k,v in SHAPES.items()}
    require(start==rows.shape[1],"unexpected output layout")
    return path,factors,numerator
