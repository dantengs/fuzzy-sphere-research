"""Independent Fock tests and comparison. This is the only script importing ED."""
import sys,json,hashlib
import numpy as np
from direct import OUT, obs, advance, estimate, QuadratureStrang2, REF
from dqcp_v2 import ed

def check_paths(n,g,basis,h,states):
    # Direct expansion of the propagated Slater determinant, retaining the Fock
    # coefficients that can enter the two boundary rows of H.
    rng=np.random.default_rng(77821+n)
    p=QuadratureStrang2(n,g,.04,backend='numba')
    x=rng.normal(size=(5,10,p.n_fields))
    b=np.repeat(np.eye(2*n,dtype=complex)[None],10,axis=0)
    w=np.ones(10)
    r=np.zeros((10,n,n),complex)
    for xx in x:
        layer=p.layer(xx)
        b=layer@b
        r,d=advance(layer,r)
        w*=d
    bits=[sum(9<<(4*j) for j in range(n)),sum(6<<(4*j) for j in range(n))]
    frame=np.zeros((10,4*n,2*n),complex)
    for i in range(2):
        for j in range(2):
            frame[:,2*i+j::4,i::2]=b[:,j::2,i::2]
    occ=np.array([[i for i in range(4*n) if state>>i&1] for state in basis])
    amps=np.linalg.det(frame[:,occ,:])/np.linalg.det(b)[:,None]
    z=amps@states
    k=amps@(h@states)
    targets=np.stack([z[:,0],k[:,0],z[:,1],k[:,1]],axis=1)
    err=np.max(abs(targets-w[:,None]*obs(p,r)))/max(1,np.max(abs(targets)))
    assert err<2e-10,err
    return float(err)

def reference(n,g,theta):
    basis,h=ed.hamiltonian(n,g)
    l2=ed.angular_momentum_squared(basis,n)
    c2=ed.so5_casimir(basis,n)
    st=np.zeros((len(basis),2))
    st[basis.index(sum(9<<(4*j) for j in range(n)))]=[1,1]
    st[basis.index(sum(6<<(4*j) for j in range(n)))]=[1,-1]
    assert np.max(abs(l2@st))<1.e-10
    path_err=check_paths(n,g,basis,h,st)
    e,v=np.linalg.eigh(h.toarray())
    c=np.square(v.T@st)/2
    i,j=np.argmax(c>1.e-10,axis=0)
    labels=[]
    for idx in (i,j):
        vec=v[:,idx]
        labels.append(dict(index=int(idx),energy=float(e[idx]),l2=float((vec@l2@vec).real),c2=float((vec@c2@vec).real)))
        for op in (l2,c2):
            assert np.linalg.norm(op@vec-vec*(vec@op@vec))<1.e-8
    out=[]
    for t in theta:
        z=np.exp(-e*t)@c
        ep,em=(e*np.exp(-e*t))@c/z
        out.append([ep,em,em-ep,z[1]/z[0]])
    return np.array(out),labels,path_err

def main(n):
    mc=OUT/f'mc_n{n}.json'
    data=json.loads(mc.read_text())
    ref,labels,path_err=reference(n,data['g'],data['theta'])
    res=dict(labels=labels,finite_projection=ref.tolist(),fock_error=path_err,runs=[],
             sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in
                     (mc,OUT/'verify.py',REF/'dqcp_v2'/'ed.py',REF/'dqcp_v2'/'operators.py')})
    print('Fock amplitude error',path_err,'labels',labels,'finite ED',ref,sep='\n')
    for run in data['runs']:
        y=np.array(run['raw'])
        e,se=estimate(y)
        assert np.allclose(e,run['values']) and np.allclose(se,run['se'])
        z=(e-ref)/se
        ess_y=np.square(y.sum(axis=0))/np.square(y).sum(axis=0)
        halves=[estimate(u) for u in np.split(y,2)]
        split=(halves[0][0]-halves[1][0])/np.hypot(halves[0][1],halves[1][1])
        print('dt',run['dt'],'difference / SE including finite-step bias',z,'split z',split,'effective populations for denominators',ess_y[:,[0,2]],sep='\n')
        res['runs'].append(dict(dt=run['dt'],resid_se=z.tolist(),split_z=split.tolist(),effective_denominator_populations=ess_y[:,[0,2]].tolist()))
    (OUT/f'check_n{n}.json').write_text(json.dumps(res,allow_nan=False,indent=1),encoding='utf-8')

if __name__=='__main__':
    main(int(sys.argv[1]))
