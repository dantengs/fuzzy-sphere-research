"""Single-process experiment restricted to frozen Gaussian Stage-1 configurations."""
import ctypes as ct
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_info
from dqcp_v2 import sampler as sa, stabilization as st, correlators as co, model
from spin_probe import SpinBatch
root = Path(__file__).resolve().parent
lib = ct.CDLL(str(root/'libsampler_probe.so'))
lib.start_probe.argtypes = [ct.c_char_p]
lib.history.argtypes = [ct.c_int]*3 + [ct.c_double]*2 + [ct.c_void_p]*5
lib.local_pass.argtypes = [ct.c_int]*3 + [ct.c_double]*2 + [ct.c_void_p]*15
blas, = [r['filepath'] for r in threadpool_info() if 'numpy.libs' in r['filepath']]
if lib.start_probe(blas.encode()):
    raise RuntimeError('cannot initialize native LAPACK')
reference_history = st._qr_history
reference_sweep = sa.SlicePCNSampler.sweep


def ptr(x):
    if x is None:
        return None
    if not x.flags.c_contiguous or x.dtype not in (np.complex128, np.float64, np.bool_):
        raise TypeError('bad buffer')
    return x.ctypes.data


def history(layers, frame, max_condition, max_residual, upper_factors=None, *, initial_log_volume=None):
    b = np.ascontiguousarray(layers, dtype=np.complex128)
    q = np.asarray(frame, dtype=np.complex128)
    B,d,n = q.shape
    L = len(b)
    if d != 2*n or b.shape != (L,B,d,d) or not 1<=n<=12:
        raise ValueError('unexpected shapes')
    if not np.isfinite(b).all() or not np.isfinite(q).all():
        raise st.UnresolvedNumerics('nonfinite input')
    if np.max(np.abs(st.adjoint(q)@q-np.eye(n))) > max_residual:
        raise st.UnresolvedNumerics('frame orthogonality')
    frames = np.empty((L+1,B,d,n), complex)
    vols = np.empty((L+1,B))
    frames[0] = q
    vols[0] = 0. if initial_log_volume is None else initial_log_volume
    if not np.isfinite(vols[0]).all():
        raise ValueError('invalid volume')
    upper = np.empty((L,B,n,n), complex) if upper_factors is not None else None
    diag = np.empty(2)
    if lib.history(n,L,B,max_condition,max_residual,*map(ptr,(b,frames,vols,upper,diag))):
        raise st.UnresolvedNumerics('probe QR gate failed')
    if upper is not None:
        upper_factors.extend(upper)
    return frames,vols,float(diag[0]),float(diag[1])


def layer_batch(self,x):
    L,B,w = x.shape
    return self.propagator.layer(x.reshape(L*B,w)).reshape(self.layers.shape)


def local(self):
    n = self.propagator.n
    B,L,w = self.fields.shape
    d = 2*n
    if (n not in (4,8,12) or self.bridge_qr!='shared' or len(self.bridges)!=2 or
            self._discrete or self.collective_step<=0 or self.layers.shape!=(L,B,d,d)):
        raise ValueError('outside experiment')
    back = self._backward_histories()
    noise = np.empty((L,B,w))
    uniform = np.empty((L,B))
    # Preserve Gaussian then uniform interleaving on each separate chain.
    for t in range(L):
        for c,rng in enumerate(self.rng):
            noise[t,c] = rng.standard_normal(w)
            uniform[t,c] = rng.random()
    steps = self.steps[:,None]
    fields = np.sqrt(1-steps**2)*self.fields.swapaxes(0,1) + steps*noise
    proposed = layer_batch(self,fields)
    accept = np.empty((L,B),bool)
    targets,weights,margin = np.empty((3,L,B))
    data = (self.layers,proposed,self.trial,np.stack(self.bridges),
            *(q for q,v in back),*(v for q,v in back), np.log(uniform), accept, targets, weights, margin)
    if lib.local_pass(n,L,B,self.max_condition,np.log(self.bridge_weight/2.),*map(ptr,data)):
        raise st.UnresolvedNumerics('local proposal failed')
    self.min_margin = float(margin.min())
    self.layers[accept] = proposed[accept]
    self.fields[accept.T] = fields.swapaxes(0,1)[accept.T]
    self.log_target, self.reweight = targets[-1].copy(), weights[-1].copy()
    return accept.T.copy()


def sweep(self):
    accepted = local(self)

    if self.collective_step>0.0 and not self._discrete:
        # Reversible collective temporal zero-mode pCN jump across all slices simultaneously
        inv_sqrt_l=1.0/np.sqrt(float(self.slices))
        z0_old=np.sum(self.fields,axis=1)*inv_sqrt_l  # (chains, n_fields)
        eta=np.stack([r.standard_normal(self.propagator.n_fields) for r in self.rng])
        u_col=np.array([r.random() for r in self.rng])
        cs=self.collective_steps[:,None]
        z0_new=np.sqrt(1.0-cs*cs)*z0_old+cs*eta
        prop_fields=self.fields+((z0_new-z0_old)*inv_sqrt_l)[:,None,:]
        prop_layers=layer_batch(self, prop_fields.swapaxes(0,1))
        col_info=sa.bridge_log_weights(
            prop_layers,self.trial,bridge_weight=self.bridge_weight,
            theta0=self.bridge_theta0,geometry=self.bridge_geometry,max_condition=self.max_condition,
            bridge_qr=self.bridge_qr
        )
        log_uniform=np.log(u_col)
        log_ratio=col_info['log_target']-self.log_target
        if self.bridge_qr == 'shared' and self.bridges:
            # A different QR cut can round a marginal collective decision
            # differently. Replay such proposals in the reference order.
            scale=1+np.abs(col_info['log_target'])+np.abs(self.log_target)
            near=np.abs(log_uniform-log_ratio)<=64*np.finfo(float).eps*self.slices*scale
            if np.any(near):
                ref=sa.bridge_log_weights(prop_layers[:,near],self.trial[near],bridge_weight=self.bridge_weight,
                                       theta0=self.bridge_theta0,geometry=self.bridge_geometry,
                                       max_condition=self.max_condition,bridge_qr='reference')
                col_info['log_target'][near]=ref['log_target']
                col_info['reweight'][near]=ref['reweight']
                log_ratio[near]=ref['log_target']-self.log_target[near]
        acc_col=log_uniform<log_ratio
        self.col_accept = acc_col.copy()
        if np.any(acc_col):
            self.fields[acc_col]=prop_fields[acc_col]
            self.layers[:,acc_col]=prop_layers[:,acc_col]
            self.log_target[acc_col]=col_info['log_target'][acc_col]
            self.reweight[acc_col]=col_info['reweight'][acc_col]
        if self.sweeps<self.warmup:
            gain=(self.sweeps+10)**(-.6)
            logits_c=np.log(self.collective_steps/(1-self.collective_steps))+gain*(acc_col.astype(float)-0.40)
            self.collective_steps=np.clip(1/(1+np.exp(-logits_c)),0.03,0.92)

    if self.sweeps<self.warmup:
        gain=(self.sweeps+10)**(-.6);logits=np.log(self.steps/(1-self.steps))+gain*(accepted.mean(axis=1)-self.target)
        self.steps=1/(1+np.exp(-logits))
    self.sweeps+=1
    return accepted



def measurement(batch):
    def measure_spin_all(layers,pairs,g,*,include_equal_time=True,relatives=None):
        steps,chains,dim,_ = layers.shape
        n = dim//2
        trial = np.broadcast_to(model.trial_frames(n)[0],(chains,dim,n)).copy()
        shared = st.unequal_time_greens_qr_many(layers,trial,pairs)
        singlet = co.measure_spin_singlets(layers,pairs,_shared_greens=shared,relatives=relatives)
        channels = batch(shared['pairs'])
        equal = None
        if include_equal_time:
            up = shared['density'][steps//2]
            equal = co.equal_time_spin_blocks(up,np.eye(dim)-st.dual_green(up),n,g)
            equal['time'] = steps//2
        return dict(singlet=singlet,spin_channels=channels,equal_time=equal,
                    status='UNRESOLVED_LONG_PRODUCT_CERTIFICATE',
                    scope='M-averaged spectroscopy; one spin-raising component; equal-time 2N spin blocks')
    return measure_spin_all
