"""Whole-path batched pCN prototype with deterministic per-chain RNG streams.

Numerical path weights are not yet protected by a long-product certificate.
Every physics-weight run is therefore marked UNRESOLVED, even if local checks
pass; this module must not be used as certified production sampling.
"""
import hashlib
import numpy as np
from scipy.special import logsumexp
from .model import trial_frames


def chain_rng(root_seed,task_id,chain_id):
    if isinstance(root_seed,bool) or not isinstance(root_seed,int) or root_seed<0:raise ValueError('root_seed must be a nonnegative integer')
    if isinstance(chain_id,bool) or not isinstance(chain_id,int) or chain_id<0:raise ValueError('chain_id must be a nonnegative integer')
    if not isinstance(task_id,str) or not task_id:raise ValueError('task_id must be a nonempty string')
    seed=hashlib.sha256(f'dqcp-v2-pcn-v1\0{root_seed}\0{task_id}\0{chain_id}'.encode('utf8')).digest()
    return np.random.default_rng(np.random.SeedSequence(np.frombuffer(seed,dtype='<u4').tolist()))


def determinant_log_weight(fields,propagator,*,max_condition=1e10):
    """2 log|det overlap|; QR is locally checked, not globally certified."""
    x=np.asarray(fields,float)
    if x.ndim!=3 or x.shape[2]!=propagator.n_fields or not np.isfinite(x).all():raise ValueError('fields shape must be (chain,slice,n_fields)')
    chains,slices,_=x.shape
    q=np.broadcast_to(trial_frames(propagator.n)[0],(chains,2*propagator.n,propagator.n)).copy()
    volume=np.zeros(chains)
    for i in range(slices):
        raw=propagator.layer(x[:,i,:])@q
        q,r=np.linalg.qr(raw,mode='reduced');sv=np.linalg.svd(r,compute_uv=False)
        if np.any(sv[:,-1]<=0) or np.any(sv[:,0]/sv[:,-1]>max_condition):raise FloatingPointError('unresolved QR factor')
        volume+=np.linalg.slogdet(r)[1]
    overlap=trial_frames(propagator.n)[0].conj().T@q
    sv=np.linalg.svd(overlap,compute_uv=False)
    if np.any(sv[:,-1]<=64*propagator.n*np.finfo(float).eps) or np.any(sv[:,0]/sv[:,-1]>max_condition):raise FloatingPointError('unresolved trial overlap')
    result=2*(volume+np.linalg.slogdet(overlap)[1])
    if not np.isfinite(result).all():raise FloatingPointError('nonfinite log weight')
    return result


class PCNSampler:
    """Each sweep proposes one pCN move of the entire auxiliary-field path."""
    def __init__(self,propagator,slices,root_seed,task_id,chain_ids,*,step=.3,warmup=0,target=.45,log_weight=None,init_mode='gaussian'):
        if isinstance(slices,bool) or not isinstance(slices,int) or slices<1:raise ValueError('positive slices required')
        if not 0<step<1 or isinstance(warmup,bool) or not isinstance(warmup,int) or warmup<0 or not 0<target<1:raise ValueError('invalid sampler controls')
        if init_mode not in ('gaussian','zeros'):raise ValueError('init_mode must be gaussian or zeros')
        ids=tuple(chain_ids)
        if not ids or len(set(ids))!=len(ids):raise ValueError('unique chain IDs required')
        self.propagator=propagator;self.slices=slices;self.ids=ids;self.warmup=warmup;self.target=target;self.sweeps=0;self.init_mode=init_mode
        self.rng=[chain_rng(root_seed,task_id,c) for c in ids]
        if init_mode=='zeros':
            self.fields=np.zeros((len(ids),slices,propagator.n_fields),dtype=float)
        else:
            self.fields=np.stack([r.standard_normal((slices,propagator.n_fields)) for r in self.rng])
        self.steps=np.full(len(ids),float(step));self._custom=log_weight is not None
        self._weight=log_weight if self._custom else lambda x:determinant_log_weight(x,propagator)
        self.log_weight=np.asarray(self._weight(self.fields),float)
        if self.log_weight.shape!=(len(ids),) or not np.isfinite(self.log_weight).all():raise ValueError('invalid initial log weights')

    def sweep(self):
        """One full-path proposal; returns per-chain accept booleans."""
        noise=np.stack([r.standard_normal((self.slices,self.propagator.n_fields)) for r in self.rng])
        uniform=np.array([r.random() for r in self.rng])
        proposal=np.sqrt(1-self.steps[:,None,None]**2)*self.fields+self.steps[:,None,None]*noise
        new=np.asarray(self._weight(proposal),float)
        if new.shape!=self.log_weight.shape or not np.isfinite(new).all():raise FloatingPointError('unresolved proposed weights')
        accept=np.log(uniform)<(new-self.log_weight)
        self.fields[accept]=proposal[accept];self.log_weight[accept]=new[accept]
        if self.sweeps<self.warmup:
            gain=(self.sweeps+10)**(-.6)
            logits=np.log(self.steps/(1-self.steps))+gain*(accept.astype(float)-self.target)
            self.steps=1/(1+np.exp(-logits))
        self.sweeps+=1
        return accept

    @property
    def status(self):
        return 'SYNTHETIC_TARGET' if self._custom else 'UNRESOLVED_LONG_PRODUCT_CERTIFICATE'


def unitary_bridges(n,theta0=.9,*,geometry='orbital_rotating'):
    """Return explicitly specified unitary importance bridges.

    `orbital_rotating` follows the separately audited frozen-v1 convention:
    angle theta0/sqrt(N), orbital-dependent axes, and a z component in U2.
    `uniform_xy` instead uses exp(i theta0 tau_x/y) on every orbital.
    These are importance distributions, not modifications of observables.
    """
    if not isinstance(n,int) or n<2 or not np.isfinite(theta0) or theta0<=0:raise ValueError('invalid bridge parameters')
    x=np.array([[0,1],[1,0]],complex);y=np.array([[0,-1j],[1j,0]],complex);z=np.diag([1.,-1.]);eye=np.eye(2)
    if geometry not in ('orbital_rotating','uniform_xy'):raise ValueError('unknown bridge geometry')
    u=[np.zeros((2*n,2*n),complex) for _ in range(2)]
    angle=theta0/np.sqrt(n) if geometry=='orbital_rotating' else theta0
    for m in range(n):
        if geometry=='orbital_rotating':
            psi=2*np.pi*(m+.5)/n;cp,sp=np.cos(psi),np.sin(psi)
            generators=(cp*x+sp*y,(-sp*x+cp*y+z)/np.sqrt(2))
        else:generators=(x,y)
        for k,a in enumerate(generators):u[k][2*m:2*m+2,2*m:2*m+2]=np.cos(angle)*eye+1j*np.sin(angle)*a
    return tuple(u)


def _mix_bridge_logs(logs,bridge_weight):
    logs=np.asarray(logs,float)
    if logs.ndim!=2 or logs.shape[0] not in (1,3) or not np.isfinite(logs).all():raise FloatingPointError('invalid determinant logs')
    if not np.isfinite(bridge_weight) or bridge_weight<0:raise ValueError('invalid bridge weight')
    if bridge_weight==0:return logs[0],np.ones_like(logs[0])
    if logs.shape[0]!=3:raise ValueError('two bridge logs required')
    terms=logs.copy();terms[1:]+=np.log(bridge_weight/2.)
    total=logsumexp(terms,axis=0);w=np.exp(logs[0]-total)
    if np.any(w<=0) or np.any(w>1+1e-13) or not np.isfinite(w).all():raise FloatingPointError('unresolved importance weight')
    return total,np.minimum(w,1.)


def bridge_log_weights(layers,trial,*,bridge_weight=.25,theta0=.9,geometry='orbital_rotating',max_condition=1e10):
    """Direct stabilized path weights, with U inserted at the midpoint cut."""
    from .stabilization import _qr_history,adjoint
    b=np.asarray(layers,complex);t=np.asarray(trial,complex)
    if b.ndim!=4 or t.ndim!=3 or b.shape[1]!=len(t) or len(b)<2:raise ValueError('invalid path')
    variants=(None,) if bridge_weight==0 else (None,*unitary_bridges(t.shape[1]//2,theta0,geometry=geometry))
    logs=[];mid=len(b)//2
    for u in variants:
        c=b.copy()
        if u is not None:c[mid-1]=u@c[mid-1]
        frames,volume,_,_=_qr_history(c,t,max_condition,1e-11)
        overlap=adjoint(t)@frames[-1];sv=np.linalg.svd(overlap,compute_uv=False)
        if np.any(sv[:,-1]<=64*t.shape[1]*np.finfo(float).eps) or np.any(sv[:,0]/sv[:,-1]>max_condition):raise FloatingPointError('unresolved bridge overlap')
        logs.append(2*(volume[-1]+np.linalg.slogdet(overlap)[1]))
    logs=np.stack(logs);target,reweight=_mix_bridge_logs(logs,bridge_weight)
    return {'log_components':logs,'log_target':target,'reweight':reweight,'status':'UNRESOLVED_LONG_PRODUCT_CERTIFICATE'}


class SlicePCNSampler:
    """Per-slice pCN, midpoint two-bridge importance sampling and QR reuse.

    A sweep is an ordered composition of per-slice reversible Metropolis
    kernels. The sweep as a whole need not be reversible, but preserves the
    same target. Fields are Gaussian-prior distributed; log_target contains
    only the determinant factor. Adaptation occurs solely during warmup.
    """
    def __init__(self,propagator,slices,root_seed,task_id,chain_ids,*,step=.3,warmup=0,target=.45,
                 bridge_weight=.25,bridge_theta0=.9,bridge_geometry='orbital_rotating',max_condition=1e10,
                 collective_step=0.0,init_mode='gaussian'):
        if isinstance(slices,bool) or not isinstance(slices,int) or slices<2:raise ValueError('at least two slices required')
        if not 0<step<1 or not isinstance(warmup,int) or warmup<0 or not 0<target<1:raise ValueError('invalid pCN controls')
        if not np.isfinite(collective_step) or not 0.0<=collective_step<1.0:raise ValueError('collective_step must lie in [0, 1)')
        if not np.isfinite(bridge_weight) or bridge_weight<0:raise ValueError('invalid bridge weight')
        if init_mode not in ('gaussian','zeros'):raise ValueError('init_mode must be gaussian or zeros')
        ids=tuple(chain_ids)
        if not ids or len(set(ids))!=len(ids):raise ValueError('unique chain IDs required')
        self.propagator=propagator;self.slices=slices;self.ids=ids;self.warmup=warmup;self.target=target;self.sweeps=0;self.init_mode=init_mode
        self.bridge_weight=float(bridge_weight);self.bridge_theta0=bridge_theta0;self.bridge_geometry=bridge_geometry;self.max_condition=max_condition
        self.collective_step=float(collective_step)
        self.collective_steps=np.full(len(ids),float(collective_step))
        self.bridges=() if bridge_weight==0 else unitary_bridges(propagator.n,bridge_theta0,geometry=bridge_geometry)
        self.rng=[chain_rng(root_seed,task_id,c) for c in ids]
        self._discrete=(getattr(propagator,'field_dist','gaussian')=='discrete3')
        if init_mode=='zeros':
            self.fields=np.zeros((len(ids),slices,propagator.n_fields),dtype=float)
        elif self._discrete:
            self.fields=np.stack([propagator.sample_prior(r,(slices,propagator.n_fields)) for r in self.rng])
        else:
            self.fields=np.stack([r.standard_normal((slices,propagator.n_fields)) for r in self.rng])
        self.steps=np.full(len(ids),float(step));self.layers=np.stack([propagator.layer(self.fields[:,i,:]) for i in range(slices)])
        self.trial=np.broadcast_to(trial_frames(propagator.n)[0],(len(ids),2*propagator.n,propagator.n)).copy()
        initial=bridge_log_weights(self.layers,self.trial,bridge_weight=self.bridge_weight,theta0=bridge_theta0,geometry=bridge_geometry,max_condition=max_condition)
        self.log_target=initial['log_target'];self.reweight=initial['reweight']

    def sweep(self):
        from .stabilization import _qr_history,adjoint,UnresolvedNumerics
        variants=(None,*self.bridges);mid=self.slices//2;back=[]
        for u in variants:
            b=self.layers.copy()
            if u is not None:b[mid-1]=u@b[mid-1]
            back.append(_qr_history(adjoint(b[::-1]),self.trial,self.max_condition,1e-11))
        q=[self.trial.copy() for _ in variants];vol=[np.zeros(len(self.ids)) for _ in variants]
        accepted=np.zeros((len(self.ids),self.slices),bool)
        for i in range(self.slices):
            old=self.fields[:,i,:]
            if self._discrete:
                mask=np.stack([r.random(self.propagator.n_fields)<self.steps[c_i] for c_i,r in enumerate(self.rng)])
                fresh=np.stack([self.propagator.sample_prior(r,self.propagator.n_fields) for r in self.rng])
                uniform=np.array([r.random() for r in self.rng])
                proposal=np.where(mask,fresh,old)
            else:
                noise=np.stack([r.standard_normal(self.propagator.n_fields) for r in self.rng])
                uniform=np.array([r.random() for r in self.rng])
                proposal=np.sqrt(1-self.steps[:,None]**2)*old+self.steps[:,None]*noise
            new_layer=self.propagator.layer(proposal);old_layer=self.layers[i]
            oldq=[];newq=[];oldv=[];newv=[];oldlogs=[];newlogs=[]
            for k,u in enumerate(variants):
                oldb=old_layer if u is None or i!=mid-1 else u@old_layer
                newb=new_layer if u is None or i!=mid-1 else u@new_layer
                left=back[k][0][self.slices-i-1];lv=back[k][1][self.slices-i-1]
                def candidate(layer):
                    raw=layer@q[k];qq,rr=np.linalg.qr(raw,mode='reduced');sv=np.linalg.svd(rr,compute_uv=False)
                    if np.any(sv[:,-1]<=0) or np.any(sv[:,0]/sv[:,-1]>self.max_condition):raise UnresolvedNumerics('slice QR unresolved')
                    res=np.linalg.norm(raw-qq@rr,axis=(-2,-1))/np.maximum(np.linalg.norm(raw,axis=(-2,-1)),1.)
                    if np.any(res>1e-11):raise UnresolvedNumerics('slice QR residual unresolved')
                    vv=vol[k]+np.linalg.slogdet(rr)[1];overlap=adjoint(left)@qq;sing=np.linalg.svd(overlap,compute_uv=False)
                    if np.any(sing[:,-1]<=64*qq.shape[-2]*np.finfo(float).eps) or np.any(sing[:,0]/sing[:,-1]>self.max_condition):raise UnresolvedNumerics('slice bridge overlap unresolved')
                    log=2*(vv+lv+np.linalg.slogdet(overlap)[1])
                    return qq,vv,log
                qo,vo,lo=candidate(oldb);qn,vn,ln=candidate(newb)
                oldq.append(qo);newq.append(qn);oldv.append(vo);newv.append(vn);oldlogs.append(lo);newlogs.append(ln)
            oldtarget,_=_mix_bridge_logs(np.stack(oldlogs),self.bridge_weight)
            newtarget,_=_mix_bridge_logs(np.stack(newlogs),self.bridge_weight)
            accept=np.log(uniform)<newtarget-oldtarget;accepted[:,i]=accept
            self.fields[accept,i,:]=proposal[accept];self.layers[i,accept]=new_layer[accept]
            for k in range(len(variants)):
                q[k]=np.where(accept[:,None,None],newq[k],oldq[k]);vol[k]=np.where(accept,newv[k],oldv[k])
            self.log_target=np.where(accept,newtarget,oldtarget)
            logs=np.where(accept[None,:],np.stack(newlogs),np.stack(oldlogs))
            _,self.reweight=_mix_bridge_logs(logs,self.bridge_weight)

        if self.collective_step>0.0 and not self._discrete:
            # Reversible collective temporal zero-mode pCN jump across all slices simultaneously
            inv_sqrt_l=1.0/np.sqrt(float(self.slices))
            z0_old=np.sum(self.fields,axis=1)*inv_sqrt_l  # (chains, n_fields)
            eta=np.stack([r.standard_normal(self.propagator.n_fields) for r in self.rng])
            u_col=np.array([r.random() for r in self.rng])
            cs=self.collective_steps[:,None]
            z0_new=np.sqrt(1.0-cs*cs)*z0_old+cs*eta
            prop_fields=self.fields+((z0_new-z0_old)*inv_sqrt_l)[:,None,:]
            prop_layers=np.stack([self.propagator.layer(prop_fields[:,t_i,:]) for t_i in range(self.slices)])
            col_info=bridge_log_weights(
                prop_layers,self.trial,bridge_weight=self.bridge_weight,
                theta0=self.bridge_theta0,geometry=self.bridge_geometry,max_condition=self.max_condition
            )
            acc_col=np.log(u_col)<(col_info['log_target']-self.log_target)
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

    @property
    def status(self):return 'UNRESOLVED_LONG_PRODUCT_CERTIFICATE'


class BlockAccumulator:
    """Per-chain unnormalized weighted sums; no block subtraction or ratios."""
    def __init__(self,chain_ids,n_times,n_pairs,n_ops):
        self.chain_ids=tuple(chain_ids)
        if len(set(self.chain_ids))!=len(self.chain_ids) or not self.chain_ids or min(n_times,n_pairs,n_ops)<1:raise ValueError('invalid accumulator dimensions')
        c=len(self.chain_ids)
        self.weight=np.zeros(c);self.count=np.zeros(c,dtype=np.int64)
        self.one=np.zeros((c,n_times,n_ops),complex)
        self.late_one=np.zeros((c,n_times,n_ops),complex)
        self.two=np.zeros((c,n_pairs,n_ops,n_ops),complex)

    def add(self,weight,one,two,*,late_one=None):
        w=np.asarray(weight,float);a=np.asarray(one,complex);b=np.asarray(two,complex)
        late=a if late_one is None else np.asarray(late_one,complex)
        if w.shape!=self.weight.shape or a.shape!=self.one.shape or late.shape!=self.late_one.shape or b.shape!=self.two.shape or np.any(w<=0) or not np.isfinite(w).all() or not np.isfinite(a).all() or not np.isfinite(late).all() or not np.isfinite(b).all():raise ValueError('invalid weighted measurement')
        self.weight+=w;self.one+=w[:,None,None]*a;self.late_one+=w[:,None,None]*late;self.two+=w[:,None,None,None]*b;self.count+=1

    def export(self):
        return {'chain_ids':self.chain_ids,'weight_numerator':self.weight.copy(),'count':self.count.copy(),
                'one_numerator':self.one.copy(),'late_one_numerator':self.late_one.copy(),'two_numerator':self.two.copy()}


class ThreeBlockAccumulator:
    """Sequential B1/B2/B3 accumulation with predeclared sweep counts."""
    def __init__(self,chain_ids,n_times,n_pairs,n_ops,block_length):
        if isinstance(block_length,bool) or not isinstance(block_length,int) or block_length<1:raise ValueError('positive block length required')
        self.block_length=block_length;self.sweeps=0
        self.blocks={f'B{i}':BlockAccumulator(chain_ids,n_times,n_pairs,n_ops) for i in (1,2,3)}

    def add(self,weight,one,two,*,late_one=None):
        block=self.sweeps//self.block_length+1
        if block>3:raise ValueError('all three blocks already complete')
        self.blocks[f'B{block}'].add(weight,one,two,late_one=late_one)
        self.sweeps+=1

    def export(self):
        return {'block_length':self.block_length,'sweeps':self.sweeps,
                'blocks':{name:block.export() for name,block in self.blocks.items()}}
