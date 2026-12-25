"""Deterministic RNG adapter for the unmodified Python engine."""
from wrapper import np
from so5_sphere_qmc.afqmc import run_chains_raw

class LoggedDraw(np.ndarray):
    def __array_finalize__(self, parent):
        self.log=getattr(parent,'log',None)
    def __lt__(self, rhs):
        decisions=np.asarray(self)<rhs
        self.log.append(decisions.copy())
        return decisions

class Replay(np.random.Generator):
    def __init__(self,noise,uniforms,audit):
        super().__init__(np.random.PCG64(0))
        self.noise=iter(noise.reshape((-1,)+noise.shape[-2:]))
        self.uniform=iter(uniforms.reshape(-1,uniforms.shape[-1]))
        self.log=[] if audit else None
    def standard_normal(self,size):
        item=next(self.noise)
        assert item.shape==tuple(size)
        return item
    def normal(self,size):
        return self.standard_normal(size)
    def random(self,size):
        item=next(self.uniform)
        assert item.shape==(size,)
        if self.log is not None:
            item=item.view(LoggedDraw); item.log=self.log
        return item


def reference(n,g,dt,initial,noise,uniforms,*,step=.2,warmup=0,method='pcn',bridge_weight=.25,
              tau_steps=(),n_anchors=1,auto_tune_step=False,timer=None,audit=False):
    rng=Replay(noise,uniforms,audit)
    length,chains,_=initial.shape
    out=run_chains_raw(n,g,length*dt,length,warmup,len(noise)-warmup,chains,rng,step,
        initial_fields=initial,return_state=True,method=method,bridge_weight=bridge_weight,
        multipoles=True,auto_tune_step=auto_tune_step,correlator_tau_steps=tau_steps,n_anchors=n_anchors,timer=timer)
    if next(rng.noise,None) is not None or next(rng.uniform,None) is not None:
        raise AssertionError('Python sampler did not consume the replay tape')
    if audit:
        out['decisions']=np.asarray(rng.log).reshape(uniforms.shape)
    return out


def compare(native,python,*,atol=2.e-10,rtol=3.e-12):
    errors={}
    def check(key,actual,expected):
        actual,expected=np.asarray(actual),np.asarray(expected)
        assert actual.shape==expected.shape,key
        if not np.isfinite(actual).all() or not np.isfinite(expected).all():
            raise AssertionError(f'nonfinite {key}')
        errors[key]=float(np.max(np.abs(actual-expected)))
        np.testing.assert_allclose(actual,expected,atol=atol,rtol=rtol,err_msg=key)
    for key in ('samples','multipole_samples','weights','final_fields','tuned_step_by_chain'):
        check(key,native[key],python[key])
    for idx,name in enumerate(('E0','m2')):
        check(name,native['samples'][...,idx],python['samples'][...,idx])
    for idx,name in enumerate(('s0_para','s1_para','s2_para','s0_perp','s1_perp','s2_perp')):
        check(name,native['multipole_samples'][...,idx],python['multipole_samples'][...,idx])
    np.testing.assert_array_equal(native['accepts'],python['accepts'])
    if 'decisions' in python:
        np.testing.assert_array_equal(native['decisions'],python['decisions'])
    if python['correlator_data'] is not None:
        for group in ('means_2pt','means_1pt_t1','means_1pt_t2','means_1pt_by_time'):
            lhs=native['correlator_data'][group];rhs=python['correlator_data'][group]
            assert lhs.keys()==rhs.keys(),group
            for key in rhs:
                check(group+'/'+key,lhs[key],rhs[key])
    return errors
