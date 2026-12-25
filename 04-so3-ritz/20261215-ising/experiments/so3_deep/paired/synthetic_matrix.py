"""Small artificial nonphysical matrices only. No Hamiltonian, library or data."""
import json
from copy import deepcopy
import numpy as np
import decision

import check_draw as draw
import check_joint as cj
from measure import packed,aggregate,distribution,pick,SEEDS
from paired_audit import reverse_diagnostics,verify_meta,replay_row,reverse_values,check_diagnostics,population,replicate_check
from solve import source,one
from verify_ritz import verify

R=np.longdouble


def run():
    assert __debug__ and np.finfo(R).nmant>=63
    refused=[]
    def bad(name,func,*args):
        try:
            func(*args)
        except ArithmeticError:
            refused.append(name)
        else:
            raise AssertionError(name)
    def serialized(a):
        return json.loads(json.dumps(a,allow_nan=False))
    keys=np.arange(3,dtype=np.uint64)
    p=np.array([1,2,3],R)
    edges=distribution([p,p[::-1]],np.arange(3))
    ids=np.array([pick(3,2,i,s,edges) for s in SEEDS for i in range(64)],np.uint32)
    boundaries=np.r_[np.uint64(0),edges]
    assert np.array_equal(draw._replay_ids(3,2,boundaries,ids),ids)
    edited=ids.copy()
    edited[0,0]=(int(edited[0,0])+1)%3
    bad("paired ID",draw._replay_ids,3,2,boundaries,edited)
    tiny=R("1e-9")
    norms=np.zeros(8,R)
    norms[:3]=[1,np.nextafter(tiny,R(1)),tiny]
    sterile=dict(keys=keys,counts=keys+np.uint64(1),mass=np.array([1,0,1],float),
                 norms=packed(norms),exact=np.diag([1.,1.,0.,0.,0.,0.,0.,0.]))
    args=(keys,sterile["counts"],8,np.arange(2,-1,-1),True)
    assert np.sum(draw._profile(sterile,*args)["active"])==2
    mark=deepcopy(sterile)
    mark["exact"][3,3]=1.e-16
    bad("inactive direction",draw._profile,mark,*args)
    n2=norms.copy()
    n2[3]=R("1e-14")
    bad("restarted chain",draw._profile,dict(sterile,norms=packed(n2)),*args)
    n3=packed(norms)
    n3[1,1]=0.
    n3[1,2]=0.
    bad("destroyed cutoff bits",draw._profile,dict(sterile,norms=n3),*args)
    n4=packed(norms)
    n4[1,0]=.5
    bad("invalid pair",draw._unpack,dict(sterile,norms=n4),"norms",(8,))
    aff={"test.py":"f"*64}
    meta={"measurements":"a"*64,"meta":aff}
    verify_meta(meta,aff,meta["measurements"])
    bad("unbound source",verify_meta,meta,{"test.py":"e"*64},meta["measurements"])
    bad("changed raw digest",verify_meta,meta,aff,"b"*64)
    core=0
    which=np.arange(1,4,dtype=np.uint64)
    table={2:dict(keys=which,samples=ids,edge=edges)}
    a=np.zeros((4,2,2,2),R)
    a[0,0]=np.eye(2)
    a[1:,1,0,1]=[1.,-1.,2.]
    block,layers=aggregate(np.arange(4,dtype=np.uint64),a,core,table)
    for i,identity in enumerate(ids):
        part,_=draw._weighted_group(a.astype(float),np.arange(1,4),identity,
                                     np.diff(boundaries).astype(R)/R(2**52))
        draw._near(part,layers[0,i])
    bad("transposed insertion",draw._near,part,layers[0,-1].swapaxes(-1,-2))
    altered=block.copy()
    altered[2,0,1,1]+=R("1e-15")
    bad("weak block change",draw._same,altered,a[0]+layers[0])
    n=3
    tab={}
    x=np.arange(-64,64,dtype=R)
    rev={}
    for k in ("S","J"):
        metric=np.diag(np.array([1,.5,1.1e-8,0,0,0,0,0],R))
        h=np.zeros((128,2,8,8),R)
        h[:,0]=metric
        shift=-1 if k=="S" else .5
        h[:,1,0,0]=shift+x/1024
        h[:,1,1,1]=(2+x/128)/2
        h[:,1,2,2]=R(2.25)*metric[2,2]
        h[:,1,0,1]=x/2048
        h[:,1,1,0]=-x/2048
        tab[k+"_blocks"]=packed(h)
        tab[k+"_layers"]=packed(h[None])
        tab[k+"_exact"]=packed(metric)
        rev[k]=h.copy()
    count=0
    def checked(*a):
        nonlocal count
        verify(*a)
        count+=1
    for mode in ("joint","fixed"):
        row=serialized(one(n,tab,8,1.e-8,mode,"pooled",cj.check,checked))
        assert replay_row(n,tab,row,rev,tab)==128
        obs,fixed=source(n,tab,8,"pooled")
        for field in ("frame","threshold","influence","asymmetry_z","coeff"):
            wrong=deepcopy(row["diagnostics"])
            q=wrong["channels"]["S"]
            if field=="frame":
                q[field][0][1]+=1
            elif field=="threshold":
                q[field][0]["delta"]+=1
            elif field=="coeff":
                q[field][0][0][0]+=1
            elif field=="influence":
                q[field][0]["mean"]+=1
            else:
                q[field]+=1
            bad(field+"-"+mode,check_diagnostics.check,n,tab,obs,fixed,mode,1.e-8,"pooled",wrong)
        point=row["statistics"]["full"]
        sample={k:x.mean(axis=0) for k,x in rev.items()}
        sample["S"][1,2,2]-=R("1.1e-8")
        bad("weak Ritz direction "+mode,reverse_values,n,mode,1.e-8,sample,fixed,point)
    # Two fully coherent reports, one fabricated by injecting a tiny,
    # zero-mean component. Every deletion, uncertainty and flag is changed
    # together. The loose root tolerance alone cannot distinguish them.
    const={}
    for k,v in rev.items():
        const[k]=np.zeros_like(v)+v[64]
        tab[k+"_blocks"]=packed(const[k])
        tab[k+"_layers"]=packed(const[k][None])
    row=serialized(one(n,tab,8,1.e-8,"joint","pooled",cj.check,checked))
    assert "NO_RATIO_SCATTER" in row["flags"] and not row["resolved"]
    assert replay_row(n,tab,row,const,tab)==128
    altered=const["S"].copy()
    altered[:,1,1,1]+=(2*x+1)/R(2**32)
    forged=tab.copy()
    forged["S_blocks"]=packed(altered)
    forged["S_layers"]=packed(altered[None])
    fake=serialized(one(n,forged,8,1.e-8,"joint","pooled",cj.check,checked))
    assert fake["resolved"] and fake["statistics"]["estimate"]["se"]<2.e-6
    assert row["statistics"]["full"]==fake["statistics"]["full"]
    assert replay_row(n,forged,fake,dict(const,S=altered),forged)==128
    _,fixed=source(n,tab,8,"pooled")
    bad("coordinated shift",decision.check,n,"joint",1.e-8,const,fixed,fake["statistics"])
    bad("coherent replacement",replay_row,n,tab,fake,const,tab)
    bad("hiding scatter",replay_row,n,forged,row,dict(const,S=altered),forged)
    bad("false resolution",replay_row,n,forged,fake,const,tab)
    bad("unreported scatter",replay_row,n,tab,row,dict(const,S=altered),forged)
    smaller=const["S"].copy()
    smaller[:,1,1,1]+=(2*x+1)/R(2**37)
    weak=tab.copy()
    weak["S_blocks"]=packed(smaller)
    weak["S_layers"]=packed(smaller[None])
    floor=serialized(one(n,weak,8,1.e-8,"joint","pooled",cj.check,checked))
    assert "NUMERICAL_FLOOR" in floor["flags"] and "NO_RATIO_SCATTER" not in floor["flags"]
    assert replay_row(n,weak,floor,dict(const,S=smaller),weak)==128
    bad("positive but unresolved",replay_row,n,weak,floor,dict(const,S=altered),forged)
    bad("floor reported as resolved",replay_row,n,forged,fake,dict(const,S=smaller),weak)
    e=fake["statistics"]["estimate"]
    assert replicate_check([fake,fake],[e,e])==(0.,None)
    bad("replica decision",replicate_check,[fake,fake],[e,dict(e,value=e["value"]+8*e["se"])])
    bad("replica eligibility",replicate_check,[fake,fake],[e,None])
    # The antisymmetric perturbation disappears in all symmetrized solves.
    # Both directions must agree on eligibility before symmetrization.
    skew=altered.copy()
    skew[:,1,0,1]=R("1e-9")
    skew[:,1,1,0]=-R("1e-9")
    draw._near(skew,altered)
    assert check_diagnostics._asymmetry(skew[:,1])["asymmetry_z"]>8.
    bad("reverse asymmetry eligibility",replay_row,n,forged,fake,dict(const,S=skew),forged,[])
    # Fixed-direction risk probes, independent of the nonlinear deletion tests.
    for index,size,flag in [(0,"6e-9","RANK_MARGIN"),(1,"1.6e-8","SEPARATION")]:
        pulse=altered.copy()
        pulse[:,index,2,2]+=np.sign(2*x+1)*R(size)
        draw._near(pulse,altered)
        args=(n,"joint",1.e-8,dict(const,S=pulse),fixed)
        bad("reverse "+flag,reverse_diagnostics,*args,fake["diagnostics"])
        expected=dict(fake["diagnostics"],flags=["S_"+flag])
        if index==0:
            # A Gram fluctuation can trigger both checks in weak directions.
            expected["flags"].append("S_SEPARATION")
        reverse_diagnostics(*args,expected)
    # Population total and null support have separate guards.
    single=np.zeros((1,2,8,8),float)
    single[0]=const["S"][0]
    profile={"mass":np.ones(1,R),"active":np.arange(8)<3,"exact":single[0,0].astype(R)}
    def totalcase(total):
        return draw._full_reference(single,{"total":packed(total)},profile,profile,
                                    np.array([0]),None,None)
    exact=totalcase(single[0])
    assert population(n,"S",1.e-8,exact,exact)["rank"]==3
    changed=exact.copy()
    changed[0,4,4]=R("1.1e-8")
    draw._near(changed,exact)
    bad("inactive population",totalcase,changed)
    bad("spurious population rank",population,n,"S",1.e-8,changed,exact)
    changed=exact.copy()
    changed[1,2,2]-=R("1.1e-8")
    draw._near(changed,exact)
    bad("spurious population root",population,n,"S",1.e-8,changed,exact)
    assert count==2580 and len(refused)==36
    print("PASS fixtures",count,"sector solves",len(refused),"rejected")
