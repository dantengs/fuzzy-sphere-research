"Build the normalized four-mode SO(5) singlet (|13>+|24>)/sqrt(2)."
function _grow_orbital_singlet(sites)
    length(sites)==4 || throw(ArgumentError("one orbital must contain four flavours"))
    psi=MPS(sites,["1","0","1","0"])
    gate=ITensor(Float64,prime.(sites)...,dag.(sites)...)
    values(b)=[Int((b>>(j-1))&1)+1 for j in 1:4]
    for b in 0:15
        v=values(b); gate[vcat(v,v)...]=1.0
    end
    a=values(5); b=values(10); c=inv(sqrt(2.0))
    gate[vcat(a,a)...]=c; gate[vcat(b,a)...]=c
    gate[vcat(a,b)...]=-c; gate[vcat(b,b)...]=c
    psi=apply(gate,psi;cutoff=1e-14,maxdim=4)
    normalize!(psi)
    psi
end

"""
    grow_seed(psi_old, newsites)

Embed an N-orbital, four-flavour MPS into N+2 orbitals by adding one local
SO(5) singlet at each end. The old orbitals retain exactly the same m values;
their physical QN spaces must match the middle `newsites` without reordering.
The two new orbitals carry Ne=4 in total and cancelling Lz. Cartans, SO(5)
representation and scalar parity are preserved, but spatial L2 need not be.

No ED state is used, no old fermion modes are permuted, and no bond dimension
is truncated in the concatenation/canonicalization. The input MPS is copied
and left unchanged. Dimension-one, zero-QN links connect the three factors.
For normalized inputs this map preserves inner products up to roundoff.
"""
function grow_seed(psi_old,newsites)
    oldlength=length(psi_old)
    oldlength>0 && oldlength%4==0 || throw(ArgumentError("old state must have four modes per orbital"))
    length(newsites)==oldlength+8 || throw(ArgumentError("grow_seed adds exactly two orbitals"))
    hasqns(psi_old) || throw(ArgumentError("grow_seed requires conserved-QN MPS tensors"))
    oldnorm=real(inner(psi_old,psi_old))
    isfinite(oldnorm) && oldnorm>0 || throw(ArgumentError("old state must have finite nonzero norm"))
    middle=deepcopy(psi_old)
    for i in 1:oldlength
        oldsite=siteind(middle,i); newsite=newsites[i+4]
        space(oldsite)==space(newsite) && dir(oldsite)==dir(newsite) ||
            throw(ArgumentError("middle physical QN space/direction mismatch at old site $i"))
        middle[i]=replaceind(middle[i],oldsite,newsite)
    end
    lower=_grow_orbital_singlet(newsites[1:4])
    upper=_grow_orbital_singlet(newsites[end-3:end])
    left=Index([QN()=>1];tags="Link,grow_left")
    right=Index([QN()=>1];tags="Link,grow_right")
    lower[end]*=onehot(left=>1); middle[1]*=onehot(dag(left)=>1)
    middle[end]*=onehot(right=>1); upper[1]*=onehot(dag(right)=>1)
    grown=MPS(vcat(collect(lower),collect(middle),collect(upper)))
    orthogonalize!(grown,1)
    normalize!(grown)
    # Check the exact full-state flux as well as the physical-space identity.
    qold=foldl(+, (flux(A) for A in psi_old);init=QN())
    qnew=foldl(+, (flux(A) for A in grown);init=QN())
    expected=[val(qold,"Ne")+4,val(qold,"Lz"),val(qold,"Q13"),val(qold,"Q24")]
    actual=[val(qnew,key) for key in ("Ne","Lz","Q13","Q24")]
    actual==expected || error("grown state has incorrect charges: $actual != $expected")
    grown
end
