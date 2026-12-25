"""Selected chains only. Single-record sensitivity is descriptive, never a correction."""
from audit import *
out=base/'replay'
stats=[]
for path in sorted(out.glob('n*.json')):
    info=json.loads(path.read_bytes())
    i,n,k,j,m=[info[t] for t in ['chain','N','k','j','idx']]
    q=k//2
    orig=load(n,384)
    v=np.load(path.with_suffix('.npz'))
    w=v['weight'][m]
    y=v['two'][m,j,q,q]
    l,e=v['one'][m,[16+j,16-j],q]
    W=orig['weight'].sum()
    Y=orig['singlet_two'][:,:,j,q,q].sum()
    L,E=orig['singlet_one'].sum((0,1))[[16+j,16-j],q]
    c=Y/W-L*E/W**2
    change=(Y-w*y)/(W-w)-(L-w*l)*(E-w*e)/(W-w)**2-c
    assert abs(info['weighted_shift']-w*(y-l*E/W-e*L/W+L*E/W**2-c).real/W)<1.e-9
    stats.append(dict(n=n,chain=i,k=k,j=j,tau=.08*j,record_zero_based=m,bridge_weight=w,raw_two=y.real,
                      full_center=c.real,shift_if_removed=change.real,check_error=info['errors']['dense'],
                      promoted=info['errors']['promoted_two'],field_sha256=info['hash']))
assert len(stats)==4
write(out,'sensitivity',stats)
