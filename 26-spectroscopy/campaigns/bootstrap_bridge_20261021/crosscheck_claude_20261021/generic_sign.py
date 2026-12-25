from cross_derive import *
path='/mnt/research/inputs/vst_mixing/AutoEqu_O5_VST.txt'
labels=['vvvv','ssvv','vssv','vsvs','stvv','vtsv','vsvt','ttvv','vttv','vtvt','ssss','sstt','tsst','tsts','tstt','tttt']
mine=mine_all(labels)
rm=dict(REPMAP_FIXED); rm.update({'50':'30','64':'35','S84':'35p','S105':'55'})
raw=autoboot_rows(path,rm)
betas=sorted({b for r in raw for k in r if k[2]!='Id' for b in k[4:6]},key=str)
base={(('t','t'),'10',-1):-1}
def mk(flips):
    def c(b):
        s=base.get(b,1)*(-1 if b in flips else 1)
        return s*c_hyp(b)
    return c
res,_,_=residuals([to_U(r,mk(set())) for r in raw],mine); print('baseline max %.1e'%max(x[0] for x in res if x))
for b in betas:
    res,_,_=residuals([to_U(r,mk({b})) for r in raw],mine)
    print(b, 'flip -> max residual %.2e'%max(x[0] for x in res if x))
