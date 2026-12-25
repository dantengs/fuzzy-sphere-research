import pandas as pd, numpy as np
F="/mnt/research/inputs/_tcc_bridge/download/xyope_20261016/xy_ope_raw.csv"
d=pd.read_csv(F)
d["X"]=d.X_rep.astype(str)+"_l"+d.X_l.astype(str)+"#"+d.X_mode.astype(str)
d["Y"]=d.Y_rep.astype(str)+"_l"+d.Y_l.astype(str)+"#"+d.Y_mode.astype(str)
# operator tracks
ops=pd.concat([d[["N","X","X_Delta","X_K2","X_sigmaE"]].set_axis(["N","op","Delta","K2","sigmaE"],axis=1),
               d[["N","Y","Y_Delta","Y_K2","Y_sigmaE"]].set_axis(["N","op","Delta","K2","sigmaE"],axis=1)]).drop_duplicates(["N","op"])
tr=ops.pivot(index="op",columns="N",values="Delta")
jump=tr.diff(axis=1).abs().max(axis=1)
k2max=ops.groupby("op").K2.max(); smax=ops.groupby("op").sigmaE.max()
info=pd.DataFrame({"Delta_N11":tr.get(11),"Delta_N9":tr.get(9),"nN":tr.notna().sum(axis=1),"maxjump":jump,"K2max":k2max,"sigmaEmax":smax})
NAMES={"1_l0#1":"1","1_l0#2":"S","5_l0#1":"phi","14_l0#1":"T","1_l2#1":"stress","5_l0#2":"phi'","14_l0#2":"T'","30_l0#1":"M6pi(30)","55_l0#1":"M8pi(55)","1_l0#3":"S'","5_l1#1":"5_l1","14_l2#1":"14_l2"}
info["name"]=[NAMES.get(i,"") for i in info.index]
good=info[(info.nN>=6)&(info.maxjump<0.35)]
print("tracked operators (>=6 sizes, smooth Delta):",len(good),"of",len(info))
print(good.sort_values("Delta_N11").round(4).to_string())
# extrapolation
def fit(x,y,deg=1):
    A=np.vstack([x**p for p in range(deg+1)]).T; c=np.linalg.lstsq(A,y,rcond=None)[0]
    r=y-A@c; n=len(y); dof=n-deg-1
    se=np.sqrt((r@r/dof)*np.linalg.inv(A.T@A)[0,0]) if dof>0 else np.nan
    return c[0],se
rows=[]
for (ins,X,Y),g in d.groupby(["insertion","X","Y"]):
    if X not in good.index or Y not in good.index: continue
    if X=="1_l0#1" or Y=="1_l0#1": continue   # vacuum legs = normalisation
    s=g.set_index("N").lam if "lam" in g else g.set_index("N")["lambda"]
    s=s.astype(float)
    if s.index.min()>6 or (s.index>=6).sum()<5: continue
    N=np.array(s.index,float); y=s.values
    def win(lo,hi,deg=1):
        m=(N>=lo)&(N<=hi); return fit(1/N[m],y[m],deg) if m.sum()>=deg+2 else (np.nan,np.nan)
    a611,se=win(6,11); a510,_=win(5,10); a711,_=win(7,11); q,_=win(5,11,2)
    alts=[v for v in (a510,a711,q) if np.isfinite(v)]
    sys=max(abs(v-a611) for v in alts) if alts else np.nan
    err=np.sqrt(se**2+sys**2)
    rows.append(dict(insertion=ins,X=X,Y=Y,Xname=NAMES.get(X,""),Yname=NAMES.get(Y,""),
        X_Delta=good.Delta_N11.get(X),Y_Delta=good.Delta_N11.get(Y),**{f"N{int(n)}":v for n,v in zip(N,y)},
        lin_N6_11=a611,lin_N5_10=a510,err=err,rel_err=err/abs(a611) if a611 else np.nan,
        sign=g.sign_convention.iloc[0]))
R=pd.DataFrame(rows); R.to_csv("/tmp/claude-0/-home-claude/c5748245-5074-54e5-a3b8-272a341a9b0b/scratchpad/xy_extrap.csv",index=False)
print("\nchannels:",len(R)," with |lambda|>0.05 at N11:",(R.N11.abs()>0.05).sum()," rel_err<20%:",((R.rel_err<0.2)&(R.N11.abs()>0.05)).sum())
