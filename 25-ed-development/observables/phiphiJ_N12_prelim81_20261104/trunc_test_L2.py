import sys, json, numpy as np
sys.path.insert(0, r"X:\research\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.5.1_20261102")
from blindpd import stageb as sb, kk, ope_exact as ox
EXP=r"X:\research\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\stageB_export_20261021\exportB\half"
RT=r"X:\research\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\stageB_rawtarget_20261023\half\N{N}\export"
THR=0.042169650342858224; KEEP=int(sys.argv[1]) if len(sys.argv)>1 else 81
def modes(sdb, blk):
    out=[]
    for ch in blk["channels"]:
        for sec in ch["sectors"]:
            ms,_=kk.primary_modes(sdb,blk,sec,THR)
            for m in ms:
                v=np.zeros(len(sdb.windows[1]["E"])); v[sdb.src_idx[1][sec["ids"]]]=m["vec"]
                out.append(dict(C2=ch["C2"],P=sec["P"],Delta=m["Delta"],K2=m["K2"],kappa=m["kappa"],w=m["dominant_weight"],vec=v))
    return out
for N in (8,9,10,11):
    sdb=sb.StageBData(EXP+rf"\N{N}",N,"half"); sdb.assign_parity(lambda L,c,ps,N=N: ps*(-1)**(N+L))
    a=sdb.a
    full=kk.block_kk(sdb,a,a,1); mf=modes(sdb,full)
    e12=sdb.edge_arrays(a,a,1,2)
    E2=sdb.windows[2]["E"]; n2=len(E2)
    fr=float(E2[KEEP-1])-1e-4
    t=dict(e12); t["M"]=e12["M"][:KEEP]; t["tE"]=e12["tE"][:KEEP]; t["tC2"]=e12["tC2"][:KEEP]; t["frontier"]=fr
    sdb._cache[(a,a,1,2)]=t
    tr=kk.block_kk(sdb,a,a,1); mt=modes(sdb,tr)
    sdb._cache[(a,a,1,2)]=e12
    # phi -> L1 gamma2 raw-target edge
    rt=ox.load_rawtarget(RT.format(N=N)); e=rt["half_gamma2_L1"]; labs=e["meta"]["source_labels"]
    j=labs.index("half_KK_C2_2_P-1_m1"); me_raw=e["Ms"][0][:,j]
    E1=sdb.windows[1]["E"]; ns_full=sum(len(c["guarded"]) for c in full["channels"]); ns_tr=sum(len(c["guarded"]) for c in tr["channels"])
    print(f"=== N{N}: L2 window {n2} -> {KEEP} states, L2 frontier Delta {sdb.delta(fr):.3f} (full {sdb.delta(e12['frontier']):.3f}); L1 guarded sources {ns_full} -> {ns_tr}")
    print(" C2  P   Delta_full   Delta_tr   dDelta     K2_full    K2_tr     w_full  |1-ov|     me_full     me_tr    rel_dme")
    for m in sorted([m for m in mf if m["C2"]==3],key=lambda m:m["Delta"]):
        c=[x for x in mt if x["C2"]==m["C2"] and x["P"]==m["P"]]
        if not c:
            print(f" {m['C2']} {m['P']:+d} {m['Delta']:10.6f}   (no truncated mode)"); continue
        b=max(c,key=lambda x:abs(x["vec"]@m["vec"])); ov=abs(b["vec"]@m["vec"])
        mef=m["vec"]@me_raw; met=b["vec"]@me_raw
        rel=abs(abs(met)-abs(mef))/max(abs(mef),1e-300)
        print(f"  {m['C2']} {m['P']:+d} {m['Delta']:10.6f} {b['Delta']:10.6f} {b['Delta']-m['Delta']:9.1e} {m['K2']:9.2e} {b['K2']:9.2e} {m['w']:8.5f} {1-ov:8.1e} {mef:+.6e} {met:+.6e} {rel:8.1e}")
    nf=len([m for m in mf if m["Delta"]<=6.6]); ntt=len([m for m in mt if m["Delta"]<=6.6])
    print(f" all-C2 L1 primary modes (Delta<=6.6): full {nf}, truncated {ntt}")
