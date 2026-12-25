"""N=10 time to a measured match, with explicit accuracy and resource accounting."""
from contextlib import nullcontext
from pathlib import Path
import sys

from account import dump, load, need, read, summarize, write_csv
from figures import BLUE, GREY, NAVY, ORANGE, finish, mpl, np, plt, settings


def table(root,base):
    cal = base/"calibration_n10"
    full = read(cal/"dmrg/comparison.json")
    star = full["ED_star"]
    final = read(cal/"dmrg/confirmation.json")["final"]
    exact, = [x for x in full["ED_points"] if x["g"]==final["g"]]
    allcost = read(cal/"cost.json")
    edjob, = [j for j in load(cal/"reference") if j[0]["name"]=="ged-tune"]
    short = read(root/"n10_summary.json")
    extra = read(root/"extensions.json")["n10"]
    need(short["cold_three"]==allcost["three_points"] and short["g_ed"]==star["g"],
         "inconsistent baseline")
    cases = [("ED",star,star,summarize([edjob]),0),
             ("B",short["final"],short["ed_at_final"],short["fast_charged"],short["jt_fast_sweeps"]),
             ("C",extra["point"],extra["ed_at_step"],extra["abc_charged"],short["jt_fast_sweeps"]+4),
             ("cold",final,exact,allcost["matching_and_checks"],short["jt_cold_sweeps"])]
    rows = []
    for name,p,q,t,k in cases:
        need(q["g"]==p["g"] and t["concurrent_sample_gib"]<=t["concurrent_stage_bound_gib"],"point or RSS")
        rows.append(dict(method=name,g=p["g"],dg=p["g"]-star["g"],R=p["R"],R_ED=q["R"],
                         Delta_S=p["Delta_S"],delta_same=p["Delta_S"]-q["Delta_S"],
                         delta_total=p["Delta_S"]-star["Delta_S"],jt_sweeps=k,
                         active_s=t["slurm_active_union_s"],core_h=t["physical_core_h"],
                         peak_worker_gib=t["max_process_gib"],sample_sum_gib=t["concurrent_sample_gib"],
                         jobs=" ".join(map(str,t["jobs"]))))
    return rows


def draw(rows,out):
    fig,(ax,bx,cx) = plt.subplots(1,3,figsize=(13,5.6),gridspec_kw={"width_ratios":[1.18,1,1]})
    fig.subplots_adjust(left=.137,right=.965,bottom=.245,top=.695,wspace=.295)
    fig.text(.044,.903,"N = 10    调节耦合与 DMRG 精度的实际成本",fontsize=19,weight="bold")
    fig.text(.044,.817,"B 在升高键维后换点    /    C 再换点，只做一个往返    /    冷启动用两端插值，另换初态复算",
             fontsize=11.5,color=GREY)
    idx = np.arange(len(rows))
    for axis,heading in zip((ax,bx,cx),("A    计算时间","B    应力张量匹配","C    标量维数偏差")):
        axis.set_title(heading,loc="left")
        axis.set_ylim(len(rows)-.48,-.5)
        axis.set_yticks(idx,["ED 定标","短程 B","短程 B + C","独立冷启动"] if axis is ax else [])
        axis.tick_params(axis="y",length=0,pad=12)
        axis.grid(False,axis="y")
        axis.spines["left"].set_visible(False)
    minutes = [x["active_s"]/60 for x in rows]
    ax.barh(idx,minutes,height=.44,color=[ORANGE,BLUE,BLUE,NAVY])
    ax.set_xlim(0,max(minutes)*1.27)
    ax.set_xlabel("作业运行区间并集（分钟）",labelpad=8)
    for i,x in enumerate(minutes):
        ax.text(x+max(minutes)*.035,i,f"{x:.1f}",va="center",ha="left",fontsize=10.5)
    bx.axvspan(-1,1,color="#ECF5F1",zorder=0)
    bx.set_xlim(-1.17,1.17)
    bx.axvline(0,color=GREY,lw=1)
    bx.set_xlabel(r"$10^4 (\Delta_T-3)$",labelpad=8)
    for i,x in enumerate(rows):
        bx.scatter(1e4*x["R_ED"],i,color=ORANGE,marker="x",s=64,lw=2,zorder=4,label="同点 ED" if i==0 else "")
        if i:
            bx.scatter(1e4*x["R"],i,edgecolor=BLUE,facecolor="white",s=55,lw=2,zorder=3,
                       label="DMRG" if i==1 else "")
    bx.legend(loc="upper center",bbox_to_anchor=(.5,1.02),ncol=2,fontsize=9,columnspacing=1,handletextpad=.4)
    cx.set_xlabel(r"$10^4\,[\Delta_S-\Delta_S^{\mathrm{ED}}(g_{\rm ED})]$",labelpad=8)
    y = [x["delta_total"]*1e4 for x in rows]
    cx.set_xlim(min(y)-.48,max(y)+.18)
    cx.axvline(0,color=GREY,lw=1.1)
    for i,x in enumerate(y):
        color = ORANGE if not i else BLUE
        cx.hlines(i,min(0,x),max(0,x),lw=1.7,color=color)
        cx.scatter(x,i,color=color,s=39,zorder=3)
        cx.text(x-.09,i,f"{x:.2f}".replace("-","−"),va="center",ha="right",fontsize=10.5)
    fig.text(.044,.052,"短程计入首点真空和 S 的原始账单。绿色区为匹配目标。各路径核数、节点和核验量不同，时间仅比较实际方案。",
             color=GREY,fontsize=10.5)
    finish(fig,out/"tradeoff.png","N=10 measured candidate times, matching residuals and scalar offsets")


def main(root,base,out):
    rows = table(root,base)
    out.mkdir(exist_ok=False,parents=True)
    write_csv(out/"tradeoff.csv",rows)
    presets = Path.home()/".codex/skills/scientific-visualization/scripts"
    style = nullcontext()
    if (presets/"style_presets.py").is_file():
        sys.path.insert(0,str(presets))
        from style_presets import style_context
        style = style_context("default",palette_name="okabe_ito_on_white")
    with style, mpl.rc_context(settings()):
        draw(rows,out)
        dump(out/"tradeoff.json",dict(N=10,matplotlib=mpl.__version__,dpi=165,fonts=mpl.rcParams["font.family"],
                                     figure="tradeoff.png",table="tradeoff.csv",
                                     time_scope="Union of active Slurm intervals, see job IDs in CSV",
                                     reference="Independent ED tuned root for scalar differences"))


if __name__=="__main__":
    main(*(Path(x) for x in sys.argv[1:]))
