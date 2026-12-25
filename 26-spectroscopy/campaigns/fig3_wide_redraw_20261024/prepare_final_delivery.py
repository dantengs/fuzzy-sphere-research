"""Freeze the selected unannotated Fig.3 and create a standalone reproduction kit."""
from pathlib import Path
import ast,csv,json,shutil,hashlib,zipfile
ROOT=Path(__file__).resolve().parent
ATLAS=ROOT.parent/'paper2306_all_figures_20261023'
DEST=ATLAS/'Fig03_final'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    for sub in ['data','scripts']: (DEST/sub).mkdir(parents=True,exist_ok=True)
    for ext in ['pdf','svg','png']:shutil.copy2(ROOT/'outputs'/('Fig03abc_wide_N5_12.'+ext),DEST/('Fig03.'+ext))
    for src,dst in [('source_data_211_points.csv','source_data_211_points.csv'),('FSS_all_windows.csv','FSS_all_windows.csv'),
                    ('FSS_window_stability.csv','FSS_window_stability.csv')]:shutil.copy2(ROOT/'outputs'/src,DEST/'data'/dst)
    rows=list(csv.DictReader((DEST/'data/source_data_211_points.csv').open(encoding='utf-8-sig')))
    ab=[]
    for r in rows:
        n=int(r['N']);a=float(r['A_phi']);m=float(r['m2_component'])
        ab.append({'N':n,'g':r['g'],'g_hex':r['g_hex'],'A_phi':a,'m2_component':m,
            'panel_a_sqrtN_m2':n**.5*m,'panel_b_N_quarter_A':n**.25*a,'is_gstar':r['is_gstar'],
            'source_csv':r['source_csv']})
    fits=list(csv.DictReader((DEST/'data/FSS_all_windows.csv').open(encoding='utf-8-sig')))
    for name,data in [('Fig03_panel_ab.csv',ab),('Fig03_panel_c.csv',[r for r in fits if r['window']=='N5-12'])]:
        with (DEST/'data'/name).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    source=(ROOT/'make_fig3_wide.py').read_text(encoding='utf-8');tree=ast.parse(source)
    selected_constants={'GRID','COMMON','COLORS','MARKERS','METHOD','WINDOWS'}
    selected_functions={'read','write','fit','point','legend','decorate','geometry','series','main_plot'}
    blocks=[]
    for node in tree.body:
        if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in selected_constants for t in node.targets):blocks.append(ast.get_source_segment(source,node))
        if isinstance(node,ast.FunctionDef) and node.name in selected_functions:blocks.append(ast.get_source_segment(source,node))
    header='''"""Reproduce the adopted Fig.3 from bundled measurements; Python only.
No cluster access, skill installation, raw-data merge, or external file tree is needed.
"""
from pathlib import Path
import argparse,csv,json,hashlib
from decimal import Decimal,localcontext
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator
import scienceplots
BASE=Path(__file__).resolve().parents[1]
OUT=BASE/"reproduced"
'''
    main_node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='main')
    rc_node=next(n for n in main_node.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='rc' for t in n.targets))
    rc=ast.get_source_segment(source,rc_node)
    footer='''
def emit(fig,stem,provenance):
    geometry(fig)
    stem="Fig03_zoom" if stem.endswith("_zoom") else "Fig03"
    for ext in ["pdf","svg","png"]:
        fig.savefig(OUT/(stem+"."+ext),dpi=400,bbox_inches=None,facecolor="white")
    (OUT/(stem+"_provenance.json")).write_text(json.dumps(provenance,indent=2),encoding="utf-8")
    plt.close(fig)

def main():
    global OUT
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=BASE/"data/source_data_211_points.csv")
    parser.add_argument("--output-dir",type=Path,default=BASE/"reproduced")
    parser.add_argument("--zoom",action="store_true",help="Also export the existing 0.8-1.1 zoom")
    args=parser.parse_args();OUT=args.output_dir.resolve();OUT.mkdir(parents=True,exist_ok=True)
    rows=read(args.source)
    assert len(rows)==211 and len({(int(r["N"]),float(r["g"])) for r in rows})==211
    assert all(r["status"]=="ok" for r in rows)
    for n in range(5,13):
        assert all(any(int(r["N"])==n and float(r["g"])==g for r in rows) for g in COMMON)
    fits=[fit(rows,g,obs,win) for g in COMMON for obs in METHOD for win in WINDOWS]
    write(OUT/"FSS_all_windows.csv",fits)
    provenance={"source_sha256":hashlib.sha256(args.source.read_bytes()).hexdigest(),
        "points":211,"common_grid_points":192,"primary_window":"N5-12", "gstar_highlights":False,
        "y3_reference_line":False,"uncertainty":"finite-window sensitivity; no statistical error bars"}
    RC_ASSIGNMENT
    with plt.style.context(["science","no-latex"]),matplotlib.rc_context(rc):
        main_plot(rows,fits,provenance)
        if args.zoom:main_plot(rows,fits,provenance,zoom=True)
    print("Reproduced Fig03; 211 measurements, 384 checked fits:",OUT)
if __name__=="__main__":main()
'''.replace('RC_ASSIGNMENT',rc)
    (DEST/'scripts/plot_fig3.py').write_text(header+'\n\n'+'\n\n'.join(blocks)+'\n'+footer,encoding='utf-8')
    (DEST/'requirements.txt').write_text('numpy==2.4.6\nmatplotlib==3.10.9\nSciencePlots==2.2.2\n',encoding='utf-8')
    (DEST/'README.md').write_text('''# Fig.3 当前采用版（2026-10-24）

本包固定为用户选择的**无额外标注版本**：没有g*(N)圈标/说明，没有y=3水平线；保留原曲线、点形、配色、尺寸图例和STIX字体。

![图3](Fig03.png)

## 文件

- `Fig03.pdf`：178×74 mm 矢量图，嵌入STIX字体。
- `Fig03.svg`：保留可编辑文字；接收端需要对应STIX字体。
- `Fig03.png`：400 dpi预览。
- `data/source_data_211_points.csv`：完整211个独立实算点，包括原始观测量、状态、残差与来源字段。
- `data/Fig03_panel_ab.csv`：a/b面板的211点原值和缩放值。
- `data/Fig03_panel_c.csv`：c面板48个有效指数值，即24个共同g×两种估计；每个值用N5–12八点。
- `data/FSS_all_windows.csv`：8种窗口共384个拟合，含参数和残差。
- `data/FSS_window_stability.csv`：新旧窗口的敏感性对照。
- `scripts/plot_fig3.py`：独立绘图脚本，直接读取本包数据；不依赖生产目录或Codex技能安装。
- `requirements.txt`：采用的绘图依赖版本。原绘图环境为Python3.14.6。
- `PROVENANCE.json`、`SHA256SUMS`：来源、验收和文件校验记录。

## 复现

在本包目录中运行：

```sh
python -m pip install -r requirements.txt
python scripts/plot_fig3.py
```

输出到`reproduced/`，不覆盖本包采用版文件；加`--zoom`可另画原有局部放大图。脚本不连接集群、不合并或改动生产数据。PDF时间戳等元数据可变化，复现验收比较图像像素和拟合数值。

## 图注

**图3｜序参量的有限尺寸行为。** (a) N_orb^(1/2)〈m_i²〉；(b) N_orb^(1/4)|〈phi|m_i|0〉|，其中m_i=Q_i/N_orb，展示N_orb=5–12的直接测量。(c) 固定V/U下，以N5–12作两参数等权对数幂律拟合，分别使用ln〈m_i²〉=a−Delta_eff lnN和lnA_phi=b−(Delta_eff/2)lnN。共同网格为0,.1,…,2及.885/.895/.905，共192点；a/b另保留19个非共同耦合的实际点。连线仅为视线引导。指数属于有限尺寸窗口估计，无统计误差棒；完整窗口敏感性另存。m²是单分量完整二阶矩，不以A_phi²替代，不把不同g*(N)混为同一固定g序列。

本图数据已经完整覆盖当前Fig.3用途，但不构成热力学极限已收敛的证明。STIX/SciencePlots外观为一般论文初稿，未宣称期刊最终格式认证。
''',encoding='utf-8')
    provenance={'adopted_date':'2026-10-24','version':'wide N5-12, original unannotated layout',
        'gstar_highlights':False,'y3_reference_line':False,'points':211,'common_grid_points':192,
        'source_figure_sha256':{ext:sha(ROOT/'outputs'/('Fig03abc_wide_N5_12.'+ext)) for ext in ['pdf','svg','png']},
        'source_script_sha256':sha(ROOT/'make_fig3_wide.py'),'standalone_script_generation':'drawing and fitting functions copied verbatim; file I/O and export made standalone',
        'source_validation':json.loads((ROOT/'outputs/VALIDATION.json').read_text(encoding='utf-8')),
        'reproduction_validation':'pending'}
    (DEST/'PROVENANCE.json').write_text(json.dumps(provenance,ensure_ascii=False,indent=2),encoding='utf-8')
    print('Prepared adopted Fig03 package:',DEST)
if __name__=='__main__':main()
