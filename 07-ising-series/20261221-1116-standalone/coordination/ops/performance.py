"""Offline view of reviewed *timings only*. No access to scientific attempts."""
import csv
import hashlib
import html
import json
from io import StringIO
from pathlib import Path
from statistics import median

root = Path(__file__).resolve().parents[1]
files = {}
def data(name):
    raw = (root/name).read_bytes()
    files[Path(name).as_posix()] = hashlib.sha256(raw).hexdigest()
    return json.loads(raw)

def timing(name, sector):
    raw=data(name)
    if set(raw) != {"status","mode","stage","sector","timings_ns"} or raw['status']!="ok" or raw['mode']!="timing" or raw['stage']!="pilot" or raw['sector']!=sector:
        raise ValueError("unapproved data schema")
    return raw["timings_ns"]

LABEL = {"python":"原 Python", "v1":"C++ 扩展", "standalone":"独立 C++"}
def fmt(x):
    return f"{x / 1e6:.3f}"
def combined(p,c):
    return [x/y for x,y in zip(p,c)]

def panel(label, measures, order, high):
    values = [v for row in measures.values() for v in row]
    if any(len(row)!=4 for row in measures.values()) or not all(type(v) is int and 0 < v <= high for v in values):
        raise ValueError("invalid matched observation")
    title = html.escape(label)
    s = f'<section class="panel"><h3>{title}</h3>'
    for key,obs in measures.items():
        left = median(obs)/high*100
        s += f'<div class="line"><b>{LABEL[key]}</b><div class="track" aria-hidden="true"><span class="{key}" style="width:{left:.6f}%"></span></div><strong>{fmt(median(obs))}</strong></div>'
    s += f'<div class="axis"><span>0</span><span>{high / 1e6:.1f} 毫秒</span></div>'
    s += '<div class="stat">'
    for key in [k for k in measures if k!="python"]:
        ratios = combined(measures["python"],measures[key])
        s+=f'<div><span>{LABEL[key]}相对 Python</span><em>{median(ratios):.2f}×</em><small>{min(ratios):.2f}–{max(ratios):.2f}×</small></div>'
    s+='</div><details><summary>四组原始耗时与启动顺序</summary><div class="scroll"><table><caption>各组耗时（毫秒）</caption><thead><tr><th scope="col">组</th>'
    s+=''.join(f'<th scope="col">{LABEL[k]}</th>' for k in measures)
    s+='</tr></thead><tbody>'
    for i,seq in enumerate(order):
        first=' → '.join(LABEL[k] for k in seq)
        s+=f'<tr><th scope="row">{i+1}</th>'+''.join(f'<td>{obs[i]/1e6:.6f}</td>' for obs in measures.values()) + '</tr>'
        s+=f'<tr><td class="seq" colspan="{len(measures)+1}">顺序　{first}</td></tr>'
    return s+'</tbody></table></div></details></section>'

def section(key, name, note, dataset, ordering):
    from math import ceil, log10
    top=max(v for m in dataset for row in m.values() for v in row)
    step=10**(int(log10(top))-1)*5
    high=ceil(top/step)*step
    a=f'<article id="{key}" data-title="{name}"><h2>{name}</h2><p class="note">{note}</p><div class="grid">'
    for label,items in zip(("标量  ·  两个试探态","向量  ·  一个试探态"),dataset):
        a+=panel(label,items,ordering,high)
    return a+'</div></article>'

sectors={"b":"boundary","v":"vector"}
v1=[timing('status/g3'+letter+'01.json',sect) for letter,sect in sectors.items()]
order=[("python","v1"),("v1","python"),("v1","python"),("python","v1")]
text=''
stand=root/'standalone'/'performance'
if (stand/'boundary.json').exists() and (stand/'vector.json').exists():
    pairs=[timing(Path('standalone')/'performance'/(sect+'.json'),sect) for sect in sectors.values()]
    items=[{k:x[k] for k in LABEL} for x in pairs]
    sequences=[('python','v1','standalone'),('standalone','v1','python'),('v1','standalone','python'),('python','standalone','v1')]
    text += section('direct','直接启动','从创建进程到退出，包含加载、计算和输出。独立程序读取已核验的输入包。下方另列编译、准备和核验时间。',items,sequences)
    cost=data("standalone/performance/compile.json")
    if set(cost)!={'program_ns','check_ns'} or not all(type(x) is int and x>0 for x in cost.values()):
        raise ValueError('build data')
    rows=StringIO(newline='')
    writer=csv.writer(rows,lineterminator='\n')
    writer.writerow(['入口','组','启动顺序','Python_ns','扩展_ns','独立_ns','Python除以独立','扩展除以独立','Python除以扩展'])
    extra='<aside><h3>独立程序的一次性成本</h3>'
    for name,t in zip(('标量','向量'),pairs):
        if set(t)!=set(LABEL)|{'prepare','verify_pack'} or not all(type(t[k]) is int and t[k]>0 for k in ('prepare','verify_pack')):
            raise ValueError('input data')
        for i,seq in enumerate(sequences):
            p,v,s=(t[k][i] for k in LABEL)
            writer.writerow([name,i+1,' → '.join(LABEL[k] for k in seq),p,v,s,f'{p/s:.9f}',f'{v/s:.9f}',f'{p/v:.9f}'])
        one=t['prepare']+t['verify_pack']+median(t['standalone'])
        extra+=f'<p><b>{name}</b>　生成输入 {fmt(t["prepare"])} 毫秒，独立核验 {fmt(t["verify_pack"])} 毫秒。加上一次启动的中位数，合计约 <b>{fmt(one)} 毫秒</b>。计入编译约 {fmt(one+cost["program_ns"])} 毫秒。</p>'
    extra+='<p>以上为分项相加的估计。编译独立程序用时 '+fmt(cost['program_ns'])+' 毫秒。编译、生成、核验各观测一次。核验只包括从已载入的模型独立重建并逐字节检查输入，不含其余测试、部署或排队。</p></aside>'
    text=text.removesuffix('</article>')+extra+'</article>'
    (stand/'timing_v2.csv').write_bytes(rows.getvalue().encode('utf-8-sig'))
for key,name,note in [
        ('process','带探针的完整进程','第一轮验证器启动全新进程，含解释器启动、导入、写盘、计时探针和退出。与直接启动分别计量。'),
        ('main','导入后的主程序','包括模型初始化、试探态处理、测量及完整文件写入。'),
        ('sample','试探态采样','各试探态整次采样调用的总时间。'),
        ('draw','测量循环','包括随机数、传播、末端分组、记录编码和写入，不含文件打开和关闭。')]:
    text+=section(key,name,note,[{'python':r['python'][key], 'v1':r['native'][key]} for r in v1],order)
template=(root/"ops"/"view.html.in").read_text(encoding='utf8')
out=root/"Ising_speed.html"
out.write_text(template.replace("<!--TABLES-->",text),encoding='utf8')
if (stand/'timing_v2.csv').exists():
    files['standalone/performance/timing_v2.csv']=hashlib.sha256((stand/'timing_v2.csv').read_bytes()).hexdigest()
files['ops/view.html.in']=hashlib.sha256((root/'ops/view.html.in').read_bytes()).hexdigest()
files['ops/performance.py']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
files[out.name]=hashlib.sha256(out.read_bytes()).hexdigest()
(root/'Ising_speed.sha256').write_bytes(''.join(v+"  "+k+"\n" for k,v in files.items()).encode())
