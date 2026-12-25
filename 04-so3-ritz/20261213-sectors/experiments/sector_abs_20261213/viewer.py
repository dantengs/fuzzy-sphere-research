"""Build a portable offline comparison with the figure and actual group estimates."""
import csv,json,base64
from pathlib import Path
d=Path(__file__).resolve().parent
def read(stem):
    with (d/(stem+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
data={k:read(k) for k in ('scan','scaled','pimh','direct_abs','slopes','repeat5')}
html="""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>球面 SO(5) 模型的平均符号</title>
<style>
body{margin:0 auto;padding:24px;max-width:1100px;color:#17314b;font:16px/1.65 'Microsoft YaHei',sans-serif;background:#f6f8fa}
h1{line-height:1.3;font-size:clamp(23px,4vw,34px);margin:7px 0}h2{font-size:20px;margin:0 0 12px}p{margin:10px 0}
small,footer{color:#49677a}section,details{padding:21px 22px;background:white;border-radius:12px;border:1px solid #dde3e9;margin:18px 0}
label{margin:5px 14px 5px 0;display:inline-block}select{font:inherit;color:inherit;padding:5px 9px;background:white;border:1px solid #8aa1ab;border-radius:5px;max-width:100%}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;text-align:right;white-space:nowrap}th{color:#416175;font-size:14px}td,th{padding:7px 11px;border-bottom:1px solid #e8eef4}tr:nth-child(3n+1) td{border-top:2px solid #b7cbd8}
.scroll{overflow:auto}img{width:100%;height:auto}summary{cursor:pointer;font-weight:bold}.ok{background:#e5f4ef;color:#04614d}.warn{background:#fff3d9;color:#865413}.bad{background:#f2f4f6;color:#4e5860}a{color:#036290}
@media(max-width:660px){body{padding:12px}section,details{padding:13px}td,th{padding:7px;font-size:14px}}
</style>
<small>SO(5) 接触模型　/　g = 1　/　2026-12-13</small>
<h1>投影多深还能分辨平均符号？</h1>
<p>主扫描中，Θ = 0.64 时九个平均符号都超过 9 倍标准误。到 0.96 只有守恒流仍超过 5 倍。到 1.28 全部低于 2 倍。</p>
<section>
<h2>对照不同尺寸与采样方法</h2>
<label>样本　<select id="kind">
<option value="main">主扫描 · Δτ = 0.04</option>
<option value="half">步长复核 · Δτ = 0.02</option>
<option value="same">等预算 · 固定 Θ</option>
<option value="scale">等预算 · 近似固定 Θ/√N</option>
<option value="pimh">整批独立提议链 · 交叉检查</option>
<option value="direct_abs">直接绝对权重链 · 混合偏慢</option></select></label>
<label><span id="time">Θ</span>　<select id="level"></select></label>
<p id="note"></p>
<div class="scroll"><table><thead id="head"></thead><tbody id="values"></tbody></table></div>
<p id="desc"></p><small>每格误差为一个标准误。信噪比等于平均符号绝对值除以标准误。负估计按原值保留。未见负样本时不报告有限信噪比。</small>
</section>
<section><a href="scale.pdf"><img alt="相同样本预算下不同投影长度的尺寸趋势" src="data:image/png;base64,SCALEDIMAGE"></a></section>
<details><summary>独立复核 · N = 5 的应力张量</summary>
<p>主扫描与等预算样本在 Θ = 0.80 相差约 3.16 个合成标准误。看到差异后，用新的随机种子做了第三批。以下保留各批估计，未选取或合并其中任何两批。</p>
<div class="scroll"><table><thead><tr><th>Θ</th><th>数据批次</th><th>平均符号 ± 标准误</th><th>信噪比</th><th>有效群数 / 总数</th></tr></thead><tbody id="rep"></tbody></table></div>
<a href="repeat5.csv">三个通道的独立复核数据</a></details>
<section><h2>主扫描的全部投影长度</h2><a href="sign.png"><img alt="三个通道的平均符号曲线与信噪比热图" src="data:image/png;base64,FIGDATA"></a></section>
<details><summary>查看短时间的能隙检查</summary>
<p>只对两个相邻点都通过分辨与权重检查的区间，计算相对真空振幅的负对数斜率。两个端点共用同一批路径，整群删一保留相关性。ED 参与边界制备，无法据此证明无需 ED 即可求谱。</p>
<div class="scroll"><table><thead><tr><th>N</th><th>通道</th><th>Θ 区间</th><th>能隙 ± 标准误</th><th>ED 参考</th></tr></thead><tbody id="gaps"></tbody></table></div>
</details>
<footer>边界选用 M = 0、内部零荷的有限尺寸本征态，J 先平均两个分量再取模。全部数值内嵌，可离线查看。目录内另附 <a href="README.md">方法说明</a>、<a href="scan.csv">主扫描数据</a>、<a href="scaled.csv">等预算数据</a>、<a href="pimh.csv">交叉检查</a> 和 <a href="sign.pdf">矢量图</a>。</footer>
<script>
const data=ALLDATA;
const el=s=>document.getElementById(s),kind=el('kind'),level=el('level'),fmt=(x,d=2)=>Number(x).toFixed(d);
const label={S:'S',J:'J<sub>μ</sub>',stress:'T<sub>μν</sub>'};
function render(reset){
 const k=kind.value,scaled=k==='scale',same=k==='same',chains=k==='pimh'||k==='direct_abs';
 const key=scaled?'scaled_base_theta':same?'common_theta':'theta';
 const all=chains?data[k]:(same||scaled?data.scaled.filter(r=>r[key]):data.scan.filter(r=>r.phase===k));
 const levels=Array.from(new Set(all.map(r=>r[key]))).sort((a,b)=>a-b);
 if(reset){let t=level.value;level.innerHTML=levels.map(x=>'<option value="'+x+'">'+fmt(x)+'</option>').join('');level.value=levels.includes(t)?t:'0.64'}
 el('time').textContent=scaled?'N = 3 的 Θ':'Θ';
 const rows=all.filter(r=>r[key]===level.value).sort((a,b)=>a.n-b.n||['S','J','stress'].indexOf(a.sector)-['S','J','stress'].indexOf(b.sector));
 el('head').innerHTML='<tr>'+['N','Θ','通道','平均符号 ± 标准误','符号信噪比',...(chains?['接受率','符号 R̂','对数权重 R̂']:['分子信噪比','有效群数 / 总数','权重'])].map(x=>'<th>'+x+'</th>').join('')+'</tr>';
 el('values').innerHTML=rows.map(r=>{
 const flag=r.snr===''?'bad':+r.snr>=5?'ok':+r.snr>=3?'warn':'bad';
 const more=chains?[''+fmt(100*(r.acceptance||r.acc),1)+'%',fmt(r.split_Rhat||r.rhat_sign,3),fmt(r.split_logabs_Rhat||r.rhat_log,3)]:[fmt(r.signed_numerator_snr,1),fmt(r.effective_groups,1)+' / '+r.groups,r.weights==='ok'?'正常':'集中'];
 return '<tr><td>'+r.n+'</td><td>'+fmt(r.theta)+'</td><td>'+label[r.sector]+'</td><td>'+fmt(r.sign,5)+' ± '+fmt(r.se,5)+'</td><td class="'+flag+'">'+(r.snr===''?'—':fmt(r.snr))+'</td>'+more.map(x=>'<td>'+x+'</td>').join('')+'</tr>'}).join('');
 el('note').textContent=chains?'按各通道的绝对权重采样。表中用实际抽到的路径相位，各链均值给出标准误。链间差异大时，误差可能被低估。':scaled?'每一尺寸使用 128 组，每组 128 个粒子。Θ 取基准值乘 √(N/3) 后就近取整到时间片。':same?'每一尺寸使用 128 组，每组 128 个粒子。N = 3 的数据也作为缩放比较的基准。':'共享正权重引导，在终点分别按各通道的绝对权重修正。';
 el('desc').textContent=chains?'R̂ 用每条链的前后半段计算。明显超过 1 表示链间差异较大。交叉检查不并入主结果。':'有效群数衡量分母权重的集中程度。低于总群数一半或单群占比超过 10% 标记为集中。';
}
kind.onchange=()=>render(true);level.onchange=()=>render(false);render(true);
const sets={main:'主扫描',scaled:'等预算',repeat5:'第三批'};
el('rep').innerHTML=data.repeat5.filter(r=>r.sector==='stress').map(r=>'<tr><td>'+fmt(r.theta)+'</td><td>'+sets[r.sample]+'</td><td>'+fmt(r.sign,5)+' ± '+fmt(r.se,5)+'</td><td>'+fmt(r.snr,2)+'</td><td>'+fmt(r.effective_groups,1)+' / '+r.groups+'</td></tr>').join('');
el('gaps').innerHTML=data.slopes.filter(r=>r.phase==='main').map(r=>'<tr><td>'+r.n+'</td><td>'+label[r.sector]+'</td><td>'+fmt(r.t0)+' – '+fmt(r.t1)+'</td><td>'+fmt(r.deltaE,3)+' ± '+fmt(r.se,3)+'</td><td>'+fmt(r.ED,4)+'</td></tr>').join('');
</script></html>"""
html=html.replace('SCALEDIMAGE',base64.b64encode((d/'scale.png').read_bytes()).decode())
(d/'index.html').write_text(html.replace('ALLDATA',json.dumps(data,separators=(',',':'))).replace('FIGDATA',base64.b64encode((d/'sign.png').read_bytes()).decode()),encoding='utf8')
