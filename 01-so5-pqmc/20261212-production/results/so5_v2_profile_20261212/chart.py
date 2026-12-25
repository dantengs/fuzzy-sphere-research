"""Build a standalone local wall-time and sensitivity chart. No network dependencies."""
from verify import js,root
import json

summary=js(root/'summary.json')
content='''<!DOCTYPE html>
<html lang="zh-Hans"><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>DQCP v2 整链计时</title>
<style>
:root{font-family:system-ui,"Microsoft YaHei",sans-serif;color:#182d39;background:#f4f7f8;line-height:1.6;font-variant-numeric:tabular-nums}
main{max-width:1020px;margin:1.5rem auto;padding:0 18px 3rem}header{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between}
h1{letter-spacing:-.04em;margin:0}h2{font-size:1.17rem;margin:.2rem 0 1rem}section{background:white;padding:22px 26px;margin:18px 0;border-radius:12px;border:1px solid #dce6ec}
small,p{color:#486171;font-size:.93rem}p{margin:.6rem 0}button,select{font:inherit;padding:6px 13px;background:#f9fcff;color:#24485a;border:1px solid #b6cbd7;border-radius:6px;cursor:pointer}
[aria-pressed=true]{background:#20465d;color:white}#caption{font-weight:600;color:#205c60}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:18px}.grid section{margin:0}
.bars{display:grid;grid-template-columns:7rem 1fr 6.5rem;gap:.75rem;align-items:center;margin:13px 0}
.bars strong,td{text-align:right}i{width:10px;height:10px;background:var(--bg);display:inline-block;margin-right:.4rem;border-radius:2px}
.track{display:flex;background:#ecf1f4;height:26px;border-radius:4px;overflow:hidden}
.track span{height:100%;background:var(--bg)}#legend{display:flex;gap:1.4rem;flex-wrap:wrap;font-size:.89rem}
table{border-collapse:collapse;width:100%;font-size:.94rem}td,th{border-bottom:1px solid #e1eaef;padding:.36rem 0}th{font-weight:500;text-align:left}td{width:23%}thead{color:#5b6e7a;font-size:.83rem}
.controls{display:flex;flex-wrap:wrap;gap:.8rem;align-items:center}output{display:block;font-size:1.24rem;font-weight:bold;color:#166257;padding:14px 0 4px}
footer{color:#4c606d;font-size:.84rem}a{color:#15638d}
@media(max-width:760px){.grid{grid-template-columns:1fr}h1{font-size:1.5rem}.bars{grid-template-columns:5.5rem 1fr 5rem;font-size:.83rem;gap:.4rem}section{padding:16px}select{max-width:100%}}
</style>
<main>
<header><h1>DQCP v2 整链耗时</h1><div><button id="N8">N = 8</button> <button id="N12">N = 12</button></div></header>
<p id="caption"></p>
<section>
<h2>相同随机流下的三组实测</h2>
<div id="legend"></div><div id="wall"></div><p id="speed"></p>
<small>同一组物理核每 10 秒轮换，BLAS 单线程。各行均含初始化、全程采样、全通道测量和轨迹采集。联合原型使用普通双精度张量收缩。JIT、写盘与跨链统计另计。</small>
</section>
<div class="grid">
<section><h2>现版各环节占比</h2><div id="current"></div><p>独立完整链逐函数计时，嵌套调用只计一次。分母为该次计时的总时长。</p></section>
<section><h2>联合原型各环节占比</h2><div id="both"></div><p id="svd"></p></section>
</div>
<section>
<h2>如果继续优化一项，能节省多少整链时间？</h2>
<div class="controls"><select id="part" aria-label="选择优化部分"></select>
<select id="factor" aria-label="假设局部加速倍数"><option value="1.5">局部 1.5×</option><option value="2" selected>局部 2×</option><option value="4">局部 4×</option><option value="Infinity">该项耗时降到零</option></select></div>
<output id="estimate" aria-live="polite"></output><small>基于联合原型实测耗时，假设其余部分保持不变。这是条件估计，不能代替新作业实测。</small>
</section>
<section><h2>张量收缩的精度保护</h2><p id="guard"></p>
<p>条件数较大或多个大数相减时，中间舍入会放大。扩展精度版根据张量尺度选择性重算，保留逐分量对照。固定场复算只验证选中的端点和给定双精度传播矩阵。</p></section>
<footer>Stage-1 · g = 1 · Δτ = 0.04 · 单 worker · EPYC 7J13 · <a href="summary.json">计时数据</a> · <a href="REPORT.md">完整说明</a></footer></main>
<script>
const data=__DATA__, el=k=>document.getElementById(k), f=(n,d=1)=>n.toFixed(d),
 colors=['#285678','#4f92ae','#dd9343','#8493a4'],labels=['热身采样','生产采样','测量','其他'];
let selected;
function table(id,rows,total){
 el(id).innerHTML='<table><thead><tr><th>环节</th><td>秒</td><td>占比</td></tr></thead><tbody>'+rows.map(([name,v])=>
 '<tr><th>'+name+'</th><td>'+f(v)+'</td><td>'+f(100*v/total)+'%</td></tr>').join('')+'</tbody></table>'
}
function estimate(){
 const t=selected.timing.both,x=t[el('part').value],dt=x*(1-1/Number(el('factor').value));
 el('estimate').textContent='预计 '+f(t.total-dt)+' 秒，节省 '+f(dt)+' 秒，整链再快 '+f(t.total/(t.total-dt),3)+'×'
}
function draw(idx){
 selected=data[idx]; const d=selected,t=d.timing,b=t.both,u=d.profile,p=u.buckets;
 [8,12].forEach(n=>el('N'+n).setAttribute('aria-pressed',String(d.n===n)));
 el('caption').textContent=d.n===8?'两批均值，每批双链并行演化 · 每链 800 + 720 次 sweep · 360 次测量 · 每次 84 对端点':'两批均值，每批单链 · 每链 1000 + 720 次 sweep · 360 次测量 · 每次 104 对端点';
 el('legend').innerHTML=labels.map((s,i)=>'<span><i style="--bg:'+colors[i]+'"></i>'+s+'</span>').join('');
 el('wall').innerHTML=['current','sampler','both'].map((k,i)=>{
 const r=t[k],parts=[r.warmup,r.production,r.measure,r.misc];
 return '<div class="bars"><b>'+['现版','加速采样','再加测量'][i]+'</b><div class="track">'+parts.map((v,j)=>'<span title="'+labels[j]+' '+f(v)+' s" style="--bg:'+colors[j]+';width:'+100*v/t.current.total+'%"></span>').join('')+'</div><strong>'+f(r.total)+' s</strong></div>'}).join('');
 el('speed').textContent='只加速采样，整链快 '+f(d.ratios.sampler,3)+'×。再加速测量，累计 '+f(d.ratios.combined,3)+'×，节省 '+f(t.current.total-b.total)+' 秒。';
 table('current',[['局部新旧帧推进',p.advance],['局部重叠检查',p.overlap],['反向历史',p.back],['集体桥权重',p.bridge],['三支权重混合',p.mix],['传播层',p.layer],['其他采样',p.other_sample],['Green 函数',u.green],['singlet',u.singlet],['自旋多重态',p.spin],['等时量和其他',p.equal+p.misc+p.other_meas]],u.total);
 table('both',[['传播层',b.layer],['其余采样',b.sample_other],['Green 函数',b.green],['singlet',b.singlet],['自旋多重态',b.spin],['等时量和其他',b.misc+b.equal_and_other]],b.total);
 el('svd').textContent='另取 16 次热身 sweep 拆分采样，SVD 占采样时间 '+f(d.native_sweep_pct.svd)+'%，已含在其余采样内。保留条件数检查。';
 el('guard').textContent='独立双核轮换复测，普通版 '+f(t.rep_mean.total)+' 秒，扩展精度版 '+f(t.mean.total)+' 秒。共对 '+d.guard_refined+' / '+d.guard_total+' 个链与端点组合提高精度。';
 estimate()
}
el('part').innerHTML=[['layer','传播层'],['sample_other','除传播层外的采样'],['green','Green 函数'],['singlet','singlet'],['spin','自旋多重态'],['measure','整个测量环节']].map(([id,label])=>'<option value="'+id+'">'+label+'</option>').join('');
el('N8').onclick=()=>draw(0);el('N12').onclick=()=>draw(1);
el('part').onchange=el('factor').onchange=estimate;draw(0)
</script></html>'''
(root/'timing.html').write_text(content.replace('__DATA__',json.dumps(summary['by_size'],allow_nan=False)),encoding='utf-8')
