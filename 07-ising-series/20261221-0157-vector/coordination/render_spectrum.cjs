// Reporting only. Reads the independently released table, no trajectory fits or physics.
'use strict'
const fs=require('fs'), path=require('path'), crypto=require('crypto')
const sharp=require('sharp')
const dir=__dirname
const release=path.join(dir,'fine-release.json')
const file=path.join(dir,'released-fine','comparison.json')
const auth=JSON.parse(fs.readFileSync(release,'utf8').replace(/^\uFEFF/,''))
const data=fs.readFileSync(file), digest=crypto.createHash('sha256').update(data).digest('hex')
const manifest=fs.readFileSync(path.join(dir,'audit-fine','34078','locked.manifest'),'utf8')
const sha=b=>crypto.createHash('sha256').update(b).digest('hex')
if(sha(fs.readFileSync(path.join(dir,auth.independent_review)))!==auth.review_sha256 || sha(Buffer.from(manifest))!==auth.comparison_manifest || !manifest.split('\n').some(line=>line.startsWith(digest+'  ') && line.endsWith('/report/comparison.json'))) throw Error("Unauthorized source")
const out=path.join(dir,process.argv[2]||'figure')
fs.mkdirSync(out,{recursive:false})
const result=JSON.parse(data)
const order=['pilot','warm','middle','long','fine'], tags=['初次试算','独立复核','延长投影','长投影','层宽减半']
const stages=order.map(k=>result.stages[k])
const fields=['A','B','R'], labels=['最低 0⁻ 能隙','最低 1⁻ 能隙','能隙比   Δ₁ / Δ₀']
const all=stages.flatMap((st,i)=>['G','S','V','A','B','R'].map(k=>st.rows[k]))
if(!stages.every(s=>s.state==='PASS') || all.some(r=>!r.mc || !r.asymptotic_comparison || !r.projection)) throw Error('Expect complete released stages')
const cols=['stage','observable','beta','dt','discard','keep','mc','mc_se','ed_beta','ed_beta_uncertainty','ed_inf','ed_inf_uncertainty','mc_minus_ed_beta','mc_minus_ed_inf','ed_beta_minus_ed_inf','projection_uncertainty','finite_pass','change','change_se','fieller_lower_4se','fieller_upper_4se']
const lines=all.map(r=>[r.stage,r.observable,r.beta,r.dt,r.discard,r.keep,r.mc.value,r.mc.se,r.finite_ed.value,r.finite_ed.uncertainty,r.asymptotic_ed.value,r.asymptotic_ed.uncertainty,r.finite_comparison.delta,r.asymptotic_comparison.delta,r.projection.delta,r.projection.uncertainty,r.finite_comparison.passed,r.stage_difference?.delta??'',r.stage_difference?.se??'',r.observable==='R'?result.stages[r.stage].ratio.mc.fieller.lower:'',r.observable==='R'?result.stages[r.stage].ratio.mc.fieller.upper:''].join(','))
fs.writeFileSync(path.join(out,'values.csv'),[cols.join(','),...lines].join('\n')+'\n')
const ink='#102B3D',gray='#415872',navy='#005C94',orange='#A44112',grid='#D7E0E7',zero='#2F424F'
const W=1520,H=820
const parts=['<svg xmlns="http://www.w3.org/2000/svg" width="'+W+'" height="'+H+'" viewBox="0 0 '+W+' '+H+'" role="img" aria-labelledby="title desc" xml:lang="zh-CN">','<title id="title">模糊球 Ising 两个能隙及其比值与精确谱的比较</title>','<desc id="desc">五次独立抽样的蒙特卡洛估计减去对应的 FuzzifiED 能隙或比值。横线为一倍统计标准误。橙色空心菱形标记同一投影时间的参考偏移。数值和误差见同目录 values.csv。</desc>','<rect width="100%" height="100%" fill="white"/>','<g font-family="Microsoft YaHei, Noto Sans CJK SC, sans-serif">']
function text(x,y,s,n=20,c=ink,anchor='start',weight=400){parts.push('<text x="'+x+'" y="'+y+'" font-size="'+n+'" font-weight="'+weight+'" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>')}
function line(x1,y1,x2,y2,c,w=1,pattern=''){parts.push('<line x1="'+x1+'" x2="'+x2+'" y1="'+y1+'" y2="'+y2+'" stroke="'+c+'" stroke-width="'+w+'" '+(pattern?'stroke-dasharray="'+pattern+'"':'')+'/>')}
function circle(x,y,r,c=navy){parts.push('<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="white" stroke-width="1.4"/>')}
function diamond(x,y,r=6){parts.push('<path d="M '+x+' '+(y-r)+' l '+r+' '+r+' -'+r+' '+r+' -'+r+' -'+r+' Z" stroke="'+orange+'" stroke-width="2.7" fill="white"/>')}
function errors(x,y,l,r){line(l,y,r,y,navy,3.3);for(const z of [l,r])line(z,y-6,z,y+6,navy,2.4);circle(x,y,6.8)}
function num(x,d=4){return (x<0?'−':'')+Math.abs(x).toFixed(d)}
const halfRange=ks=>{
  const a=all.filter(r=>ks.includes(r.observable))
  const extent=Math.max(...a.map(r=>Math.max(Math.abs(r.asymptotic_comparison.delta)+r.mc.se,Math.abs(r.projection.delta))))
  return Math.ceil(extent*1.12*10)/10
}
const energyLim=halfRange(['A','B']),ratioLim=halfRange(['R'])
const centers=[475,880,1285],half=169
text(48,58,'模糊球 Ising  |  两个能隙及其比值',34,ink,'start',700)
text(1472,55,'N = Nₑ = 5     h = 3.160     V₀ = 9.5     V₁ = 2.0',22,gray,'end',500)
errors(75,111,49,101);text(119,119,'蒙特卡洛估计 ± 1 个标准误',21)
diamond(483,111,7);text(504,119,'同一投影时间的 FuzzifiED 参考',21)
line(936,96,936,126,zero,2.3,'6 4');text(956,119,'FuzzifiED 精确谱给出的值（零线）',21)
line(46,148,1472,148,ink,1.7)
text(49,193,'阶段',23,ink,'start',700)
text(49,226,'总时长 β  /  层宽 Δτ',17,gray)
const y0=281,dy=82,top=240,bottom=top+5*dy
for(let i=0;i<5;i++){
  const r=stages[i].rows.A,y=y0+dy*i
  if(i%2===0)parts.push('<rect x="38" y="'+(y-41)+'" width="1444" height="82" fill="#F3F7FA"/>')
  text(49,y-4,tags[i],20,ink,'start',600)
  text(49,y+23,Number(r.beta).toFixed(1)+'   /   '+r.dt,18,gray)
}
for(let j=0;j<3;j++){
  const lim=j===2?ratioLim:energyLim, x=centers[j],f=fields[j],ref=stages[4].rows[f].asymptotic_ed.value
  text(x,192,labels[j],24,ink,'middle',700)
  text(x,224,'精确谱  '+num(ref,6),18,gray,'middle')
  for(let v of [-lim,-lim/2,0,lim/2,lim]){
     const xx=x+half*v/lim
     line(xx,top,xx,bottom,v?grid:zero,v?1.1:2,v?'':'6 5')
     text(xx,bottom+30,v?num(v,2):'0',18,gray,'middle')
  }
  for(let i=0;i<5;i++){
    const r=stages[i].rows[f],y=y0+i*dy
    const pos=x+half*r.asymptotic_comparison.delta/lim,rad=half*r.mc.se/lim
    errors(pos,y-9,pos-rad,pos+rad)
    diamond(x+half*r.projection.delta/lim,y+13)
  }
}
line(46,bottom,1472,bottom,ink,1.25)
text(677,716,'能隙减去精确谱参考值（能量单位）',20,ink,'middle',500)
text(1285,716,'比值减去参考值（无量纲）',20,ink,'middle',500)
text(48,761,'各态每阶段保留 512 次独立抽样，按 16 个区块估计统计误差。两项能隙共用基态，比值误差已计入协方差。',18,gray)
text(48,793,'蓝点与菱形沿纵向错开以便辨认。前两图共用横轴尺度，右图单独定标。每个阶段独立抽样，未合并数据。',18,gray)
parts.push('</g></svg>')
const svg=parts.join('\n')
fs.writeFileSync(path.join(out,'comparison.svg'),svg)
const render=async()=>{
 const info=await sharp(Buffer.from(svg),{density:144}).flatten({background:'white'}).png().toFile(path.join(out,'comparison.png'))
 await sharp(path.join(out,'comparison.png')).resize(1370).png().toFile(path.join(out,'preview.png'))
 const provenance={source:'../released-fine/comparison.json',source_sha256:digest,release_review_sha256:auth.review_sha256,stages:order,uncertainty:'MC paired delete-32 jackknife standard error. Gaps use independent sector quadrature. Ratio uses shared G covariance and linear propagation. Fieller endpoints in values.csv are 4-SE diagnostics.',axis:'MC minus asymptotic ED. Diamonds show finite ED minus asymptotic ED. Already recorded in signed comparison.',transformations:'Only coordinate mapping. No pooling, smoothing, fitting or omissions within vector-v1 including all corresponding frozen scalar stages. Previous versions documented separately.',audience:'N=5 project review. No journal specification assumed.',node:process.version,renderer:sharp.versions,info}
 fs.writeFileSync(path.join(out,'provenance.json'),JSON.stringify(provenance,null,2)+'\n')
 console.log('Rendered',info.width,info.height,lines.length,'observables')
}
render().catch(e=>{console.error(e);process.exitCode=1})
