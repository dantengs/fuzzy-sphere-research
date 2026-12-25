// Offline report for the authorized three-state table. No new estimates.
'use strict'
const fs=require('fs'),path=require('path'),crypto=require('crypto')
const read=p=>fs.readFileSync(path.join(__dirname,p),'utf8')
const sha=v=>crypto.createHash('sha256').update(v).digest('hex')
const report=read('released-fine/comparison.json')
const release=JSON.parse(read('fine-release.json').replace(/^\uFEFF/,''))
const lock=read('audit-fine/34078/locked.manifest')
const fig=read('figure/comparison.svg')
if(sha(lock)!==release.comparison_manifest || sha(read(release.independent_review))!==release.review_sha256 ||
   !lock.split('\n').some(s=>s.startsWith(sha(report)+'  ')&&s.endsWith('/report/comparison.json')) ||
   JSON.parse(read('figure/provenance.json')).source_sha256!==sha(report)) throw Error('Input lock')
const full=JSON.parse(report)
if(!full.final.stage_passed || full.final.ratio.projected_status!=='RESOLVED_POSITIVE_MC_RATIO') throw Error('Assessment')
const order=['pilot','warm','middle','long','fine']
const fields=['G','S','V','A','B','R']
const labels=['基态 0⁺','最低 0⁻','最低 1⁻','能隙 Δ₀','能隙 Δ₁','比值 Δ₁ / Δ₀']
const names=['初次试算','独立复核','延长投影','长投影','层宽减半']
const num=(v,d=5,sign=false)=>{if(!Number.isFinite(v)) throw Error("Invalid value")
 return (v<0?'−':sign&&v>0?'+':'')+Math.abs(v).toFixed(d)}
const quoteHtml=x=>x.replaceAll('&','&amp;').replaceAll('"','&quot;').replaceAll('<','&lt;')
const sections=order.map((s,i)=>{
 const st=full.stages[s], a=st.rows.A,fi=st.ratio.mc.fieller
 if(st.state!=='PASS')throw Error(s)
 const trs=fields.map((k,j)=>{
  const r=st.rows[k]
  return '<tr><th scope="row">'+labels[j]+'</th><td><b>'+num(r.mc.value)+'</b> ± '+num(r.mc.se)+'</td><td>'+num(r.finite_ed.value,7)+'</td><td>'+num(r.asymptotic_ed.value,7)+'</td><td>'+num(r.asymptotic_comparison.delta,5,true)+'</td></tr>'
 }).join('')
 return '<section class="phase" id="'+s+'" '+(i===4?'':'hidden')+'><h3>'+names[i]+'<span> β = '+a.beta.toFixed(1)+'　Δτ = '+a.dt+'　舍弃 '+a.discard+' 次　保留 '+a.keep+' 次</span></h3>'+
 '<div class="scroll"><table><thead><tr><th scope="col">观测量</th><th scope="col">MC ± 标准误</th><th scope="col">同一 β 的 ED</th><th scope="col">ED 本征结果</th><th scope="col">MC 减本征结果</th></tr></thead><tbody>'+trs+'</tbody></table></div>'+
 '<p class="caption">计入共享基态的四倍标准误 Fieller 区间为 <b>['+num(fi.lower,5)+', '+num(fi.upper,5)+']</b>。该区间用于检查比值的稳定性。</p></section>'
})
const buttons=order.map((s,i)=>'<button type="button" aria-controls="'+s+'" aria-pressed="'+(i===4)+'">'+names[i]+'</button>').join('')
const labelsTop=['最低 0⁻ 能隙 Δ₀','最低 1⁻ 能隙 Δ₁','能隙比 Δ₁ / Δ₀']
const headline=['A','B','R'].map((k,i)=>{const r=full.stages.fine.rows[k]
 return '<div><dt>'+labelsTop[i]+'</dt><dd>'+num(r.mc.value,4)+' <small>± '+num(r.mc.se,4)+'</small></dd><dt>ED 本征参考　'+num(r.asymptotic_ed.value,6)+'</dt></div>'
}).join('')
const template=read('spectrum_view.html.in')
const html=template.replace('@SUMMARY@',headline).replace('@BUTTONS@',buttons).replace('@TABLES@',sections.join('\n')).replace('@GRAPH@',()=>fig).replace('@DIGEST@',quoteHtml(sha(report)))
fs.writeFileSync(path.join(__dirname,process.argv[2]||'N5_SPECTRUM_ZH.html'),html,{flag:'wx'})
