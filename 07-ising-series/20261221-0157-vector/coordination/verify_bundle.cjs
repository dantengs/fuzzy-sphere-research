const fs=require('fs'),path=require('path'),assert=require('node:assert/strict'),crypto=require('crypto'),JSZip=require('jszip')
const sha=b=>crypto.createHash('sha256').update(b).digest('hex')
const archive='N5_Ising_20261221',folder=archive+'/',spectrum='.coordination/ising-vector-20261221/',baseline='.coordination/ising-onegap-20261221-boundary/'
const bytes=fs.readFileSync(archive+'.zip')
;(async()=>{
 assert.equal(sha(bytes),fs.readFileSync(archive+'.zip.sha256','utf8').split(/\s+/)[0])
 const zip=await JSZip.loadAsync(bytes,{checkCRC32:true})
 const keys=Object.keys(zip.files)
 for(const n of keys){assert.ok(n.startsWith(folder)); assert.ok(!n.includes('..')&&!n.includes('\\')&&!n.includes('events.jsonl'))}
 const data=async n=>{const f=zip.file(folder+n);assert.ok(f,n);return f.async('nodebuffer')}
 const txt=async n=>(await data(n)).toString('utf8').replace(/^\uFEFF/,'')
 const json=async n=>JSON.parse(await txt(n))
 const manifest=(await txt('SHA256SUMS.txt')).trim().split('\n')
 assert.equal(keys.length,manifest.length+1)
 for (const rec of manifest){const [,hash,n]=/^([a-f0-9]{64})  (.+)$/.exec(rec);assert.equal(sha(await data(n)),hash)}
 for (const n of ['index.html','README.md'])for(const m of (await txt(n)).matchAll(/(?:href="|\]\()([^")]+)["\)]/g))assert.ok(zip.file(folder+m[1]),m[1])
 const g=await json(spectrum+'released-fine/comparison.json'),s=await json(baseline+'released-fine/comparison.json')
 const rows=(await txt(spectrum+'figure/values.csv')).trim().split(/\r?\n/)
 const columns=rows.shift().split(',')
 assert.equal(rows.length,30)
 const pairs=new Set()
 for(const line of rows){
  const a=line.split(',')
  assert.equal(a.length,columns.length)
  const [stage,field]=a,rec=g.stages[stage],r=rec.rows[field]
  const key=stage+' '+field;assert.ok(!pairs.has(key));pairs.add(key)
  const fields=[r.stage,r.observable,r.beta,r.dt,r.discard,r.keep,r.mc.value,r.mc.se,r.finite_ed.value,r.finite_ed.uncertainty,r.asymptotic_ed.value,r.asymptotic_ed.uncertainty,r.finite_comparison.delta,r.asymptotic_comparison.delta,r.projection.delta,r.projection.uncertainty,r.finite_comparison.passed,r.stage_difference?.delta??'',r.stage_difference?.se??'',field==='R'?rec.ratio.mc.fieller.lower:'',field==='R'?rec.ratio.mc.fieller.upper:'']
  assert.deepEqual(a,fields.map(String))
 }
 for (const stage of ['pilot','warm','middle','long','fine']){
  const sr=(await json(spectrum+'matched-scalar/'+stage+'/comparison.json')).stages[stage]
  assert.deepEqual(sr,s.stages[stage])
  assert.deepEqual(sr.rows,g.stages[stage].input_report.scalar_rows)
  for (const [field,raw]of [['G','even'],['S','odd'],['V','vector']]){
   const prefix=(field==='V'?spectrum:baseline)+'released-fine/'+stage+'/'
   const summary=(await json(prefix+'summary.json'))[raw]
   const trial=field==='V'?g.stages[stage].input_report.trial:sr.trials[raw]
   for(const f of ['E','D_reduced','K_reduced','K','Z']) assert.equal(summary[f],trial.reconstructed[f])
   const center=trial.windows.main.energy
   assert.equal(center.value,g.stages[stage].rows[field].mc.value)
   assert.equal(center.se,g.stages[stage].rows[field].mc.se)
   if(summary.E!==center.value)console.log('Two stored rounding paths',stage,raw,summary.E,center.value)
   assert.equal((await txt(prefix+raw+'.jsonl')).trim().split(/\r?\n/).length,stage==='pilot'?576:640)
  }
 }
 assert.deepEqual(g.final.scalar_final,s.final)
 for(const [f,ref] of [[spectrum+'mc_source-b451251.tar','archive'],[spectrum+'ed_source-d138b4d.tar','ed_archive']]){
 const hh=(await json(spectrum+'RUN_N5.json'))[ref]
 assert.equal(sha(await data(f)),hh)
 }
 assert.equal(sha(await data(baseline+'mc_source-a8d64d4.tar')),(await json(baseline+'RUN_N5.json')).archive)
 console.log('Archive verified',keys.length,'files, readback, hashes, report links, solver archives, 5 locked scalar prefixes, 15 raw files and 30 CSV rows')
})().catch(e=>{console.error(String(e).slice(0,900));process.exitCode=1})
