// Local export of reviewed documents and authorized result files. No solvers.
'use strict'
const fs=require('fs'),path=require('path'),crypto=require('crypto'),JSZip=require('jszip')
const sha=x=>crypto.createHash('sha256').update(x).digest('hex')
const base=path.resolve(__dirname,'../..'),store=new Map()
const umbrella='N5_Ising_20261221'
const root='.coordination/ising-onegap-20261221',v='.coordination/ising-vector-20261221',b=root+'-boundary',z=root+'-series',y=root+'-r2'
const roots=[v,b,z,y,root,...['onegap-mc','onegap-symmetry','onegap-series','onegap-boundary','vector-mc'].map(k=>'.worktrees/ising-'+k+'/experiments/ising_mc_benchmark'),...['onegap-fuzzified','vector-fuzzified'].map(k=>'.worktrees/ising-'+k+'/experiments/ising_fuzzified_benchmark')]
const rel=f=>path.relative(base,path.resolve(base,f)).split(path.sep).join('/')
const safe=f=>{
 const n=rel(f)
 if(!roots.some(x=>n===x||n.startsWith(x+'/'))||n.includes('..')||/events\.jsonl|request\.txt|stderr\.log|\.git\b|__pycache__|\.draft|\.env$|\.zip$|\.key$/i.test(n))throw Error('Outside scope '+n)
 return n
}
function put(file){
 let n=safe(file)
 if(store.has(n))return
 let f=path.join(base,n)
 if(fs.lstatSync(f).isSymbolicLink())throw Error('Link '+n)
 if(fs.statSync(f).isDirectory()){
  if(n.startsWith('.worktrees/'))return
  if(!/\/(released-(fine|pilot)|audit-(fine|pilot)|figure|matched-scalar)(\/|$)/.test(n))throw Error('Directory '+n)
  for(const name of fs.readdirSync(f))put(n+'/'+name)
  return
 }
 const data=fs.readFileSync(f)
 store.set(n,data)
 if(n.endsWith('.md'))for(const m of data.toString().matchAll(/\]\(([^)]+)\)/g)){
  const href=m[1].split('#')[0]
  if(!href||/^https?:/.test(href))continue
  put(path.posix.join(path.posix.dirname(n),href))
 }
}
const files=(dir,list)=>list.split(/\s+/).filter(Boolean).forEach(p=>put(dir+'/'+p))
files(v,'N5_SPECTRUM_ZH.md N5_SPECTRUM_ZH.html CODE_TREE.md METHOD_ZH.md figure audit-fine audit-fine.sha256 released-fine matched-scalar one_task.sbatch ed_step.sh fine-release.json precheck.json final-review-status.json v1-src-local.sha256 check_compare_boundary.py check_vector_inference.py build_spectrum.cjs spectrum_view.html.in')
for(const row of fs.readFileSync(path.join(base,v,'v1-src-local.sha256'),'utf8').trim().split(/\r?\n/)){
 let [_,h,n]=/^([a-f0-9]{64})  review\/(.+)$/.exec(row)
 put(v+'/'+n)
 if(sha(store.get(v+'/'+n))!==h)throw Error('Source '+n)
}
for (const s of ['precheck','pilot','warm','middle','long'])put(v+'/vector-gate-'+s+'-final.txt')
files(b,'released-fine audit-fine audit-fine.sha256 figure fine-release.json precheck.json final-review-status.json boundary-source-review-final.txt boundary-verifier-review-final.txt boundary-comparison-review-final.txt boundary-theory-review-final.txt boundary-stream-review-final.txt')
files(root,'released-pilot audit-pilot audit-pilot.sha256 ed-review-status.json ed-b1-review-status.json ed-execution-status.json')
files(y,'released-pilot mc_source-c526b83.tar pilot-release.json')
files(z,'released-pilot pilot-release.json audit-pilot audit-pilot.sha256')
files(roots[9],'boundary.py series.py test_series.py')
files(roots[6],'onegap.py ground.py physics.py estimates.py')
files(roots[7],'physics.py')
files(roots[8],'series.py test_series.py')
for(const d of [v,b,root,y,z]){
 let prefix=d+'/released-'+([b,v].includes(d)?'fine':'pilot')+'/'
 for(const rec of store.get(prefix+'sha256.txt').toString().trim().split(/\r?\n/)){
  const [_,h,n]=/^([A-Fa-f0-9]{64})  (.*)$/.exec(rec)
  if(sha(store.get(prefix+n))!==h.toLowerCase())throw Error('Released file '+n)
 }
}
for(const d of [v,b,z,root]){
 const prefix=d+'/audit-'+([b,v].includes(d)?'fine':'pilot')
 for(const rec of store.get(prefix+'.sha256').toString().trim().split(/\r?\n/)){
  const [_,h,n]=/^([A-Fa-f0-9]{64})  review\/(.*)$/.exec(rec)
  if(sha(store.get(d+'/'+n))!==h.toLowerCase())throw Error('Audit '+n)
 }
}
for(const [f,data] of store){
 if(f.endsWith('.md')||f.endsWith('.html')){
  let pat=f.endsWith('.md')?/\]\(([^)]+)\)/g:/href="([^"]+)"/g
  for (const m of data.toString().matchAll(pat)){
   if(/^https?:|^#/.test(m[1]))continue
   let dest=path.posix.join(path.posix.dirname(f),m[1].split('#')[0])
   if(!store.has(dest)&&![...store.keys()].some(x=>x.startsWith(dest.replace(/\/$/,'')+'/')))throw Error('Broken '+f+' '+m[1])
  }
 }
}
const intro=store.get(v+'/N5_SPECTRUM_ZH.html').toString().replaceAll('href="','href="'+v+'/')
store.set('index.html',Buffer.from(intro))
store.set('README.md',fs.readFileSync(path.join(__dirname,'BUNDLE_ZH.md')))
const sorted=[...store.keys()].sort()
store.set('SHA256SUMS.txt',Buffer.from(sorted.map(n=>sha(store.get(n))+'  '+n).join('\n')+'\n'))
console.log(store.size,'files, total uncompressed',Array.from(store.values()).reduce((s,x)=>s+x.length,0))
if(process.argv[2]==='--check')process.exit(0)
async function zip(){
 const obj=new JSZip()
 for(const [n,v]of store)obj.file(umbrella+'/'+n,v,{binary:true,createFolders:false})
 const buffer=await obj.generateAsync({type:'nodebuffer',compression:'DEFLATE',compressionOptions:{level:7}})
 const target=path.join(__dirname,umbrella+'.zip')
 fs.writeFileSync(target,buffer,{flag:'wx'})
 const back=await JSZip.loadAsync(fs.readFileSync(target),{checkCRC32:true})
 if(Object.keys(back.files).length!==store.size)throw Error('File count')
 for(const [n,v]of store)if(!(await back.file(umbrella+'/'+n).async('nodebuffer')).equals(v))throw Error('Readback '+n)
 console.log('Verified full archive',sha(buffer),buffer.length)
 fs.writeFileSync(target+'.sha256',sha(buffer)+'  '+path.basename(target)+'\n',{flag:'wx'})
}
zip().catch(e=>{console.error(e);process.exitCode=1})
