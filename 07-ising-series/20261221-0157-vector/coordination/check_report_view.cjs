'use strict'
const {chromium}=require('playwright'),fs=require('fs'),path=require('path')
const {pathToFileURL}=require('url')
const data=JSON.parse(fs.readFileSync(path.join(__dirname,'released-fine','comparison.json'),'utf8'))
const fields=['G','S','V','A','B','R']
const stages=['pilot','warm','middle','long','fine']
const assert=require('node:assert/strict')
const fmt=(x,p,sign=false)=>(x<0?'−':sign&&x>0?'+':'')+Math.abs(x).toFixed(p)
async function check(){
 const browser=await chromium.launch({headless:true,executablePath:'C:/Program Files/Google/Chrome/Application/chrome.exe',args:['--disable-background-networking']})
 try {
 for (const w of [1300,390,320]) {
 const p=await browser.newPage({viewport:{width:w,height:w===1300?1020:860}})
 const bad=[]
 await p.route(/^https?:/,rt=>{bad.push(rt.request().url());rt.abort()})
 p.on('pageerror',e=>bad.push(e.message))
 await p.goto(pathToFileURL(path.join(__dirname,'N5_SPECTRUM_ZH.html')).href)
 assert.equal(await p.locator('section:visible').getAttribute('id'),'fine')
 assert.equal(await p.locator('svg').count(),1)
 assert.equal(await p.locator('svg circle').count(),16)
 for(const id of [...stages,'fine']){
  await p.locator('button[aria-controls="'+id+'"]').click()
  assert.equal(await p.locator('section:visible').count(),1)
  assert.equal(await p.locator('section:visible').getAttribute('id'),id)
  assert.equal(await p.locator('button[aria-pressed=true]').getAttribute('aria-controls'),id)
  const rr=await p.locator('section:visible tbody tr').evaluateAll(rows=>rows.map(tr=>Array.from(tr.querySelectorAll('td'),cell=>cell.innerText)))
  for(const [j,k] of fields.entries()){
    const v=data.stages[id].rows[k]
    assert.deepEqual(rr[j],[fmt(v.mc.value,5)+' ± '+fmt(v.mc.se,5),fmt(v.finite_ed.value,7),fmt(v.asymptotic_ed.value,7),fmt(v.asymptotic_comparison.delta,5,true)])
  }
  assert.ok(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth))
 }
 const links=await p.locator('a').evaluateAll(a=>a.map(t=>t.getAttribute('href')))
 for(const l of links)assert.ok(fs.existsSync(path.join(__dirname,l)))
 assert.deepEqual(bad,[])
 await p.evaluate(()=>window.scrollTo(0,0))
 if(w!==320)await p.screenshot({path:path.join(__dirname,'qa-view-'+w+'.png'),fullPage:false})
 console.log(w,'5 stages and terminal view, rows and links match, no overflow, offline')
 await p.close()
 }
 }finally{await browser.close()}
}
check().catch(e=>{console.error(e);process.exitCode=1})
