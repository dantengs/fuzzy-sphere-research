// Offline QA of a static engineering report. No computation or external data.
const {chromium}=require("playwright");
const fs=require("node:fs"), path=require("node:path"), assert=require("node:assert/strict");
const {pathToFileURL}=require("node:url");
const base=path.resolve(__dirname,".."), url=pathToFileURL(path.join(base,"Ising_speed.html")).href;
async function run(){
 const browser=await chromium.launch({headless:true,executablePath:"C:/Program Files/Google/Chrome/Application/chrome.exe",args:["--disable-background-networking"]});
 try{
  const errors=[];
  for(const width of [1300,390]){
   const page=await browser.newPage({viewport:{width,height:940},offline:true});
   page.on('pageerror',e=>errors.push(e.message));
   page.on('request',r=>{if(!r.url().startsWith("file:"))errors.push(r.url())});
   await page.goto(url);
   await page.evaluate(()=>document.fonts.ready);
   assert.equal(await page.locator("nav button").count(),5);
   assert.equal(await page.locator("article:visible").count(),1);
   assert.equal(await page.locator(".line:visible").count(),6);
   assert.equal(await page.locator("aside:visible").count(),1);
   await page.screenshot({path:path.join(base,'view_'+width+'.png'),fullPage:true});
   for(const id of ['direct','process','main','sample','draw']){
    const button=page.locator('button[aria-controls="'+id+'"]');
    await button.press('Enter');
    assert.equal(await button.getAttribute("aria-pressed"),'true');
    assert.equal(await page.locator('#'+id+':visible').count(),1);
    assert.equal(await page.locator("article:visible").count(),1);
    assert.equal(await page.locator("aside:visible").count(),Number(id==='direct'));
    for(const summary of await page.locator('article:visible summary').all())await summary.click();
    assert.equal(await page.locator("article:visible tbody th:visible").count(),8);
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);
    const bars=await page.locator('article:visible .track span').evaluateAll(nodes=>nodes.map(x=>[x.offsetWidth,x.parentNode.offsetWidth]));
    assert.ok(bars.every(([v,max])=>v>0&&v<=max));
   }
   await page.reload();
   assert.equal(await page.locator("#draw:visible").count(),1);
   await page.close();
   console.log("Checked "+width+"px, tabs, all rows, bars, URL fragment and overflow");
  }
  const alt=await browser.newPage({javaScriptEnabled:false,offline:true});
  await alt.goto(url);
  assert.equal(await alt.locator("article:visible").count(),5);
  await alt.close();
  assert.deepEqual(errors,[]);
  console.log("No external requests, script errors or missing fallback sections");
 }finally{await browser.close();}
}
run().catch(e=>{console.error(e);process.exitCode=1});
