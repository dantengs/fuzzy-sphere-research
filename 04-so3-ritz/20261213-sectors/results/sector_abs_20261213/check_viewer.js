const fs = require('node:fs'), assert = require('node:assert');
const page = fs.readFileSync('index.html','utf8'), ids = {};
const document = {getElementById(id) {
  assert.ok(page.includes('id="'+id+'"'));
  return ids[id] ||= {value:id==='kind'?'main':''};
}};
eval(page.split('<script>')[1].split('</script>')[0]);
let steps=0;
for (const kind of ['main','half','same','scale','direct_abs','pimh']){
  ids.kind.value=kind;
  ids.kind.onchange();
  const vals=Array.from(ids.level.innerHTML.matchAll(/value="([0-9.]+)"/g)).map(v=>v[1]);
  assert.equal(vals.length,{main:11,half:11,same:3,scale:3,direct_abs:4,pimh:4}[kind]);
  for(const t of vals){
    ids.level.value=t; ids.level.onchange();
    assert.ok(!/NaN|undefined|Infinity/.test(ids.values.innerHTML));
    const count=(ids.values.innerHTML.match(/<tr>/g)||[]).length;
    assert.equal(count,kind==='half'?6:kind==='pimh'||kind==='direct_abs'?([.32,1.92].includes(+t)?3:kind==='pimh'?9:6):9);
    steps++;
  }
}
assert.equal(ids.rep.innerHTML.match(/<tr>/g).length,8);
console.log(steps,'data views checked, additional repeat and slope tables',ids.rep.innerHTML.match(/<tr>/g).length,ids.gaps.innerHTML.match(/<tr>/g).length);
