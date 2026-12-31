"""Test embedded data and execute page logic in a small DOM harness."""
from pathlib import Path
import csv,json,subprocess,shutil
root=Path(__file__).resolve().parent
def run():
    if not __debug__:raise SystemExit("Keep assertions enabled")
    h=(root/'band.html').read_text('utf8')
    assert '<script src' not in h and 'fetch(' not in h
    js=h.split('<script>')[1].split('</script>')[0]
    data=json.loads(js.split('const data=')[1].split(';')[0])
    rows=list(csv.reader((root/'band-four.csv').read_text().splitlines()))[1:]
    assert data==rows and len(rows)==946 and sum(int(x[0])%2 for x in rows)==598
    if not shutil.which('node'):
        print("Data OK; Node.js unavailable, page events skipped")
        return
    stubs="""
const assert=require("node:assert/strict"),elements={}
const document={getElementById(x){return elements[x]??={value:({limit:'4000',axis:'ratio',metric:'4'})[x]??''}}}
"""
    tests="""
assert.equal(shown.length,946);assert.equal(current,0)
for(let r of rows){
 pick.value=String(r.i);pick.onchange()
 assert.equal(current,r.i)
 assert.equal($('key').textContent,r.m+" / "+r.n)
 assert.equal($('dec').textContent,r.g)
 assert.equal($('prob').textContent,r.p)
 assert.equal(r.m%2===0,r.g==='0')
 assert(svg.innerHTML.includes(r.m+'/'+r.n))
 assert(!/NaN|undefined|Infinity/.test(svg.innerHTML))
}
$('reset').onclick();assert.equal(current,0)
for(let a of ['n','ratio'])for(let m of ['3','4'])for(let n of [12,837,839,841,2000,4000]){
 lim.value=String(n);lim.oninput();axis.value=a;axis.onchange();metric.value=m;metric.onchange()
 assert.equal(shown.length,rows.filter(r=>r.n<=n).length)
 assert(!/NaN|undefined|Infinity/.test(svg.innerHTML))
 if(n<839)assert($('next').disabled && $('prev').disabled)
}
svg.onclick({target:{getAttribute:()=>'1'}})
assert.equal(current,1)
$('prev').onclick()
$('next').onclick()
assert.equal(current,1)
console.log('PASS: all 946 ratios, 24 chart settings, selection, stepping and reset')
"""
    subprocess.run(['node','-'],input=stubs+js+tests,encoding='utf8',check=True)
if __name__=='__main__':run()
