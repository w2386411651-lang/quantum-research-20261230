"""Verify the standalone data and test page logic with Node.js."""
import json, csv, subprocess, shutil
from pathlib import Path

root=Path(__file__).resolve().parent
def check():
    html=(root/'peaks.html').read_text(encoding='utf-8')
    assert html.count('<script>')==html.count('</script>')==1
    js=html.split('<script>')[1].split('</script>')[0]
    assert 'fetch(' not in js and '<script src' not in html
    embedded=json.loads(js.split('const data=')[1].split(';')[0])
    def table(n):
        with (root/n).open(encoding='ascii',newline='') as f:return list(csv.reader(f))[1:]
    alpha=table('grid-alpha.csv')
    first=table('grid-first.csv')
    assert len(embedded)==len(first)==len(alpha)==86
    for info,a,r in zip(embedded,alpha,first):
        assert info==r+[a[2]] and info[:2]==a[:2] and a[2].startswith(r[2])
    print("PASS: embedded tables, 86 certified grid parameters")
    if not shutil.which('node'):
        print('Node.js unavailable, skipped UI logic tests')
        return
    stubs="""
const assert=require('node:assert/strict');
const nodes=new Map();
const document={getElementById(id){
 if(!nodes.has(id))nodes.set(id,{value:'',innerHTML:'',textContent:'',focus(){},addEventListener(k,h){this[k]=h}});
 return nodes.get(id)
}};
"""
    tests="""
assert.equal(active[1],'50');
$('example').onclick();assert.equal(scale.value,'19289');
for(const a of data){
 round.value=a[0]; setK(a[1]);assert.equal(active,a);
 assert($('rows').innerHTML.includes(a[6]));
 assert($('rows').innerHTML.includes(a[9]));
 assert($('headline').innerHTML.includes(Number(a[5]).toLocaleString('en-US')));
 assert($('plot').innerHTML.includes('data-k="'+a[1]+'"'));
 for(const q of [1n,2n,3n,BigInt(a[4]),BigInt(a[5]),BigInt(a[4])+2n,10n**50n+57n,max-1n,max]){
  scale.value=String(q);scale.oninput();
  const [l,r]=rangeOf(a,q);
  assert.equal(r,l+1n);
  const B=BigInt(a[14].substring(2)),D=10n**215n;
  assert(l*D<=q*B&&q*(B+1n)<=r*D);
  assert($('calc').innerHTML.includes(String(12n*q-r)));
  assert($('calc').innerHTML.includes(String(q+l)));
  assert.equal($('next').disabled,q===max);assert.equal($('prev').disabled,q===1n);
 }
 $('back').onclick();$('prev').onclick();$('next').onclick();assert.equal(scale.value,a[5]);
}
for(const s of ['','0','-2','1e19','1.5','Infinity',String(max+1n)]){
 assert.equal(readQ(s),null);scale.value=s;scale.oninput();assert($('next').disabled&&$('prev').disabled)
}
$('plot').click({target:{getAttribute:()=> '50'}});assert.equal(active[5],'63');
$('plot').keydown({target:{getAttribute:()=> '68'},key:'Enter',preventDefault(){}});assert.equal(active[5],'81');
console.log("PASS: 86 rows, 774 exact grid inputs, invalid inputs, click and keyboard handlers");
"""
    subprocess.run(['node','-'],input=stubs+js+tests,encoding='utf-8',check=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    check()
