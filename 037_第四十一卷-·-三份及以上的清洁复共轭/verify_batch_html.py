"""Check the offline batch exhibit. Standard library, optional Node.js."""
import argparse
import json
from pathlib import Path
import re
import shutil
import subprocess


HARNESS = """
const nodes=Object.fromEntries(test.ids.map(id=>[id,{
 style:{},setAttribute(k,v){this[k]=v},scrollIntoView(){this.seen=true}
}]));
const document={getElementById(id){if(!nodes[id])throw Error(id);return nodes[id]}};
function check(cond,label){if(!cond) throw Error(label)}
"""
CHECK = r"""
check(d===4&&r===2&&$('number').textContent==='6','default');
for(const [x,n,label,cost,record,start] of test.cases){
 $('d'+x).onclick();
 $('copies').value=String(n);$('copies').oninput();
 const msg=x+' / '+n;
 const open=label.includes('或');
 check($('number').textContent===label,msg);
 check($('status').textContent.includes('尚未判定')===open,msg);
 check($('d'+x)['aria-pressed']==='true'&&$('amount').textContent===n+' 份',msg);
 check($('minus').disabled===(n===1)&&$('plus').disabled===(n===64),msg);
 check($('scale').textContent.includes('共 '+cost+' 次'),msg);
 const pct=k=>parseFloat($(k).style.width);
 check(Math.abs((pct('solid')+pct('extra'))*cost/100-Number(label.split(' ').pop()))<1e-8,msg);
 check((pct('extra')>0)===open,msg);
 check(record?$('record').textContent.includes('最少 '+record+' 次'):!/\d/.test($('record').textContent),msg);
 $('jump').onclick();check(r===start,msg);
 $('single').onclick();$('plus').onclick();check(r===2,msg);
 $('minus').onclick();check(r===1,msg);
}
$('keep').onclick();check($('record').seen&&$('record').textContent.includes('5 次'),'keep');
$('two').onclick();check($('number').textContent==='6','two');
$('one').onclick();check($('number').textContent==='7','one');
console.log('PASS Node: all '+test.cases.length+' cases, thresholds, bars and buttons');
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--require-node', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions required')
    html = Path(__file__).with_name('batch.html').read_text(encoding='utf-8')
    ids = re.findall(r' id="([^"]+)"', html)
    assert len(set(ids)) == len(ids)
    assert "default-src 'none'" in html
    assert not re.search(r'https?://|@import|url\(|\bsrc=|fetch\(', html)
    assert re.findall(r'href="([^"]*)"', html) == ['batch.pdf']
    assert [a.count('<i>') for a in re.findall(r'<div class="dots".*?</div>', html)] == [7, 6, 5]
    script, = re.findall(r'<script>(.*?)</script>', html, re.S)
    cases = []
    for d, single, record, start in [(2,1,1,1),(4,7,5,2),(8,15,9,10),
                                      (16,31,17,26),(32,63,33,58)]:
        for n in range(1, 65):
            base = (d-1)*n
            label = str(single if n == 1 else base)
            if 1 < n < start:
                label += ' 或 '+str(base+d)
            cases.append([d,n,label,single*n,record if n == 1 else None,start])
    print('PASS offline structure and query marks')
    node = shutil.which('node')
    if not node:
        if args.require_node:
            parser.error('Node.js required')
        print('Node.js unavailable, interactive checks skipped')
        return
    src = 'const test='+json.dumps(dict(ids=ids,cases=cases))+';\n'+HARNESS+script+CHECK
    subprocess.run([node, '-'], input=src.encode('utf-8'), check=True, timeout=20)


if __name__ == '__main__':
    main()
