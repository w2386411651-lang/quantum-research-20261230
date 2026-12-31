"""Offline checks for synthesis.html, using standard Python and optionally Node.js."""
import argparse
from fractions import Fraction as F
from html.parser import HTMLParser
import json
import math
from pathlib import Path
import random
import re
import shutil
import subprocess


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = {}
        self.refs = set()
        self.count = 0
        self.script = ''
        self.in_script = False
        self.csp = ''

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        assert tag not in ('iframe', 'img', 'video', 'object', 'embed', 'link', 'base', 'form')
        assert not set(a).intersection(('src', 'srcset', 'action', 'href', 'poster', 'xlink:href'))
        assert not any(k.startswith('on') for k in a)
        if 'id' in a:
            assert a['id'] not in self.ids
            self.ids[a['id']] = a.get('value', '')
        for k in ('aria-labelledby', 'aria-describedby', 'for'):
            self.refs.update(a.get(k, '').split())
        if tag == 'meta' and a.get('http-equiv') == 'Content-Security-Policy':
            self.csp = a['content']
        if tag == 'script':
            self.in_script = True
            self.count += 1

    def handle_endtag(self, tag):
        if tag == 'script':
            self.in_script = False

    def handle_data(self, text):
        if self.in_script:
            self.script += text


def read_page():
    page = Page()
    raw = Path(__file__).with_name('synthesis.html').read_text(encoding='utf-8')
    page.feed(raw)
    page.close()
    assert page.count == 1 and page.refs <= page.ids.keys()
    assert "default-src 'none'" in page.csp and "base-uri 'none'" in page.csp
    assert not re.search(r'@import|\burl\s*\(|https?://', raw, re.I)
    assert not re.search(r'\b(fetch|XMLHttpRequest|eval|import|WebSocket|require|innerHTML)\b', page.script)
    assert set(re.findall(r'\$\("([A-Za-z0-9]+)"\)', page.script)) <= page.ids.keys()
    for term in ('5 − 2√3', '5 + 2√3', '1/13', 'Deutsch–Jozsa', '奇素数', '5, 12',
 '−12, 5', 'RuoyuLiu', 'AI', 'H ⊗ H', '待独立复核'):
        assert term in raw
    return page


def vector_table():
    # (5-2 sqrt(3))*(5+2 sqrt(3)) / 13^2.
    assert F(5**2-3*2**2, 13**2) == F(1, 13)
    assert (3**2-2**2, 2*3*2) == (5, 12)
    assert 5**2+12**2 == 13**2
    a = math.acos(math.sqrt((5-2*math.sqrt(3))/13))
    b = math.acos(math.sqrt((5+2*math.sqrt(3))/13))
    angles = [0.]
    for op in 'XBXAXBXA':
        old = angles[-1]
        angles.append(math.pi/2-old if op == 'X' else old+(a if op == 'A' else b))
    return [[math.cos(u), math.sin(u)] for u in angles]


def power_table():
    rng = random.Random(13)
    ns = sorted(set(range(2, 4097, 2)) | {2*13**k for k in range(1, 8)} |
                {10**9, 2*499999993, 2*3**16, 2*13**3*17**2} |
                {2*rng.randrange(1, 500000001) for _ in range(64)})
    assert ns[-1] == 10**9
    # Build a prime sieve independently of the page's factorization.
    stop = math.isqrt(ns[-1])+1
    sieve = [True]*(stop+1)
    for i in range(2, math.isqrt(stop)+1):
        if sieve[i]:
            for j in range(i*i, stop+1, i):
                sieve[j] = False
    primes = [p for p in range(3, stop+1) if sieve[p]]
    rows = []
    for n in ns:
        rem = n // (n & -n)
        q = q13 = 1
        for p in primes:
            if p*p > rem:
                break
            if rem % p:
                continue
            power = p
            while rem % (power*p) == 0:
                power *= p
            rem //= power
            q = max(q, power)
            if p != 13:
                q13 = max(q13, power)
        q = max(q, rem)
        if rem != 13:
            q13 = max(q13, rem)
        rows.append([n, q, q13])
    assert [26, 13, 1] in rows and [338, 169, 1] in rows and [390, 13, 5] in rows
    return rows


BEFORE = r"""
const check = (ok, msg) => { if(!ok) throw new Error(msg); };
function element(value=''){
  return {value, textContent:'',children:[],attrs:{},events:{},style:{},hidden:false,disabled:false,
    setAttribute(k,v){this.attrs[k]=v},
    addEventListener(t,f){this.events[t]=f},
    appendChild(c){this.children.push(c)},
    click(){check(!this.disabled,'disabled click');this.events.click()}
  }
}
const nodes=Object.fromEntries(Object.entries(input.ids).map(([id,x])=>[id,element(x)]));
const document={getElementById(id){check(id in nodes,'Missing id '+id);return nodes[id]},
                createElement(){return element()}};
"""
AFTER = r"""
check(pos===8&&mode===2&&$('length').value==='26','initial state');
check($('n0').textContent==='13 次'&&$('n2').textContent==='1 次','initial answer');
check($('exact').textContent==='(5, 12) / 13','final vector');
check(keys.length===8&&keys.map(x=>x.textContent).join('')==='XBXAXBXA','gate labels');
$('reset').click();
for(let i=0;i<=8;i++){
 if(i)$('next').click();
 check(pos===i&&$('prev').disabled===(i===0)&&$('next').disabled===(i===8),'controls');
 const u=column(i), expected=input.angles[i];
 check(u.every((x,j)=>Math.abs(x-expected[j])<1e-12),'angle at '+i);
 const degrees=Number($('arrow').attrs.transform.match(/rotate\(([^ ]+)/)[1]);
 const rad=-degrees*Math.PI/180;
 check(Math.abs(Math.cos(rad)-u[0])+Math.abs(Math.sin(rad)-u[1])<1e-12,'arrow');
 check($('coords').textContent==='('+u[0].toFixed(4)+', '+u[1].toFixed(4)+')','coordinates');
}
$('prev').click();check(pos===7,'previous');
keys.forEach((key,i)=>{key.click();check(pos===i+1&&key.attrs['aria-pressed']==='true','direct selection')});
for(const [n,baseQ,dualQ] of input.rows){
 for(const j of [0,1,2]){
  const c=compute(String(n),j);
  check(c.q===(j===2?dualQ:baseQ),'bad query count '+n);
  check(c.factors.reduce((a,[p,e,m])=>a*(p**e===m?m:0),1)===n,'factorization '+n);
 }
}
for(const shortcut of shortcuts){
 shortcut.click();
 check($('length').value===shortcut.textContent,'preset');
 for(let j=0;j<3;j++){
  $(models[j]).click();
  check(mode===j&&!$('answer').hidden&&$('focus').textContent.includes($('n'+j).textContent),'choice');
 }
}
for(const s of ['','1','3','-8','2.5','2e4','1000000002','10000000000','NaN','<x>']){
 $('length').value=s;$('length').events.input();
 check($('answer').hidden&&$('error').textContent&&$('length').attrs['aria-invalid']==='true','bad input');
}
$('length').value='338';$('length').events.input();
check(!$('answer').hidden&&!$('error').textContent&&$('reason').textContent.includes('168'),'recover');
check($('bar2').style.width===(100/169)+'%','bar');
console.log('Node: all 9 states, 3 menus, '+input.rows.length+' lengths and input handling passed.');
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--require-node', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions must be enabled.')
    page = read_page()
    data = dict(ids=page.ids, angles=vector_table(), rows=power_table())
    print('Offline HTML, rational endpoint and factor checks passed.')
    exe = shutil.which('node')
    if not exe:
        if args.require_node:
            parser.error('Node.js is required.')
        print('Node unavailable. Page behavior was not tested.')
        return
    src = '"use strict";const input='+json.dumps(data)+';\n'+BEFORE+page.script+AFTER
    subprocess.run([exe, '-'], input=src.encode('utf-8'), check=True, timeout=30)


if __name__ == '__main__':
    main()
