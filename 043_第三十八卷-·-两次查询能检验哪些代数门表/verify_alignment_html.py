"""Offline checks for alignment.html, Python 3.10+.

python -B verify_alignment_html.py --require-node

Independent exact arithmetic, no network, no external packages. Node.js
is optional unless --require-node is passed.
"""
import argparse
from fractions import Fraction as Q
from html.parser import HTMLParser
from math import comb
from itertools import combinations, product
import json
from pathlib import Path
import re
import shutil
import subprocess


class Local(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.refs = {}, set()
        self.js, self.css, self.mode = "", "", None
        self.scripts = 0
        self.csp = ""

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        assert tag not in {"link", "base", "iframe", "img", "form", "embed", "object"}
        assert not {"src", "srcset", "action", "data", "poster", "xlink:href"}.intersection(a)
        assert not any(name.startswith("on") for name in a)
        if "id" in a:
            assert a["id"] not in self.ids
            self.ids[a["id"]] = a
        if "href" in a:
            assert a["href"].startswith("#")
            self.refs.add(a["href"][1:])
        for key in ("for", "aria-labelledby", "aria-describedby"):
            self.refs.update(a.get(key, "").split())
        if tag in ("script", "style"):
            self.mode = tag
            self.scripts += tag == "script"
        if tag == "meta" and a.get("http-equiv") == "Content-Security-Policy":
            self.csp = a["content"]

    def handle_endtag(self, tag):
        if tag == self.mode:
            self.mode = None

    def handle_data(self, value):
        if self.mode == "script":
            self.js += value
        if self.mode == "style":
            self.css += value


def inspect_html():
    page = Local()
    raw = Path(__file__).with_name("alignment.html").read_text(encoding="utf-8")
    page.feed(raw)
    page.close()
    assert page.refs <= page.ids.keys() and page.scripts == 1
    assert "default-src 'none'" in page.csp and "base-uri 'none'" in page.csp
    assert not re.search(r"@import|\burl\s*\(|https?://", raw, re.I)
    assert not re.search(r"\b(fetch|XMLHttpRequest|WebSocket|eval|import|innerHTML|require)\b", page.js)
    for loc in ("Deutsch–Jozsa", "查询", "承诺", "未归一化振幅", "Clifford+T", "奇素数幂"):
        assert loc in raw
    assert "BigInt" in page.js
    return page


POWERS = {3:3, 5:5, 7:7, 9:3, 11:11, 25:5, 27:3}


def pair(i, j):
    # Four physical response coordinates. Permute with the oracle,
    # then apply the four-dimensional Walsh operator.
    v = [Q(1, 2), Q(-1, 2)]*2
    if i:
        v[0], v[1] = v[1], v[0]
    if j:
        v[2], v[3] = v[3], v[2]
    y = [sum(a*b for a, b in zip(v, row))/2 for row in [
        (1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]]
    assert sum(x*x for x in y) == 1 and y[0] == y[2] == 0
    assert y[3]**2 == (i ^ j) and y[1]**2 == 1-(i ^ j)
    return y[3]**2 == 1


def verify():
    match = {(i, j):pair(i,j) for i, j in product([0, 1], repeat=2)}
    rows, count, strings = {}, 0, 0
    for q, p in POWERS.items():
        assert p % 2 and not any(p % i == 0 for i in range(2, p))
        n = q
        while n % p == 0:
            n //= p
        assert n == 1
        vals = [comb(2*q-1-d, q-d) for d in range(q+1)]
        assert [x % p for x in vals] == [1]+[0]*(q-1)+[1]
        rows[q] = {"p":p, "counts":list(map(str, vals)),
                   "probs":[str(Q((q-w)**2,q*q)) for w in range(2*q+1)]}
        count += len(vals)
        if q <= 9:
            hist = [0]*(q+1)
            for chosen in combinations(range(2*q-1), q):
                for d in range(q+1):
                    if d and d-1 not in chosen:
                        break
                    hist[d] += 1
            assert vals == hist
            worst = 0
            for x in product([0, 1], repeat=2*q):
                weight = sum(x)
                if weight not in (0, q, 2*q):
                    continue
                strings += 1
                results = [match[x[2*i], x[2*i+1]] for i in range(q)]
                assert any(results) == (weight == q)
                cost = results.index(True)+1 if any(results) else q
                if weight == q:
                    worst = max(worst, cost)
                ideal = Q(sum(1-2*u for u in x), 2*q)**2
                assert ideal == int(weight != q)
            assert worst == q
    # Independent prime-power sieve for the separate even-length calculator.
    lim = 2000
    composite = set()
    target = [1]*(lim+1)
    for p in range(2, lim+1):
        if p in composite:
            continue
        composite.update(range(2*p, lim+1, p))
        if p == 2:
            continue
        k = p
        while k <= lim:
            for n in range(k, lim+1, k):
                target[n] = max(target[n], k)
            k *= p
    rows["lengths"] = target[2::2]
    print("PASS exact Walsh transform, %d promise inputs, %d binomial counts" %
          (strings, count))
    return rows


STUB = r"""
"use strict";
function ensure(ok,why){if(!ok)throw Error(why)}
function node(key,attrs={}){
 const listeners={};
 return {
  attrs,style:{setProperty(k,v){this[k]=v}},textContent:"",className:"",value:attrs.value||"",children:[],
  setAttribute(k,v){attrs[k]=String(v)},
  appendChild(n){this.children.push(n)},
  replaceChildren(){this.children=[]},
  addEventListener(k,v){(listeners[k]??=[]).push(v)},
  fire(k){ensure(k in listeners,key+" missing "+k);for(const cb of listeners[k])cb()},
  click(){if(!this.disabled)this.fire("click")}
 };
}
const nodes={};
for(const [key,attrs] of Object.entries(input.ids))nodes[key]=node(key,attrs);
const document={getElementById(id){ensure(id in nodes,"id "+id);return nodes[id]},createElement:node};
"""

TESTS = r"""
const click=id=>nodes[id].click(), text=id=>nodes[id].textContent;
ensure(q===9&&degree===8&&step===0,"initial");
let num=0;
for(const [key,record] of Object.entries(input.rows)){
 if(key==="lengths")continue;
 nodes.size.value=key;nodes.size.fire("change");
 const size=Number(key);
 ensure(text("headline")===key&&q===size&&p===record.p,"size");
 const pairs=nodes.board.children,choices=nodes.chips.children;
 ensure(pairs.length===q&&choices.length===q+1,"array size");
 for(let d=0;d<=size;d++){
  const chip=choices[d],target=(d===0||d===size)?"1":"0";
  chip.click();
  ensure(degree===d&&chip.attrs["aria-pressed"]==="true","degree");
  ensure(chip.children[1].textContent===target,"residue");
  ensure(text("choose")==="C("+(2*q-1-d)+", "+(q-d)+") = "+record.counts[d],"choose");
  ensure(text("mod")==="≡ "+target+" (mod "+record.p+")","mod");
  num++;
 }
 ensure(text("ideal")==="平衡","late target");
 for(let i=0;i<size;i++){
  ensure(!nodes.next.disabled,"available");
  click("next");
  ensure(step===i+1&&hit===(i===q-1),"step");
  ensure(pairs[i].children[2].textContent===(hit?"不同":"相同"),"response");
 }
 ensure(text("result")==="平衡"&&nodes.run.disabled,"last");
 click("reset");ensure(step===0&&text("result")==="等待查询","restart");
 click("early");click("run");ensure(hit&&step===1&&text("result")==="平衡","first");
 click("ones");click("run");ensure(!hit&&step===q&&text("result")==="常值","ones");
 click("zeros");click("run");ensure(!hit&&step===q&&text("result")==="常值","zeros");
 const bits=pairs.flatMap(parent=>parent.children[1].children);
 for(let w=0;w<=2*q;w++){
  if(w)bits[w-1].click();
  ensure(text("idealText").includes("概率为 "+record.probs[w]+"。"),"projection");
  ensure(text("ideal")===(w===0||w===2*q?"常值":w===q?"平衡":"无规定答案"),"promise");
  ensure(degree===q,"count independent");
  if(w)ensure(!hit&&step===0&&bits[w-1].attrs["aria-pressed"]==="true","toggle resets");
 }
 click("late");click("run");ensure(step===q&&hit,"late");
}
input.rows.lengths.forEach((v,i)=>ensure(lengthInfo(2*i+2).best===v,"factor "+(2*i+2)));
for(const [n,k] of [[30,5],[32,1],[54,27],[90,9],[210,7]]){
 click("n"+n);ensure(text("factor").includes("最坏查 "+k+" 次"),"calculator "+n);
}
for(const n of [0,3,1.5,1000002]){
 nodes.length.value=String(n);nodes.length.fire("input");ensure(text("factor").includes("偶数"),"invalid");
}
ensure(lengthInfo(1000000).best===15625,"upper limit");
JSON.stringify({ok:true,count:num})
"""

def run_node(node, page, rows):
    source = STUB+"\n"+page.js+"\n"+TESTS
    runner = (
        "const input="+json.dumps({"ids":page.ids,"rows":rows})+";\n"
        "const value=require('node:vm').runInNewContext("+json.dumps(source)+","
        "{input},{timeout:20000,contextCodeGeneration:{strings:false,wasm:false}});\n"
        "process.stdout.write(value);\n"
    )
    p = subprocess.run([node, "-"], input=runner, text=True, encoding="utf-8",
                       capture_output=True, timeout=35)
    if p.returncode != 0:
        raise RuntimeError(p.stderr[-2600:])
    return json.loads(p.stdout)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true", help="Fail if Node.js is absent")
    options = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    page = inspect_html()
    node = shutil.which("node")
    if options.require_node and not node:
        raise RuntimeError("node executable is required")
    rows = verify()
    if node:
        answer = run_node(node, page, rows)
        assert answer == {"ok":True, "count":sum(q+1 for q in POWERS)}
        print("PASS Node: seven odd prime powers, queries, bit flips, residues, 1000 lengths")
    else:
        print("SKIP Node checks (node not found)")


if __name__ == "__main__":
    main()
