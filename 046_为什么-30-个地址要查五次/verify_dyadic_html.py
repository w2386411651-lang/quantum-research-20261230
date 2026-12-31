"""Offline checks for dyadic.html, Python 3.10+.

python -B verify_dyadic_html.py --require-node

Independent exact arithmetic, no network, no external packages. Node.js
is optional unless --require-node is passed.
"""
import argparse
from fractions import Fraction as Q
from html.parser import HTMLParser
from math import isqrt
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
    raw = Path(__file__).with_name("dyadic.html").read_text(encoding="utf-8")
    page.feed(raw)
    page.close()
    assert page.refs <= page.ids.keys() and page.scripts == 1
    assert "default-src 'none'" in page.csp and "base-uri 'none'" in page.csp
    assert not re.search(r"@import|\burl\s*\(|https?://", raw, re.I)
    assert not re.search(r"\b(fetch|XMLHttpRequest|WebSocket|eval|import|innerHTML|require)\b", page.js)
    for loc in ("22 个", "一次查询", "绝对误差上限", "精确分数", "拒答"):
        assert loc in raw
    assert [page.ids["bits"][s] for s in ("type", "min", "max", "step")] == [
        "range", "1", "100", "1"]
    assert "BigInt" in page.js and not re.search(r"Math\.|parseFloat|\.toFixed", page.js)
    return page


def invert(matrix):
    n = len(matrix)
    a = [[Q(v) for v in row]+[Q(i == j) for j in range(n)]
         for i, row in enumerate(matrix)]
    det = 1
    for i in range(n):
        r = next(r for r in range(i, n) if a[r][i])
        if r != i:
            a[i], a[r] = a[r], a[i]
            det *= -1
        k = a[i][i]
        det *= k
        a[i] = [v/k for v in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [v-a[j][i]*w for v, w in zip(a[j], a[i])]
    assert abs(det) == 96
    return [row[n:] for row in a]


def matvec(matrix, vector):
    return [sum(x*y for x, y in zip(row, vector, strict=True)) for row in matrix]


def expected(bits):
    states = [f"{x:04b}"+str(y)+str(int(x > 0)) for y in range(2)
              for x in range(16) if bin(x).count("1") in [0, 3]]
    b = [[1]+[1-2*int(y) for y in x[:5]] for x in states]
    h = [1-2*int(x[5]) for x in states]
    inverse = invert(b[:6])
    dirs = [(1, -1, 0, 0, 0, 0), (2, 1, 1, 1, 1, 0),
            (0, 0, 1, -1, 0, 0), (0, 1, 0, -1, -1, 1)]
    eps = Q(1, 2**bits)
    lam = 1-eps/8
    m = bits+24
    delta = Q(1, 2**m)
    s = 96*delta*(lam//(96*delta))
    a = Q(1, 2**((bits+8)//2))
    assert eps/384 < a*a <= eps/96
    assert lam**2+12*a*a < 1 and s >= 1-eps/4
    rows, cells = [], [None]*40
    losses = [Q(0)]*10
    for j, (u, p) in enumerate(zip(dirs, [2, 3, 5, 7], strict=True)):
        f = isqrt(p << (2*m))
        t = matvec(b, u)
        raw = [f*delta*v/256+delta*w/16 for v, w in zip(t, h)]
        c = matvec(inverse, raw[:6])
        assert matvec(b, c) == raw
        idx = next(i for i, v in enumerate(u) if v)
        floor = (c[idx]/u[idx])//delta
        for shift in range(5):
            plan = [x*(floor-shift)*delta for x in u]
            y = matvec(b, plan)
            if all(v == 0 or v*(r-v) >= abs(v)*delta/2 for r, v in zip(raw, y)):
                break
        else:
            raise AssertionError("No safe grid point")
        coeff = [lam*s*(x-z)/a for x, z in zip(plan, c)]
        assert all(n.denominator & (n.denominator-1) == 0 for n in coeff)
        rows.append(coeff)
        corr = matvec(b, coeff)
        for i, x in enumerate(states):
            ideal = Q(t[i]**2*p, 256**2)
            first, second = lam*s*raw[i], a*corr[i]
            total = first+second
            assert total == lam*s*y[i]
            if ideal == 0:
                assert raw[i]**2 == Q(1, 2**(2*m+8)) and total == 0
            else:
                assert total*t[i] > 0 and total**2 < ideal
            loss = ideal-total**2
            losses[i] += loss
            cells[4*i+j] = dict(input=x, label=j+1, ideal=str(ideal), main=str(raw[i]**2),
                                fixed=str(total**2), loss=str(loss), scaledAmp=str(first),
                                auxAmp=str(second), fixedAmp=str(total))
    for i, cell in enumerate(cells):
        cell["rowLoss"] = str(losses[i//4])
    assert sum(v["ideal"] == "0" for v in cells) == 22
    assert max(losses) <= eps and min(losses) > 0
    assert sum(z*z for row in rows for z in row) < eps/256
    return dict(bits=bits, epsilon=str(eps), m=m, a=str(a), s=str(s),
                C=[list(map(str, row)) for row in rows], maxLoss=str(max(losses)),
                cells=cells, **{"lambda": str(lam)})


STUB = r"""
"use strict";
function ensure(ok,why){if(!ok)throw Error(why)}
let blob=null,saved=null;
const URL={createObjectURL(x){blob=x;return "blob:offline"},revokeObjectURL(){}};
class Blob{constructor(items,meta){this.data=items.join("");this.type=meta.type}}
function setTimeout(f){f()}
function node(key,attrs={}){
 const listeners={};
 return {
  attrs,style:{},textContent:"",className:"",value:attrs.value||"",children:[],
  setAttribute(k,v){attrs[k]=String(v)},
  appendChild(n){this.children.push(n)},
  addEventListener(k,v){(listeners[k]??=[]).push(v)},
  fire(k,event={}){ensure(k in listeners,key+" missing "+k);for(const cb of listeners[k])cb(event)},
  click(){if(key==="a")saved={file:this.download,href:this.href};else this.fire("click")}
 };
}
const nodes={};
for(const [key,attrs] of Object.entries(input))nodes[key]=node(key,attrs);
const document={getElementById(id){ensure(id in nodes,"id "+id);return nodes[id]},createElement:node};
"""

TESTS = r"""
const click=id=>nodes[id].click(),text=id=>nodes[id].textContent;
const allBtns=nodes.body.children.flatMap(tr=>tr.children.slice(1).map(td=>td.children[0]));
ensure(allBtns.length===40&&nodes.body.children.length===10,"cells");
ensure(data.bits===8&&stage==="main"&&text("value")==="2⁻⁷²","default");
const out=[];
for(let b=1;b<=100;b++){
 nodes.bits.value=String(b);nodes.bits.fire("input");
 ensure(text("epsilon")===power(b),"epsilon");
 const record=report();
 out.push(record);
 for(const mode of ["ideal","main","fixed"]){
  click(mode);
  ensure(nodes[mode].attrs["aria-pressed"]==="true","mode");
  const zero=allBtns.filter(btn=>btn.textContent==="0").length;
  const leaks=allBtns.filter(btn=>btn.textContent==="≠ 0").length;
  ensure(zero===(mode==="main"?0:22)&&leaks===(mode==="main"?22:0),"leaks");
  if(b===1||b===8||b===100){
   for(const [index,btn] of allBtns.entries()){
    btn.click();const value=record.cells[index];
    ensure(text("pi")===value.ideal&&text("pm")===value.main&&text("pf")===value.fixed,"selection");
    ensure(text("pd")===value.loss&&text("rowExact")===value.rowLoss,"loss");
    ensure(text("amp1")===value.scaledAmp&&text("amp2")===value.auxAmp&&text("amp3")===value.fixedAmp,"signed");
    ensure(text("maxExact")===record.maxLoss&&text("epsExact")===record.epsilon,"bounds");
    ensure((text("value")==="0")===(value[mode]==="0"),"false zero");
    ensure(btn.attrs["aria-pressed"]==="true","button state");
   }
  }
 }
}
for(const b of [8,32,1,100]){click("b"+b);ensure(data.bits===b,"preset")}
click("nextLive");ensure(text("pi")!=="0"&&text("pd")!=="0","positive");
click("nextZero");ensure(text("pi")==="0"&&text("pm")!=="0"&&text("pf")==="0","zero");
click("main");ensure(text("value")==="2⁻²⁵⁶","tiny leakage");
click("save");
ensure(saved.href==="blob:offline"&&saved.file==="dyadic-40-b100.json","download");
ensure(blob.type==="application/json"&&JSON.stringify(JSON.parse(blob.data))===JSON.stringify(out[99]),"JSON");
JSON.stringify(out)
"""


def run_node(node, page):
    source = STUB+"\n"+page.js+"\n"+TESTS
    runner = (
        "const input="+json.dumps(page.ids)+";\n"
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
    reports = run_node(node, page) if node else None
    if reports is not None:
        assert len(reports) == 100
    for bits in range(1, 101):
        truth = expected(bits)
        if reports is not None:
            for key, value in truth.items():
                assert reports[bits-1][key] == value, (bits, key)
    print("PASS 100 precisions, 4000 cells, 2200 exact cancellations, 1000 budgets")
    if reports is not None:
        print("PASS Node: BigInt, 3 modes, 40 selections, 2^-256, JSON export")
    else:
        print("SKIP Node checks (node not found)")


if __name__ == "__main__":
    main()
