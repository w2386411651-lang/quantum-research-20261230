"""Check witness.html offline (Python >=3.9). Optionally require Node.js.

python -B verify_witness_html.py --require-node
No external packages or network calls. This checks data, arithmetic and
interaction via a stub DOM. It does not check browser rendering.
"""
import argparse
from fractions import Fraction as Q
from html.parser import HTMLParser
import json
from math import gcd
from pathlib import Path
import re
import shutil
import subprocess


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.nodes = {}
        self.refs = set()
        self.mode = None
        self.script = ""
        self.css = ""
        self.scripts = 0
        self.csp = ""

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        assert tag not in {"img", "iframe", "base", "link", "form", "object",
                           "embed", "video", "audio", "source"}
        assert not {"src", "srcset", "poster", "data", "action", "xlink:href"} & a.keys()
        assert not any(k.startswith("on") for k in a)
        if "id" in a:
            assert a["id"] not in self.nodes
            self.nodes[a["id"]] = a
        if "href" in a:
            assert a["href"].startswith("#")
            self.refs.add(a["href"][1:])
        for k in ("aria-labelledby", "aria-describedby", "for"):
            self.refs.update(a.get(k, "").split())
        if tag in {"script", "style"}:
            self.mode = tag
            self.scripts += tag == "script"
        if tag == "meta" and a.get("http-equiv") == "Content-Security-Policy":
            self.csp = a["content"]

    def handle_data(self, data):
        if self.mode == "script":
            self.script += data
        if self.mode == "style":
            self.css += data

    def handle_endtag(self, tag):
        if tag == self.mode:
            self.mode = None


def inspect():
    raw = Path(__file__).with_name("witness.html").read_text(encoding="utf-8")
    p = Page()
    p.feed(raw)
    p.close()
    assert p.scripts == 1 and p.refs <= p.nodes.keys()
    assert all(x in p.csp for x in ("default-src 'none'", "base-uri 'none'", "form-action 'none'"))
    assert not re.search(r"@import|\burl\s*\(|https?://", raw, re.I)
    assert not re.search(r"\b(fetch|WebSocket|eval|import|innerHTML|require|XMLHttpRequest)\b", p.script)
 for needle in ("√2/512", "一次查询", "RuoyuLiu", "AI", "未在量子硬件上实测",
                   "3 − 2u", "3u − 4", "BigInt", "基础四门", "2%"):
        assert needle in raw
    assert "@media(max-width:660px)" in p.css
    assert all(i in p.nodes for i in re.findall(r'byId\("(\w+)"\)', p.script))
    assert [int(p.nodes["slider"][i]) for i in ("min", "max", "step")] == [0, 500, 1]
    # Check the two drawn quadratic Bezier paths against their polynomials.
    paths = re.findall(r'class="curve"[^>]* d="M52 ([\d.]+) Q331 131 610 ([\d.]+)"', raw)
    assert len(paths) == 2
    for t in map(lambda n: Q(n, 500), range(501)):
        u = (1-t)*Q(4, 3)+t*Q(3, 2)
        for (first, last), det in zip(paths, [2-u*u, 2*u*u-4]):
            y = Q(first)*(1-t)**2 + 262*t*(1-t) + Q(last)*t*t
            assert abs(y - (131-210*det)) < Q(1, 1000000)
    print("PASS local page, references and 1002 chart ordinates")
    return p


def coords(r, t=Q(0)):
    den = r.denominator * t.denominator // gcd(r.denominator, t.denominator)
    return list(map(str, (int(den*r), int(den*t), den)))


def rational_case(q):
    # The two Gram matrices give squared lengths and their inner products.
    rows = []
    for x, y in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        p = (x*x - 2*q*x*y + 2*y*y)/128
        r = (q*x*x - 4*x*y + 2*q*y*y)/512
        # Avoid Python division of two plain ints in degenerate cases.
        assert type(p) is Q and type(r) is Q and p >= 0 and r >= 0 and p+r <= 1
        rows.append([coords(v) for v in [p, r, 1-p-r]])
    d = [2-q*q, q*(2*q)-4]
    assert d[0]*d[1] < 0
    return dict(rows=rows, d=[coords(v) for v in d], side=1 if d[0] < 0 else -1)


def root_case():
    # Read out the rotation construction, using exact arithmetic in Q[sqrt(2)].
    rows = []
    for a, b in [(1, 1), (-1, 1), (1, -1), (-1, -1)]:
        r, s = Q(a-1, 16), Q(1-b, 16)
        h, k = r*r+2*s*s, 2*r*s
        p1 = (h/2, k/2)
        p2 = (k/4, h/8)
        p3 = (1-p1[0]-p2[0], -p1[1]-p2[1])
        rows.append([coords(*x) for x in (p1, p2, p3)])
    assert rows[1][1] == ["0", "1", "512"]
    return dict(rows=rows, d=[coords(Q(0)), coords(Q(0))], side=0)


def cases():
    values = ["1.4", "1.42", "1.4142135623730951", "1.4142135623730950",
              "4/3", "3/2", "28/20", "000001.5",
              "1.4142135623730950488016887242096980785696718753769480731766",
              "1.4142135623730950488016887242096980785696718753769480731767"]
    tests = {s:rational_case(Q(s)) for s in values}
    for t in ("√2", "sqrt(2)"):
        tests[t] = root_case()
    slider = [rational_case(Q(4000+j, 3000)) for j in range(501)]
    pairs = []
    for a, b in ([(x, y) for x in range(1, 25) for y in range(1, 25)]
                 + [(2**131 - 1, 1), (3**80, 3**80), (10**40 - 1, 10**39)]):
        g = gcd(a, b)
        m = (a+b)//g
        r = m//(m & -m)
        pairs.append([str(x) for x in (a, b, g, a//g, b//g, m, r)])
    print("PASS 501 slider positions, exact rotation, %d fields, %d integer pairs" %
          (len(tests), len(pairs)))
    return dict(tests=tests, slider=slider, pairs=pairs)


STUB = r"""
"use strict";
function ensure(ok,reason){if(!ok)throw Error(reason)}
function fake(id,attrs={}){
 const handlers={};
 return {attrs,value:attrs.value||"",textContent:"",className:"",style:{},children:[],
   setAttribute(name,value){attrs[name]=String(value)},
   addEventListener(e,cb){(handlers[e]??=[]).push(cb)},
   appendChild(el){this.children.push(el)},
   fire(e){ensure(handlers[e],"missing "+id+" "+e);handlers[e].forEach(cb=>cb())},
   click(){this.fire("click")}
 };
}
const nodes={};
for(const [key,a] of Object.entries(data.ids))nodes[key]=fake(key,a);
const document={createElement:fake,getElementById(id){ensure(id in nodes,"missing "+id);return nodes[id]}};
"""

CHECK = r"""
const text=k=>nodes[k].textContent;
function update(id,value){nodes[id].value=value;nodes[id].fire("input")}
function same(x,y){
 ensure(String(x.a)===y[0]&&String(x.b)===y[1]&&String(x.c)===y[2],"coordinates "+formula(x)+" vs "+y);
}
function test(r){
 ensure(current.side===r.side,"side");
 ensure(text("result").includes(["偏小","两项都通过","偏大"][r.side+1]),"verdict");
 current.d.forEach((v,i)=>{
   same(v,r.d[i]);const id=i?"B":"A";
   ensure(text("pass"+id)===(BigInt(r.d[i][0])<0n?"未通过":"通过"),"pass");
   ensure(text("det"+id)===formula(v),"expanded");
 });
 ensure(Number(nodes.dots.attrs.opacity)===(r.side===0?0:1),"markers");
 const x=Number(nodes.cursor.attrs.x1);
 ensure(x>=52&&x<=610,"chart bound");
 current.rows.forEach((row,i)=>row.forEach((v,j)=>{
   same(v,r.rows[i][j]);
   const cell=nodes.probRows.children[i].children[j+1];
   ensure(cell.children[0].textContent.endsWith("%"),"percentage");
   const w=parseFloat(cell.children[1].children[0].style.width);
   ensure(Math.abs(w-approx(v)*(j===2?100:5000))<1e-9,"meter");
 }));
}
function inspectRows(){
 entries.forEach(({button},i)=>{
  button.click();
  ensure(text("bitRead")===["00","10","01","11"][i]&&button.attrs["aria-pressed"]==="true","select");
  current.rows[i].forEach((v,j)=>ensure(text("exact"+(j+1))===formula(v),"selection"));
 });
}
test(data.tests["√2"]);ensure(text("exact2")==="√2/512","radical");
inspectRows();
ensure(text("exact1")==="(3 − 2√2)/128"&&text("exact3")==="(504 + 5√2)/512","11");
for(const [s,r] of Object.entries(data.tests)){update("uField",s);test(r);inspectRows()}
for(let t=0;t<=500;t++){update("slider",String(t));test(data.slider[t])}
for(const [k,s] of Object.entries({left:"1.4",right:"1.42",near:"1.4142135623730951",root:"√2"})){
 nodes[k].click();test(data.tests[s]);ensure(nodes[k].attrs["aria-pressed"]==="true","preset");
}
for(const v of ["", "5/0","0/0","1", "1.6", "-1.4","1.4e0","1.3.4","1/2/3","√3","1."+"4".repeat(59)]){
 const old=current;update("uField",v);
 ensure(nodes.uField.attrs["aria-invalid"]==="true"&&old===current,"invalid value");
}
nodes.root.click();test(data.tests["√2"]);
ensure(nodes.uField.attrs["aria-invalid"]==="false","recovery");
for(const [a,b,g,x,y,m,r] of data.pairs){
 update("a",a);update("b",b);
 ensure(text("factor").includes("为 "+g+"，"),"gcd");
 ensure(text("reduced")===x+" + "+y+" = "+m,"sum");
 ensure(text("pairStatus").includes(r==="1"?"可以":"无法"),"result");
 if(r!=="1")ensure(text("odd").includes("得到 "+r+"，"),"odd divisor");
}
for(const v of ["","0","1.0","0x2","2/3","4e8","-1","9".repeat(41)]){
 update("a",v);ensure(text("pairStatus")==="请检查输入"&&!text("odd").includes("得到"),"bad pair");
}
examples.forEach(([a,b],i)=>{
 nodes["ex"+i].click();
 ensure(nodes.a.value===String(a)&&nodes.b.value===String(b)&&nodes["ex"+i].attrs["aria-pressed"]==="true","example");
});
test(data.tests["√2"]);
JSON.stringify({ok:true,rows:nodes.probRows.children.length})
"""


def run(node, page, data):
    data["ids"] = page.nodes
    src = STUB+"\n"+page.script+"\n"+CHECK
    runner = ("const data="+json.dumps(data)+";\n"
              "const result=require('node:vm').runInNewContext("+json.dumps(src)+","
              "{data},{timeout:18000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "process.stdout.write(result);\n")
    p = subprocess.run([node, "-"], input=runner, capture_output=True, timeout=26,
                       text=True, encoding="utf-8")
    if p.returncode:
        raise RuntimeError(p.stderr[-1800:])
    assert json.loads(p.stdout) == {"ok":True, "rows":4}
    print("PASS Node arithmetic, presets, form errors, input rows and slider controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to keep checks enabled.")
    page = inspect()
    data = cases()
    exe = shutil.which("node")
    if exe:
        run(exe, page, data)
    elif args.require_node:
        raise RuntimeError("Node.js is required")
    else:
        print("SKIP Node.js interaction test (executable not found)")
