"""Offline checks for fibers.html, Python 3.10+.

python -B verify_fibers_html.py --require-node

Uses integer polynomials, rational arithmetic and, when available, a Node VM.
The finite-exception theorem and the quantum optimality proof remain in the text.
"""
import argparse
from fractions import Fraction as Q
from html.parser import HTMLParser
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
    raw = Path(__file__).with_name("fibers.html").read_text(encoding="utf-8")
    page.feed(raw)
    page.close()
    assert page.refs <= page.ids.keys() and page.scripts == 1
    assert "default-src 'none'" in page.csp and "base-uri 'none'" in page.csp
    assert not re.search(r"@import|url\s*\(|https?://", raw, re.I)
    assert not re.search(r"\b(fetch|XMLHttpRequest|WebSocket|eval|import|innerHTML|require)\b", page.js)
    for loc in ("27 个地址", "至多三次查询", "有限个", "负参数", "全部试验"):
        assert loc in raw
    assert all("pick"+k in page.ids and "mark"+k in page.ids for k in "ABC")
    assert [page.ids["slider"][s] for s in ("type", "min", "max", "step")] == [
        "range", "0", "100000", "1"]
    return page


# Polynomial coefficients in increasing order.
def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def add(a, b, c=1):
    y = a + [0] * max(0, len(b)-len(a))
    for i, t in enumerate(b):
        y[i] += c*t
    return trim(y)


def mul(a, b):
    y = [0] * (len(a)+len(b)-1)
    for i, t in enumerate(a):
        for j, u in enumerate(b):
            y[i+j] += t*u
    return trim(y)


def square(a):
    return mul(a, a)


def rem(a, b, p):
    a = trim([t % p for t in a])
    inv = pow(b[-1], -1, p)
    while a != [0] and len(a) >= len(b):
        c = a[-1]*inv % p
        for j, v in enumerate(b):
            a[j-len(b)] = (a[j-len(b)]-v*c) % p
        trim(a)
    return a


def gcdpoly(a, b, p):
    while b != [0]:
        a, b = b, rem(a, b, p)
    return a


def modpow(t, n, f, p):
    out = [1]
    while n:
        if n & 1:
            out = rem(mul(out, t), f, p)
        t = rem(square(t), f, p)
        n //= 2
    return out


def profile(poly, p):
    # gcd(x^(p^j)-x,f) contains exactly factors of degrees dividing j.
    f = [z % p for z in poly]
    deriv = trim([i*f[i] % p for i in range(1, len(f))])
    assert f[-1] and len(gcdpoly(f, deriv, p)) == 1
    x, out = [0, 1], []
    for j in range(1, len(f)):
        x = modpow(x, p, f, p)
        b = trim([v % p for v in add(x, [0, 1], -1)])
        count = len(gcdpoly(f, b, p))-1-sum(d for d in out if j % d == 0)
        assert count >= 0 and count % j == 0
        out += [j]*(count//j)
    assert sum(out) == len(f)-1
    return out


def exact(m):
    # Independently use the original (t,w) formulas on the conic.
    t = (7372*m-2944)/(5819-3686*m*m)
    w = 1/(1+m*t)
    assert w > 0 and (3686+2944*t+5819*t*t)*w*w == 3686
    p = (4232-(1843+736*t)*w)/6075
    s = (1472+(1472+5819*t)*w)/12150
    return t, (1-t*t)*p*p, 2*(t*p-s)**2/3


def certificates():
    ta, ra, _ = exact(Q(-1, 3))
    tb, rb, eb = exact(Q(5, 6))
    assert ta == Q(-48612, 48685) and tb == Q(57588, 58667)
    assert ra == Q(191244806958001, 203674393295970025)
    assert rb == Q(6278934802440625, 799043474391628489)
    assert eb == Q(47215892117400, 799043474391628489)
    assert 0 < ra < rb < Q(1, 100)
    a, b = [5819, 0, -3686], [-2944, 7372]
    f = add(a, mul([0, 1], b))
    e = add(add(mul([4232], f), a, -1843), b, -736)
    s = add(add(mul([1472], f), a, 1472), b, 5819)
    assert e == mul([6075], [2645, -2944, 3686])
    assert s == mul([12150], [0, 3174])
    u = mul(add(square(a), square(b), -1), square(e))
    v = square(mul([6075], mul(a, f)))
    top = square(add(mul([2], mul(b, e)), mul(a, s), -1))
    bot = mul([6], v)
    octic = add(mul([100], u), v, -1)
    special = add(mul([ra.denominator], u), v, -ra.numerator)
    septic = []
    for c in special:
        septic.append(c-3*(septic[-1] if septic else 0))
    assert len(trim(septic)) == 8 and mul(septic, [1, 3]) == special
    assert len(octic) == 9
    assert profile(septic, 47) == [7] and profile(septic, 31) == [2, 5]
    assert profile(octic, 37) == [8] and profile(octic, 17) == [1, 7]
    assert profile(octic, 31) == [1, 2, 5]
    # Nonzero minor after degree-preserving reduction gives a nonzero minor
    # over the rationals. The denominator cannot vanish in the root field.
    for poly, prime in ((septic, 47), (octic, 37)):
        num, den = rem(top, poly, prime), rem(bot, poly, prime)
        num += [0]*(len(poly)-1-len(num))
        den += [0]*(len(poly)-1-len(den))
        assert any((a*d-b*c) % prime for a, b in zip(num, den) for c, d in zip(num, den))
    return {"ra": str(ra), "rb": str(rb), "eb": str(eb), "ta": str(ta), "tb": str(tb)}


def boundary():
    # At tp=s, w=(8464t-1472)/(1472+9505t+1472t^2); all factors positive.
    lo, hi = Q(19, 20), Q(1)
    for _ in range(125):
        t = (lo+hi)/2
        d = 3686+2944*t+5819*t*t
        if (8464*t-1472)**2*d < 3686*(1472+9505*t+1472*t*t)**2:
            lo = t
        else:
            hi = t
    wlo = (8464*lo-1472)/(1472+9505*hi+1472*hi*hi)
    whi = (8464*hi-1472)/(1472+9505*lo+1472*lo*lo)
    plo = (4232-(1843+736*hi)*whi)/6075
    phi = (4232-(1843+736*lo)*wlo)/6075
    lr, hr = (1-hi*hi)*plo*plo, (1-lo*lo)*phi*phi
    assert Q("0.9611186511219") < lo < hi < Q("0.9611186511220")
    assert Q("0.016337840822062421") < lr < hr < Q("0.016337840822062422")
    return float(lo), float(lr)


def samples():
    # Independent rational samples on each of the two displayed arcs.
    rows = []
    for j in [*range(-3400, -3100), *range(8200, 8450)]:
        m = Q(j, 10000)
        t, r, e = exact(m)
        if not 0 < r < Q("0.016337840822062421"):
            continue
        if -1 <= t <= Q(-19, 20) or Q("0.9611186511220") <= t <= 1:
            rows.append([float(r), float(t), float(m), float(e)])
    assert sum(t < 0 for r, t, m, e in rows) > 100
    assert sum(t > 0 for r, t, m, e in rows) > 75
    return rows


HARNESS = r"""
"use strict";
function assert(ok,why){if(!ok)throw Error(why)}
function close(a,b,eps=1e-13){assert(Number.isFinite(a)&&Math.abs(a-b)<=eps,a+" != "+b)}
const nodes={};
for(const [key,attrs] of Object.entries(input.ids)){
 const listeners={};
 nodes[key]={
  attrs,style:{},textContent:"",className:"",value:attrs.value||"",hidden:"hidden" in attrs,
  setAttribute(k,v){attrs[k]=String(v)},
  addEventListener(k,v){(listeners[k]??=[]).push(v)},
  fire(k,event={}){assert(k in listeners,key+" missing "+k);for(const cb of listeners[k])cb(event)},
  blur(){this.fire("change")},
  setPointerCapture(id){this.capture=id},
  getBoundingClientRect(){return {width:800,left:50}}
 };
}
const document={getElementById(id){assert(id in nodes,"id "+id);return nodes[id]}};
"""

TEST = r"""
const word=id=>nodes[id].textContent;
const ascii=s=>s.replace(/−/g,"-");
const click=id=>nodes[id].fire("click");
const active=k=>nodes["pick"+k].attrs["aria-pressed"]==="true";
function state(k=""){
 for(const letter of "ABC"){
  assert(active(letter)===(letter===k),"selection "+k);
  assert(nodes["mark"+letter].className.includes("chosen")===(letter===k),"badge "+k);
 }
 assert(nodes.pin.hidden===!!k,"pin");
 assert(word("proofType")===(k?"单点已核验":"未判定次数"),"proof type");
 assert(k||word("status")==="数值探索","uncertified rounded number");
}
function read(t,m,good){
 const name=good?"good":"bad";
 close(Number(ascii(word(name+"T"))),t,5.01e-8);
 close(Number(ascii(word(name+"M"))),m,5.01e-8);
}
state("A");
close(t0,input.t0,4e-16);close(maxR,input.threshold,2e-16);
assert(nodes.line.attrs.d.split("L").length===481,"path");
assert(!/NaN|Infinity/.test(nodes.area.attrs.d),"finite chart");
assert(nodes.area.attrs.d.startsWith(nodes.line.attrs.d),"fill");
for(const row of input.rows){
 const [r,t,m,e]=row, value=solve(r), point=t>0?value.pos:value.neg;
 close(point.t,t,1e-15);close(point.m,m,2e-15);
 if(t>0)close(value.E,e,1e-17);
 show(r);state();read(t,m,t>0);
}
let previous=Infinity;
for(let i=0;i<=4096;i++){
 const r=maxR*i/4096,value=solve(r);
 assert(value.E>=0&&value.E<previous,"decreasing E "+i);
 previous=value.E;
 assert(value.pos.t>=t0-1e-15&&value.pos.t<=1,"physical t");
 assert(value.neg.t>=-1&&value.neg.t<=-.95,"negative t");
 close(value.pos.R,r,1e-16);close(value.neg.R,r,2e-16);
}
for(const [k,deg,E,t] of [["A","七次 · S₇",.00019115571987402742,.9978307708106768],
                           ["B","有理数 · 一次",.00005909051713781738,.981608059045119],
                           ["C","八次 · S₈",.00003320991714439706,.9764978658061803]]){
 click("pick"+k);state(k);
 assert(word("status")===deg,"degree "+k);
 assert(word("rateExact")===({A:input.ra,B:input.rb,C:"1/100"})[k],"R "+k);
 close(solve(tests[k].R.value).E,E,1e-17);
 close(solve(tests[k].R.value).pos.t,t,2e-15);
 close(parseFloat(word("answer")),100*E,5.1e-9);
 close(Number(word("million")),1e6*E,.00051);
 if(k==="A"){
  assert(ascii(word("secondExact"))===input.ta,"tA");
  assert(word("why").includes("3m + 1")&&word("why").includes("七次"),"linear branch");
  read(-48612/48685,-1/3,false);
 }
 if(k==="B"){
  assert(word("secondExact")===input.eb&&word("why").includes(input.tb),"rational");
  read(57588/58667,5/6,true);
 }
 // Entering a rounded decimal never reuses an exact certificate.
 nodes.percent.fire("change");state();
 nodes.slider.fire("input");state();
}
click("start");state();assert(word("million")==="214.629","no refusal");
click("end");state();assert(word("answer")==="0%"&&word("million")==="0","no error");
for(const k of [0,1,2000,50000,99999,100000]){
 nodes.slider.value=""+k;nodes.slider.fire("input");state();
 assert(Number(nodes.slider.value)===k,"range");
 close(Number(nodes.percent.value),maxR*k/1000,5.01e-9);
}
for(const value of ["", "-1", "abc", "NaN", "2", "1e400", "0x01"]){
 nodes.percent.value=value;nodes.percent.fire("change");
 assert(!nodes.notice.hidden,"invalid "+value);
}
nodes.percent.value="1%";nodes.percent.fire("keydown",{key:"Enter",preventDefault(){}});
assert(nodes.notice.hidden,"valid");state();
assert(word("answer")==="0.00332099%","manual 1 percent");
nodes.plot.fire("pointerdown",{pointerId:1,button:0,clientX:250});state();
assert(nodes.slider.value==="25000"&&nodes.plot.capture===1,"drag start");
nodes.plot.fire("pointermove",{pointerId:2,clientX:0});assert(nodes.slider.value==="25000","foreign");
nodes.plot.fire("pointermove",{pointerId:1,clientX:700});assert(nodes.slider.value==="81250","drag");
nodes.plot.fire("pointermove",{pointerId:1,clientX:900});assert(nodes.slider.value==="100000","clamp");
nodes.plot.fire("pointerup",{pointerId:1});
nodes.plot.fire("pointermove",{pointerId:1,clientX:90});assert(nodes.slider.value==="100000","drag end");
click("pickA");state("A");
JSON.stringify({checks:input.rows.length,ok:true});
"""


def check_node(node, page, data):
    source = HARNESS+"\n"+page.js+"\n"+TEST
    runner = (
        "const input="+json.dumps(data)+";\n"
        "const value=require('node:vm').runInNewContext("+json.dumps(source)+","
        "{input},{timeout:20000,contextCodeGeneration:{strings:false,wasm:false}});\n"
        "process.stdout.write(value);\n"
    )
    p = subprocess.run([node, "-"], input=runner, text=True, encoding="utf-8",
                       capture_output=True, timeout=35)
    if p.returncode != 0:
        raise RuntimeError(p.stderr[-2800:])
    assert json.loads(p.stdout) == {"checks": len(data["rows"]), "ok": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true", help="Fail if Node.js is absent")
    options = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    page = inspect_html()
    data = certificates()
    data["t0"], data["threshold"] = boundary()
    data.update(rows=samples(), ids=page.ids)
    print("PASS standalone HTML, exact fractions, degrees 7 / 1 / 8, threshold")
    node = shutil.which("node")
    if node:
        check_node(node, page, data)
        print("PASS Node: %d rational parameters, 4097 rates, presets, typing, slider, drag" %
              len(data["rows"]))
    elif options.require_node:
        raise RuntimeError("node executable is required")
    else:
        print("SKIP Node checks (node not found)")


if __name__ == "__main__":
    main()
