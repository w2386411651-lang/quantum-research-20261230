"""Check rotation.html offline (Python >=3.9). Optionally require Node.js.

python -B verify_rotation_html.py --require-node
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

from verify_rotation_stages import classify, check_record, sturm, variation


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
    raw = Path(__file__).with_name("rotation.html").read_text(encoding="utf-8")
    p = Page()
    p.feed(raw)
    p.close()
    assert p.scripts == 1 and p.refs <= p.nodes.keys()
    assert all(x in p.csp for x in ("default-src 'none'", "base-uri 'none'", "form-action 'none'"))
    assert not re.search(r"@import|\burl\s*\(|https?://", raw, re.I)
    assert not re.search(r"\b(fetch|WebSocket|eval|import|innerHTML|require|XMLHttpRequest)\b", p.script)
 for needle in ("13<i>t</i>²", "两次查询", "RuoyuLiu", "AI", "未经量子硬件实测",
                   "位输入", "BigInt", "基础四门", "合法标签", "旋转门可以重复使用"):
        assert needle in raw
    assert "@media(max-width:600px)" in p.css and "repeat(8,minmax" in p.css
    assert all(i in p.nodes for i in re.findall(r'\$\("(\w+)"\)', p.script))
    return p


def records(script):
    examples = json.loads(re.search(r"const CASES=(\[.*?\]);", script, re.S).group(1))
    expected = [[25,-9], [8,0,-1], [13,-10,1], [8,-8,1],
                [1,0,1,-1], [3,3,-1], [1,0], [1,-1]]
    assert [e["f"] for e in examples] == expected
    stages = [0,1,2,None,1,0,None,None]
    # Exact real roots, in ascending order, in the form (a+b sqrt(c))/d.
    roots = [[(9,0,0,25)], [(0,-1,2,4),(0,1,2,4)], [(5,-2,3,13),(5,2,3,13)],
             [(2,-1,2,4),(2,1,2,4)], [None], [(-3,-1,21,6),(-3,1,21,6)],
             [(0,0,0,1)], [(1,0,0,1)]]
    results = []
    scale = 10**8
    assert int(re.search(r"const SCALE=(\d+)n", script).group(1)) == scale
    for i, (item, stage) in enumerate(zip(examples, stages)):
        f = item["f"]
        r = classify(f)
        check_record(r)
        assert r["minimum"] == stage
        count = r["roots"]
        assert len(roots[i]) == len(item["roots"]) == len(f)-1-count["nonreal"]
        chain = sturm(tuple(f[::-1]))
        result = dict(minimum=stage, v=r["variations"], m=r["denominator_test"],
                      negative=count["below_zero"], inside=count["closed_unit"],
                      g=gcd(*f[:-1]), integral=r["integral_over_dyadics"], positions=[])
        for j, pair in enumerate(roots[i]):
            if pair is not None:
                a,b,c,d = pair
                if not b:
                    name = str(Q(a,d))
                    assert len(f)==2 and f[0]*a + f[1]*d == 0
                else:
                    u,v,w = f
                    assert u*(a*a+b*b*c)+v*a*d+w*d*d == 0 and 2*u*a + v*d == 0
                    assert (j==0) == (b<0)
                    tail = (str(abs(b)) if abs(b)!=1 else "") + "√"+str(c)
                    name = ("("+str(a).replace("-","−")+(" − " if b<0 else " + ")+tail+")"
                            if a else ("−" if b<0 else "")+tail)+"/"+str(d)
                assert item["roots"][j] == name
            else:
                assert item["roots"][j] == "唯一实根" and count["nonreal"] == 2
            lo, hi = -2*scale, 2*scale
            while hi-lo>1:
                mid = (lo+hi)//2
                if r["variations"][0] - variation(chain, Q(mid,scale)) > j:
                    hi = mid
                else:
                    lo = mid
            a,b = Q(lo,scale),Q(hi,scale)
            assert variation(chain,a)-variation(chain,b)==1
            if count["below_zero"] <= j < count["below_zero"]+count["closed_unit"]:
                assert classify(f,(max(0,a),b))["minimum"] == stage
            result["positions"].append(hi)
        results.append(result)
    print("PASS 8 exact classifications, irreducibility, Hermite counts and root brackets")
    return results


def read_case(bits):
    # Compute in the basis (1,r), r^2=2+2r, then r=1+sqrt(3).
    def mul(x, y):
        a,b = x
        c,d = y
        return a*c + 2*b*d, a*d + b*c + 2*b*d
    def add(x, y):
        return x[0]+y[0], x[1]+y[1]
    def times(x, k):
        return x[0]*k, x[1]*k
    def phase(n):
        return 1 - 2*(bin(n).count("1") % 2)
    digits = [1-2*int(x) for x in bits]
    outputs = []
    for h in range(16):
        U = []
        for b in range(2):
            weighted = (0,0)
            for i, weight in enumerate(((1,0),(0,1),(0,1),(2,2))):
                for j in range(4):
                    address = 4*i+j
                    weighted = add(weighted,times(weight,digits[16*b+address]*phase(h & address)))
            U.append(weighted)
        for w in range(2):
            m0, m1 = [times(U[b],digits[32+32*b+2*h]+phase(w)*digits[33+32*b+2*h])
                      for b in range(2)]
            F = [add(m0,mul((0,-1),m1)),add(mul((0,1),m0),m1)]
            for f in F:
                # 13t = 7 - 2r
                v = mul(f, f)
                for _ in range(3):
                    v = mul(v, (7,-2))
                a,b = v[0]+v[1], v[1]
                assert a >= 0 and a*a >= 3*b*b
                assert (a != 0) == (f != (0,0))
                outputs.append((a,b))
    assert (sum(x for x,y in outputs), sum(y for x,y in outputs)) == (512*13**3, 0)
    return outputs


def cases(script):
    info = records(script)
    sample = re.search(r'const SAMPLE="([01]{96})";',script).group(1)
    invert = lambda a: str(1-int(a))
    inputs = [sample, "0"*96, "".join(map(invert,sample))]
    inputs.extend(sample[:i]+invert(sample[i])+sample[i+1:] for i in range(96))
    assert len(set(inputs)) == 99
    rows = [dict(bits=s, values=read_case(s)) for s in inputs]
    assert rows[0]["values"][:4] == [(19520,-11136),(11264,-5504),(12800,6528),(3008,128)]
    assert [sum(a>0 for a,b in x["values"]) for x in rows[:3]] == [42,8,42]
    assert rows[2]["values"] == rows[0]["values"]
    assert all(abs(x)<2**53 for row in rows for pair in row["values"] for x in pair)
    print("PASS 99 inputs, 64 exact probabilities each; 42/64 legal in preset, 8/64 for all zero")
    return dict(info=info, rows=rows)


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
   replaceChildren(){this.children=[]},
   click(){if(!this.disabled)this.fire("click")}
 };
}
const nodes={};
for(const [key,a] of Object.entries(fixture.ids))nodes[key]=fake(key,a);
const document={createElement:fake,getElementById(id){ensure(id in nodes,"missing "+id);return nodes[id]}};
"""

CHECK = r"""
const text=k=>nodes[k].textContent;
const pressed=e=>e.attrs["aria-pressed"]==="true";
function verifyCase(i){
 const r=fixture.info[i],s=r.minimum??Infinity;
 ensure(example===i&&nodes.selector.value===String(i)&&data.stage===s,"case selection "+i);
 ensure(data.g===BigInt(r.g)&&data.m===BigInt(r.m)&&(data.leadOdd===1n)===r.integral,"coefficient checks");
 ensure(data.v.join()===r.v.join()&&text("sturm").includes(r.v.join("、")),"variations");
 ensure(data.inside===r.inside&&data.negative===r.negative,"closed interval");
 ensure(nodes.roots.children.length===r.positions.length&&nodes.markers.children.length===r.positions.length,"root count");
 for(let j=0;j<3;j++){
   ensure(nodes["step"+j].className==="step"+(j===s?" hit":j>s?" later":""),"step styles");
   ensure((text("state"+j)==="在此分开")===(j===s),"stage");
 }
 for(let j=0;j<4;j++)ensure(pressed(nodes["case"+j])===(j===i),"preset state");
 const exact=s===Infinity?"∞ · 始终等价":s+" 次";
 nodes.relMode.click();
 ensure(text("budget")===(s<2?"1 或 2 次":exact)&&pressed(nodes.relMode)&&!pressed(nodes.probMode),"relation mode");
 nodes.probMode.click();
 ensure(text("budget")===exact&&!pressed(nodes.relMode)&&pressed(nodes.probMode),"probability mode");
 ensure(active===r.negative,"first admissible root");
 r.positions.forEach((k,j)=>{
   const btn=nodes.roots.children[j],pin=nodes.markers.children[j],prev=active;
   ensure(data.points[j].upper===BigInt(k),"root bracket "+i);
   ensure(parseFloat(pin.style.left)>0&&parseFloat(pin.style.left)<100,"marker inside chart");
   ensure(btn.disabled===(j<r.negative||j>=r.negative+r.inside),"invalid root disabled");
   btn.click();
   ensure(active===(btn.disabled?prev:j)&&pressed(btn)===!btn.disabled,"physical root selection");
   ensure(text("axisCaption").includes(CASES[i].roots[active])&&text("budget")===exact,"same stage");
 });
}
function compare(index,upper){
 const row=fixture.rows[index];
 ensure(bits.join("")===row.bits&&highRoot===upper,"bits and conjugate "+index);
 ensure(pressed(nodes.low)!==upper&&pressed(nodes.high)===upper,"root controls");
 ensure(values.length===64&&DEN===1124864n,"denominator and length");
 let count=0;
 row.values.forEach(([a,b],j)=>{
   const [x,y]=values[j];
   ensure(x===BigInt(a)&&y===BigInt(upper?-b:b),"probability "+index+"/"+j);
   ensure((nodes.tiles.children[j].className==="yes")===(a>0),"tile color");
   if(a>0)count++;
 });
 ensure(text("legalCount")===count+" / 64","legality");
 ensure(text("status96").includes(CASES[2].roots[Number(upper)]),"conjugate display");
 const arr=nodes.xBits.children.concat(nodes.yBits.children);
 arr.forEach((e,j)=>ensure(e.textContent===row.bits[j]&&pressed(e)===(row.bits[j]==="1"),"digit "+j));
}
ensure(nodes.selector.children.length===8,"eight choices");
verifyCase(2);compare(0,false);
fixture.info.forEach((r,i)=>{
 nodes.selector.value=String(i);nodes.selector.fire("change");verifyCase(i);
});
for(let i=0;i<4;i++){nodes["case"+i].click();verifyCase(i)}
ensure(nodes.tiles.children.length===64&&nodes.xBits.children.length===32&&nodes.yBits.children.length===64,"panel sizes");
for(const upper of [false,true]){
 nodes[upper?"high":"low"].click();
 compare(0,upper);
 nodes.tiles.children.forEach((tile,j)=>{
   tile.click();
   const ok=fixture.rows[0].values[j][0]>0;
   ensure(selected===j&&pressed(tile)&&nodes.tiles.children.filter(pressed).length===1,"selected label");
   ensure(text("tileLabel")==="标签 "+j+" · "+(ok?"合法":"禁止"),"caption");
   ensure((text("probExact")==="0")===!ok&&(text("probShort")==="0%")===!ok,"zero probability");
   if(!j)ensure(text("probExact")==="(305 "+(upper?"+":"−")+" 174√3) / 17576","exact selected fraction");
 });
 nodes.invert.click();compare(2,upper);
 nodes.zero.click();compare(1,upper);
 nodes.reset.click();compare(0,false);
}
nodes.xBits.children.concat(nodes.yBits.children).forEach((btn,j)=>{
 btn.click();compare(3+j,false);
 nodes.high.click();compare(3+j,true);
 nodes.low.click();btn.click();compare(0,false);
});
JSON.stringify({ok:true,rows:fixture.rows.length})
"""


def run(node, page, data):
    data["ids"] = page.nodes
    src = STUB+"\n"+page.script+"\n"+CHECK
    runner = ("const data="+json.dumps(data)+";\n"
              "const result=require('node:vm').runInNewContext("+json.dumps(src)+","
              "{fixture:data},{timeout:18000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "process.stdout.write(result);\n")
    p = subprocess.run([node, "-"], input=runner, capture_output=True, timeout=26,
                       text=True, encoding="utf-8")
    if p.returncode:
        raise RuntimeError(p.stderr[-1800:])
    assert json.loads(p.stdout) == {"ok":True, "rows":99}
    print("PASS Node modes, selectors, 96 inputs, 64 labels and both conjugates vs Python")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to keep checks enabled.")
    page = inspect()
    data = cases(page.script)
    exe = shutil.which("node")
    if exe:
        run(exe, page, data)
    elif args.require_node:
        raise RuntimeError("Node.js is required")
    else:
        print("SKIP Node.js interaction test (executable not found)")
