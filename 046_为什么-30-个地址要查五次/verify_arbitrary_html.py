"""Offline consistency and interaction checks for arbitrary.html.

Python 3.10+ standard library. Use --require-node for mandatory interactive
checks under Node.js. Run from any directory. No browser or network needed.
The independent reference evaluates the per-block quadratic and bisects the
near-equal crossing. This checks the illustration, not the underlying theorem.
"""
import argparse
from html.parser import HTMLParser
import json
import math
from pathlib import Path
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
C = math.pi/4


class LocalPage(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = {}
        self.refs = set()
        self.stack = []
        self.scripts = {}
        self.style = ""
        self.policy = ""

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        assert tag not in {"link", "img", "form", "object", "iframe", "base", "embed"}
        assert not {"src", "srcset", "action", "data", "poster"} & attrs.keys()
        assert not any(a.startswith("on") for a in attrs)
        if "id" in attrs:
            key = attrs["id"]
            assert key not in self.ids
            self.ids[key] = attrs
        if "href" in attrs:
            assert attrs["href"].startswith("#")
            self.refs.add(attrs["href"][1:])
        for k in ("for", "aria-describedby", "aria-labelledby"):
            self.refs.update(attrs.get(k, "").split())
        if tag == "meta" and attrs.get("http-equiv") == "Content-Security-Policy":
            self.policy = attrs["content"]
        if tag == "script":
            self.key = attrs.get("type", "main")
            assert self.key not in self.scripts
            self.scripts[self.key] = ""
        if tag not in ("meta", "input", "br"):
            self.stack.append(tag)

    def handle_endtag(self, tag):
        assert self.stack.pop() == tag

    def handle_data(self, data):
        if self.stack and self.stack[-1] == "script":
            self.scripts[self.key] += data
        if self.stack and self.stack[-1] == "style":
            self.style += data


def read_page():
    source = (ROOT / "arbitrary.html").read_text(encoding="utf-8")
    page = LocalPage()
    page.feed(source)
    page.close()
    assert not page.stack and page.refs <= page.ids.keys()
    assert "default-src 'none'" in page.policy and "base-uri 'none'" in page.policy
    assert "form-action 'none'" in page.policy
    assert not re.search(r"@import|url\s*\(", page.style, re.I)
    assert set(page.scripts) == {"main"}
    code = page.scripts["main"]
    assert not re.search(r"fetch|XMLHttpRequest|WebSocket|innerHTML|eval\(|https?://", code)
    for name in re.findall(r'(?:\$|show|attr|click)\("(\w+)"(?:,|\))', code):
        assert name in page.ids, name
    for text in ("按全部整数 S 计", "档位", "分母", "1 − 1/u", "地址占比",
                 "1/4", "13.3451%", "25%", "1.93110", "2.29325",
 "
                 "不能核定某个有限数据库的查询次数", "min(b, r) − a",
                 "a ≥ rb", "3t³ + 11t² + 3t − 1 = 0"):
        assert text in source, text
    assert [page.ids["sweep"][k] for k in ("min", "max", "step")] == ["0","10000","1"]
    print("PASS: offline markup, local references and limiting claims.")
    return page


def E(u):
    if u == 1:
        return 0
    if u == math.inf:
        return C
    lam = 1/math.sqrt(u)
    return (1-lam**2)*C/2 + (1+lam**2)*math.sin(math.pi*lam)/(8*lam)


def minimum(e, k):
    """Minimum of e*x^2 + k*(1-x + 3/2*(1-x)^2) on the closed unit interval."""
    if k == 0:
        return 0.
    if math.isinf(k):
        return e
    x = min(1., 4*k/(2*e+3*k))
    return e*x*x + k*(1-x)*(1+1.5*(1-x))


def best(u):
    e = E(u)
    lo, hi = 0., 2*C
    for _ in range(64):
        mid = (lo+hi)/2
        if minimum(C,mid) < e:
            lo = mid
        else:
            hi = mid
    k = hi if 1 < u < math.inf else 0 if u == 1 else 2*C
    r = e/C
    even = (e - minimum(e,k))/C
    mix = (1-r)*r
    assert -1e-14 <= even <= mix+1e-14 and 0 <= mix <= .25
    return [r, k, mix, max(0., even)]


def evaluate(u, shape):
    e = E(u)
    def cost(a):
        total = math.fsum(float(w) for _,w in shape)
        return math.fsum(w*minimum(a, 1/float(z) if float(z) else math.inf)
                         for z,w in shape)/(total*C)
    x, y, z = cost(e), cost(C), e/C
    gain = min(y,z)-x
    assert y*z-1e-13 <= x <= min(y,z)+1e-13
    assert -1e-13 <= gain <= z*(1-z)+1e-13
    return [x,y,z,max(0.,gain)]


def reference():
    low, high = 1., 4.
    for _ in range(60):
        mid = (low+high)/2
        if E(mid) < C/2:
            low = mid
        else:
            high = mid
    u_mix = high
    assert abs(u_mix - 1.931095532601664) < 1e-13
    assert abs(best(u_mix)[2]-.25) < 1e-14
    lo, hi = 0., 1.
    for _ in range(60):
        t = (lo+hi)/2
        if 3*t**3+11*t**2+3*t < 1:
            lo = t
        else:
            hi = t
    low, high = 1., 4.
    for _ in range(60):
        mid = (low+high)/2
        if E(mid) < minimum(C,2*C*t):
            low = mid
        else:
            high = mid
    u_near = high
    assert abs(u_near-2.293254206367129) < 1e-13
    assert abs(best(u_near)[3]-.13345111826265227) < 1e-14
    profiles = [
        [[0,1],["inf",1]], [[0,1],[4,2],["inf",1]],
        [["inf",1]], [[0,1]], [[.2,1],[.7,2],[1.5,3],[30,4]],
        [[0,.5],[1,0],["inf",.25],[2.3,.25]], [[3.322000830650383,1]],
        [[1e-8,2],[1e7,1]], [[.6366197723675814,1],[1.12,2],["inf",1]],
    ]

    def entry(u):
        return [best(u), [evaluate(u, rows) for rows in profiles]]

    grid = [entry(500/(500-j) if j < 500 else math.inf) for j in range(501)]
    extra = {str(u):entry(u) for u in
             [1.00000001,1.05,1.1,1.5,1.931095532601664,2,2.293254206367129,4,10,101,1e6]}
    print("PASS: independent quadratic minima, both peaks and",
          (len(grid)+len(extra))*len(profiles), "weighted references.",flush=True)
    return dict(profiles=profiles,grid=grid,extra=extra)


DOM = r"""
class Element {
  constructor(attrs={}){
    this.attrs=attrs;
    this.value=attrs.value||"";
    this.textContent="";
    this.hidden="hidden" in attrs;
    this.disabled=false;
    this.events={};
    this.style={};
    this.children=[];
  }
  setAttribute(k,v){this.attrs[k]=String(v);}
  addEventListener(k,f){this.events[k]=f;}
  appendChild(e){e.parent=this;this.children.push(e);return e;}
  remove(){this.parent.children=this.parent.children.filter(x=>x!==this);}
  replaceChildren(){this.children=[];}
  click(){if(!this.disabled)this.events.click();}
  focus(){this.focused=true;}
  scrollIntoView(){this.scrolled=true;}
}
const elements={};
for(const [id,attrs] of Object.entries(input.ids))elements[id]=new Element(attrs);

const document={
  getElementById(id){if(!elements[id])throw Error("unknown id "+id);return elements[id];},
  createElement(){return new Element();}
};
"""


TESTS = r"""
const txt=id=>$(id).textContent;
const pick=id=>$(id).click();
const fill=(field,value)=>{
  const el=typeof field==="string"?$(field):field;
  el.value=String(value);el.events.input();
};
const check=(x,w)=>{if(!x)throw Error(w);};
function near(value,ref,why,eps=1e-10){
  const v=typeof value==="number"?value:Number.parseFloat(value.replace(/^</,""));
  check(Number.isFinite(v)&&Math.abs(v-ref)<eps,why+" "+value+" vs "+ref);
}
const percent=(id,gain)=>near(txt(id),gain*100,id,txt(id).startsWith("<")?.000101:.00005001);
const prop=(i,j)=>$("rows").children[i].children[j];
function apply(values){
  pick("copyEven");
  check($("rows").children.length===1,"one row");
  for(let i=0;i<values.length;i++){
    if(i)pick("add");
    fill(prop(i,0),values[i][0]);fill(prop(i,1),values[i][1]);
  }
}
function assertChart(id,f){
  const path=$(id).attrs.d;
  check(!path.includes("NaN")&&!path.includes("Infinity"),"finite graph");
  const pts=path.match(/[ML]\d+ -?\d+\.\d+/g);
  check(pts.length===501,"plot points "+id);
  for(let j=0;j<=500;j++){
    const [x,y]=pts[j].slice(1).split(" ").map(Number);
    near(x,2*j,"abscissa");near(y,250-1000*f(input.grid[j]),"plot "+id,.0000051);
  }
}
function results(entry,profile){
  const [[r,k,mix,even],vals]=entry;
  const [a,b,z,g]=vals[profile];
  percent("bestMix",mix);percent("bestEven",even);percent("mine",g);
  check(!$("mineDot").hidden&&$("minePath").attrs.visibility==="visible","shape plotted");
  check($("shapeError").hidden&&$("ratioError").hidden,"valid input");
  near($("mixDot").style.top,100-400*mix,"mix dot");
  near($("evenDot").style.top,100-400*even,"even dot");
  near($("mineDot").style.top,100-400*g,"custom dot");
  near($("benefit").style.width,100*g,"benefit width");
  near($("benefit").style.left,100*a,"benefit left");
  [a,b,z].forEach((q,i)=>{
    near(txt("cut"+i),q,"threshold",.00000501);
    near($("bar"+i).style.width,100*q,"threshold bar");
  });
  if(g>1.1e-5){
    const sides=txt("interval").split(" < θ < ");
    check(sides.length===2,"interval output");
    near(sides[0],a,"left endpoint",.00000501);
    near(sides[1],Math.min(b,z),"right endpoint",.00000501);
  }
}
const home="1.931095532601664",nearPeak="2.293254206367129";
assertChart("mixPath",entry=>entry[0][2]);
assertChart("evenPath",entry=>entry[0][3]);
results(input.extra[home],0);
check(txt("mine")==="25.0000%"&&txt("interval")==="0.25000 < θ < 0.50000","home");
for(const [id,u] of [["u15","1.5"],["u4","4"],["u10","10"],["peakMix",home],["peakEven",nearPeak]]){
  pick(id);results(input.extra[u],0);check($(id).attrs["aria-pressed"]==="true","selected "+id);
}
check(txt("bestEven")==="13.3451%","equal peak");
pick("triple");results(input.extra[nearPeak],1);
for(const [u,entry] of Object.entries(input.extra)){
  fill("ratio",u);pick("copyMix");
  const [r,k,mix,even]=entry[0];
  near(Number(prop(0,1).value),r,"mixed short");
  near(Number(prop(1,1).value),1-r,"mixed long");
  near($("benefit").style.width,100*mix,"copied mix");
  pick("copyEven");check(prop(0,3).disabled,"prevent empty shape");
  near(1/Number(prop(0,0).value),k,"copied k",2e-9);
  near($("benefit").style.width,100*even,"copied near");
}
let count=0;
for(const [i,vals] of input.profiles.entries()){
  pick("u4");apply(vals);assertChart("minePath",entry=>entry[1][i][3]);
  const sum=vals.reduce((s,v)=>s+v[1],0);
  vals.forEach((v,j)=>near(prop(j,2).textContent,100*v[1]/sum,"weight share",.00005001));
  for(const [u,entry] of Object.entries(input.extra)){
    fill("ratio",u);results(entry,i);count++;
  }
  for(const [j,entry] of input.grid.entries()){
    fill("sweep",20*j);results(entry,i);
    near($("pointer").style.left,j/5,"current guide",1e-7);
    check($("copyMix").disabled===(j===0||j===500),"endpoint preset");
    count++;
  }
}
pick("u4");pick("triple");prop(1,3).click();
results(input.extra["4"],0);
check(prop(1,0).focused&&prop(1,0).attrs["aria-label"]==="第 2 行相对长度","focus on deletion");
for(const value of ["",0,.99,"_","1/2","1.2.3","false","1e555"]){
  fill("ratio",value);
  check(!$("ratioError").hidden&&txt("bestEven")==="—"&&txt("mine")==="—","invalid u");
  check($("mineDot").hidden&&$("copyEven").disabled&&$("pointer").hidden,"invalid u marker");
}
fill("ratio"," ４．０ ");results(input.extra["4"],0);
for(const field of [0,1]){
  for(const value of ["",-1,"∞∞","1/2",".","2e400","1e-400","0x1","1 2"]){
    pick("half");fill(prop(0,field),value);
    check(!$("shapeError").hidden&&txt("mine")==="—"&&txt("cut0")==="—","invalid row");
    check($("benefit").style.width==="0%"&&$("minePath").attrs.visibility==="hidden","invalid graph");
  }
}
pick("half");fill(prop(1,1),"inf");check(!$("shapeError").hidden,"infinite weight");
fill(prop(0,1),0);fill(prop(1,1),0);check(!$("shapeError").hidden,"zero weights");
fill(prop(0,1),"1e308");fill(prop(1,1),"1e308");results(input.extra["4"],0);
fill("ratio","1e220");check(txt("bestMix")==="<0.0001%"&&txt("bestEven")==="<0.0001%","tail");
fill("ratio","∞");check(txt("mine")==="0.0000%"&&txt("bestMix")==="0.0000%","endpoint");
pick("peakMix");pick("half");results(input.extra[home],0);
count;
"""


def interactions(page, data, require_node):
    node = shutil.which("node")
    if not node:
        if require_node:
            raise SystemExit("Node.js is required by --require-node.")
        print("SKIP: Node.js unavailable. Only static and Python checks ran.")
        return
    payload = dict(ids=page.ids, **data)
    program = DOM + "\n" + page.scripts["main"] + "\n" + TESTS
    runner = ("const input=" + json.dumps(payload,allow_nan=False) + ";\n"
              "const result=require('node:vm').runInNewContext(" + json.dumps(program)
              + ",{input},{timeout:30000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "console.log(result);")
    proc = subprocess.run([node, "-"], input=runner, encoding="utf-8", text=True,
                          capture_output=True, timeout=45)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2500:])
    total = (len(data["grid"])+len(data["extra"]))*len(data["profiles"])
    assert proc.stdout.strip() == str(total)
    print(f"PASS: {total} DOM states, 501 points per curve, presets, editing and invalid inputs.")


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true",
                        help="Fail if the JavaScript tests cannot run.")
    args = parser.parse_args()
    page = read_page()
    interactions(page, reference(), args.require_node)


if __name__ == "__main__":
    main()
