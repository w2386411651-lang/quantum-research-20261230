"""Offline consistency checks for shape.html, with optional interaction tests.

Use Python 3.10+ with --require-node to make the Node.js checks mandatory.
No browser, network or external data files are needed. These tests check the
illustration and displayed data, not the underlying asymptotic theorem or
the independent finite-query certificates in verify_shape_instance.py.
"""
import argparse
from fractions import Fraction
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
        self.tables = {}
        self.policy = ""
        self.script = ""
        self.style = ""
        self.scripts = 0
        self.cell = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        assert tag not in {"base", "link", "img", "iframe", "object", "embed", "form"}
        assert not {"src", "srcset", "action", "data", "poster"} & attrs.keys()
        assert not any(att.startswith("on") for att in attrs)
        if "id" in attrs:
            key = attrs["id"]
            assert key not in self.ids, key
            self.ids[key] = attrs
        if "href" in attrs:
            assert attrs["href"].startswith("#")
            self.refs.add(attrs["href"][1:])
        for key in ("for", "aria-labelledby", "aria-describedby"):
            self.refs.update(attrs.get(key, "").split())
        if tag == "meta" and attrs.get("http-equiv") == "Content-Security-Policy":
            self.policy = attrs["content"]
        if tag == "script":
            self.scripts += 1
        if tag == "table":
            self.rows = self.tables[attrs["id"]] = []
        if tag == "tr":
            self.rows.append([])
        if tag in {"th", "td"}:
            self.cell = ""
        if tag not in {"meta", "input", "br"}:
            self.stack.append(tag)

    def handle_data(self, data):
        if self.cell is not None:
            self.cell += data
        if self.stack and self.stack[-1] == "script":
            self.script += data
        if self.stack and self.stack[-1] == "style":
            self.style += data

    def handle_endtag(self, tag):
        assert self.stack.pop() == tag
        if tag in {"th", "td"}:
            self.rows[-1].append(self.cell.strip())
            self.cell = None


def read_page():
    source = (ROOT / "shape.html").read_text(encoding="utf-8")
    page = LocalPage()
    page.feed(source)
    page.close()
    assert not page.stack and page.refs <= page.ids.keys()
    assert page.scripts == 1
    for text in ("default-src 'none'", "base-uri 'none'", "form-action 'none'"):
        assert text in page.policy
    assert not re.search(r"@import|url\s*\(", page.style, re.I)
    assert not re.search(r"fetch|XMLHttpRequest|WebSocket|innerHTML|eval\(|https?://", page.script)
    for key in re.findall(r'(?:\$|put|attr|onClick)\("(\w+)"(?:,|\))', page.script):
        assert key in page.ids, key
    for text in ("分母是查询档位数", "每档至多计一次", "按所有整数 S 计，比例趋于零",
                 "不根据每档的小数部分另选极限点", "三种任务都保证答对", "未在量子硬件实测",
 "
                 "7,788", "7,787", "98,301,600", "196,603,200",
                 "v &lt; θ &lt; min(e,w)", "25%", "独立的有限整数例"):
        assert text in source, text
    assert [page.ids["slider"][s] for s in ("min", "max", "step")] == ["0", "2000", "1"]
    print("PASS: offline markup, local references, axis range and scope statements.")
    return page


def ratio(u):
    z = math.pi/math.sqrt(u)
    if u < 1.1:
        logu = math.log1p(u-1)
        half_defect = -math.expm1(-logu/2)
        return (-math.expm1(-logu)+(1+1/u)*math.sin(math.pi*half_defect)/z)/2
    return (1-1/u+(1+1/u)*math.sin(z)/z)/2


def bisect(lo, hi, below):
    for _ in range(64):
        mid = (lo+hi)/2
        if below(mid):
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def inverse(e):
    hi = 2.
    while ratio(hi) < e:
        hi *= 2
    return bisect(1., hi, lambda u: ratio(u) < e)


def cost(e, k):
    # Minimize the defining quadratic, independent of the rational display formula.
    x = min(1., 4*k/(2*e+3*k))
    return e*x*x+k*(1-x)*(1+1.5*(1-x))


def boundaries(e):
    # Locate the tangent from zero via the derivative of D(k)/k.
    def residual(a, k):
        x = min(1., 4*k/(2*a+3*k))
        return a*x*x
    a = bisect(0., 2., lambda k: residual(e, k) > residual(1., k))
    b = bisect(0., 2., lambda k: cost(1., k) < e)
    k0 = max(a, b)
    return a, b, e*k0/cost(1., k0)


def fixed(e, m, cut):
    a, b, m1 = cut
    if m == 0:
        k, q = 0., 0.
    elif m >= 2*e:
        k, q = 2., e
    elif m <= min(a, m1):
        k, q = a, m/a
    elif a <= m <= b:
        k, q = m, 1.
    else:
        k = bisect(max(a, b), 2., lambda x: m*cost(1., x) > e*x)
        q = m/k
    v, w = q*cost(e, k), q*cost(1., k)
    assert -1e-12 <= q <= 1+1e-12 and q*k <= m+1e-12
    assert v <= min(e, w)+1e-12
    return dict(e=e, k=k, q=q, v=v, w=w, value=min(e, w)-v)


def joint(m):
    if m == 0:
        return dict(e=None, u=None, k=0., q=0., v=0., w=0., value=0.)
    m = min(m, 1.)
    # Solve the stationary equation rather than evaluating its closed root.
    k = bisect(0., 2., lambda x: 32*x*x < m*(20+60*x-3*x*x))
    q = m/k
    e = q*cost(1., k)
    u = inverse(e)
    v = q*cost(e, k)
    assert abs(e-ratio(u)) < 2e-14 and k > 2*e
    assert abs(e-v-fixed(e, m, boundaries(e))["value"]) < 1e-12
    return dict(e=e, u=u, k=k, q=q, v=v, w=e, value=e-v)


def check_tables(page):
    rows = page.tables["table"][1:]
    ms = ["1/20", "1/10", "1/4", "32/77", "1/2", "3/4", "9/10", "1"]
    assert [row[0] for row in rows] == ms
    refs = []
    for row in rows:
        z = joint(float(Fraction(row[0])))
        assert row[1:5] == [f"{z[key]:.8f}" for key in ("e", "u", "k", "q")]
        assert row[5] == f"{z['value']*100:.4f}%"
        refs.append(z)
    assert abs(refs[3]["value"]-1296/5929) < 1e-13
    assert refs[-1]["value"] == .25
    for m, q, k, value in (
        (1/10, 3/10, 1/3, 4/45), (9/58, 27/58, 1/3, 4/29),
        (1/6, 5/12, 2/5, 5/34), (7/38, 7/19, 1/2, 3/19),
        (1/4, 7/24, 6/7, 17/96), (1/2, 1/4, 2, 3/16),
    ):
        row = fixed(.25, m, boundaries(.25))
        assert max(abs(row[key]-val) for key, val in zip(("q", "k", "value"), (q, k, value))) < 1e-13
    assert abs(fixed(.81, 2/3, boundaries(.81))["value"]-152/1629) < 1e-13
    table = page.tables["sizes"]
    triples = [[int(s.replace(",", "")) for s in row] for row in table[1:-1]]
    assert [r[0] for r in triples] == [2, 4, 27, 8191799, 8191805]
    assert [r[1] for r in triples] == [1, 12, 3033998, 1, 1]
    d = (8191799-4)//23
    assert [r[2]-r[1] for r in triples] == [0, 4*(d-1), -4*d, 4, 0]
    for col in (1, 2):
        assert sum(r[col] for r in triples) == int(table[-1][col].replace(",", "")) == 3034013
        assert sum(r[0]*r[col] for r in triples) == 98301600
    assert sum(r[0]*r[2] for r in triples[:3]) == 98301600//2
    assert math.ceil(C/math.asin(1/math.sqrt(98301600))) == 7787
    print("PASS: 8 joint rows, 7 fixed examples and both five-length partitions.")
    return ms, refs


def reference(page):
    ms, refs = check_tables(page)
    free = [joint(j/250) for j in range(501)]
    ratios = [1.00000001, 1.05, inverse(1/9), inverse(1/4), 1.5, inverse(.5), 2.,
              inverse(((4*math.sqrt(10)-5)/9)**2), 4., inverse(.81), 10., 1000.]
    cases = []
    for u in ratios:
        e = ratio(u)
        cut = boundaries(e)
        a, b, m1 = cut
        grid = [fixed(e, j/250, cut) for j in range(501)]
        assert all(x["value"] <= z["value"]+2e-13 for x, z in zip(grid, free))
        points = [0., 1e-7, 1/10, 9/58, 1/6, 7/38, 1/4, .5, 2/3, 1., 2., 20.,
                  a, b, m1, 2*e, 2*e*(1+3*e)/(5-e)]
        for x in (a, b, m1, 2*e):
            points.extend([x*(1-1e-6), x*(1+1e-6)])
        cases.append(dict(u=u, e=e, cut=cut, curve=[x["value"] for x in grid],
                          points=[[m, fixed(e, m, cut)] for m in points]))
    print("PASS: independent minima and stationary roots at", len(cases)*501, "curve samples.")
    return dict(cases=cases, free=free, budgets=ms, rows=refs)


DOM = r"""
class Element {
  constructor(attrs) {
    this.attrs=attrs;this.value=attrs.value||"";this.textContent="";
    this.hidden=("hidden" in attrs);this.disabled=false;
    this.style={};this.events={};
  }
  addEventListener(k,f){this.events[k]=f;}
  setAttribute(k,v){this.attrs[k]=String(v);}
  click(event={}){if(!this.disabled)this.events.click(event);}
  focus(){this.focused=true;}
  scrollIntoView(){this.scrolled=true;}
  getBoundingClientRect(){return {left:60,width:800};}
}
const elements={};
for(const [id,attrs] of Object.entries(input.ids))elements[id]=new Element(attrs);
const document={getElementById(id){
  if(!elements[id])throw Error("Missing element "+id);return elements[id];
}};
"""


TESTS = r"""
const txt=id=>$(id).textContent;
const click=id=>$(id).click();
function fill(id,value){$(id).value=String(value);$(id).events.input();}
function check(valid,why){if(!valid)throw Error(why);}
function near(val,ref,why,eps=1e-10){
  const z=typeof val==="number"?val:Number.parseFloat(val.replace(/^</,""));
  check(Number.isFinite(z)&&Math.abs(z-ref)<=eps,why+" "+val+" vs "+ref);
}
function percentage(id,v){
  near(txt(id),v*100,id,txt(id).startsWith("<")?.00010001:.00005001);
}
function graph(id,refs){
  const path=$(id).attrs.d;
  check(!path.includes("NaN")&&!path.includes("Infinity"),"finite curve "+id);
  const pts=path.match(/[ML]\d+ -?\d+\.\d+/g);
  check(pts.length===501,"point count "+id);
  for(const [j,pt] of pts.entries()){
    const [x,y]=pt.slice(1).split(" ").map(Number);
    near(x,2*j,id+" x");near(y,250-1000*refs[j],id+" y",.00000051);
  }
}
function displayed(m,p){
  check(!$("results").hidden&&$("planError").hidden,"valid state");
  percentage("q",p.q);percentage("share",p.value);
  near($("shortBar").style.width,100*p.q,"coverage",1e-6);
  near($("window").style.left,100*p.v,"left",1e-6);
  near($("window").style.width,100*p.value,"window",1e-6);
  for(const key of ["v","w","e"]){
    if(p[key]!==null)near(txt(key),p[key],"display "+key,5.01e-9);
  }
  if(m===0){
    check(txt("k")==="—"&&txt("blocks")==="0"&&txt("interval").includes("没有"),"zero");
    return;
  }
  near(txt("k"),p.k,"k scale",5.1e-9);
  near(txt("length"),1/(C*p.k),"coefficient per block",Math.max(5.1e-7,1e-8/p.k));
  near(txt("blocks"),p.q*p.k*C,"blocks",5.1e-7);
  near(txt("spent"),p.q*p.k,"used",5.1e-9);
  if(p.value>2e-6){
    const sides=txt("interval").split(" < θ < ");
    check(sides.length===2,"formatted interval");
    near(sides[0],p.v,"left label",5.01e-7);
    near(sides[1],Math.min(p.w,p.e),"right label",5.01e-7);
  }
}
function validatePlan(p,ref,why){
  for(const key of ["q","k","value","v","w","e"]){
    if(ref[key]===null)check(p[key]===null,"null "+key);
    else near(p[key],ref[key],why+" "+key,4e-9);
  }
}
graph("freePath",input.free.map(x=>x.value));
check(txt("fixed")==="18.7500%"&&txt("free")==="22.9460%","initial gains");
check(txt("q")==="25.0000%"&&txt("stage")==="已达上限","initial split");
check(txt("interval")==="0.062500 < θ < 0.250000","initial interval");
for(const [i,z] of input.free.entries()){
  fill("slider",4*i);
  const plan=joint(i/250);
  validatePlan(plan,z,"free curve "+i);
  percentage("free",z.value);
  if(z.u!==null)near(plan.u,z.u,"inversion");
  near($("dotFree").style.top,100-400*z.value,"upper marker");
  near($("guide").style.left,i/5,"cursor");
}
let states=0;
for(const row of input.cases){
  fill("ratio",row.u);
  const pp=params(row.u);
  near(pp.e,row.e,"ratio transform");
  for(const [i,key] of ["a","b","m1"].entries())near(pp[key],row.cut[i],"boundary "+key,1e-8);
  graph("fixedPath",row.curve);
  for(const [m,x] of row.points){
    fill("budget",m);
    validatePlan(fixedPlan(pp,m),x,"u="+row.u+" m="+m);
    percentage("fixed",x.value);
    near($("dotFixed").style.top,100-400*x.value,"fixed marker",1e-7);
    near($("guide").style.left,50*Math.min(m,2),"guide");
    displayed(m,x);
    states++;
  }
}
click("reset");
for(const [i,x] of input.rows.entries()){
  click("row"+i);
  check($("choose").scrolled&&$("budget").focused,"focus on sample");
  check($("budget").value===input.budgets[i],"table action");
  check($("pickFree").attrs["aria-pressed"]==="true","free mode");
  const m=readNumber("budget");
  displayed(m,x);percentage("free",x.value);
  click("useBest");
  near(Number($("ratio").value),x.u,"recommended ratio set");
  check($("pickFixed").attrs["aria-pressed"]==="true","fixed mode");
  displayed(m,x);percentage("fixed",x.value);
}
click("high");click("mEven");
check(txt("stage")==="小侧近等分"&&txt("q")==="100.0000%","near equal");
percentage("fixed",152/1629);
check(txt("uniform").includes("0.735634"),"equal segment");
click("pickFree");check(txt("stage")!=="小侧近等分","change scheme");
click("pickFixed");check(txt("stage")==="小侧近等分","restore scheme");
click("low");click("mLow");percentage("fixed",4/45);
click("mMiddle");percentage("fixed",3/16);
click("mTop");percentage("free",.25);
$("chart").click({clientX:260});near(Number($("budget").value),.5,"plot click");
$("chart").click({clientX:0});check(txt("fixed")==="0.0000%"&&$("useBest").disabled,"clamp left");
$("chart").click({clientX:980});near(Number($("budget").value),2,"clamp right");
fill("budget"," ３２／７７ ");percentage("free",1296/5929);
fill("ratio"," ３ / ２ ");near(readNumber("ratio"),1.5,"fullwidth fraction");
for(const x of ["",0,1,"1/2","1/0","12 / / 3","0x2","-4","NaN","2e999","Infinity"]){
  fill("ratio",x);
  check(!$("ratioError").hidden&&$("results").hidden&&txt("fixed")==="—","invalid ratio");
  check($("dotFixed").hidden&&$("fixedPath").attrs.visibility==="hidden","hidden ratio chart");
}
click("reset");
for(const x of ["","1/0","0/0","3/2/1","1e-900","1e800","0.-1","0x10","-1","NaN","3 4"]){
  fill("budget",x);
  check(!$("budgetError").hidden&&$("results").hidden&&txt("free")==="—","invalid budget");
  check($("guide").hidden&&$("dotFree").hidden&&$("dotFixed").hidden&&$("useBest").disabled,"hide pointer");
}
fill("budget","1e220");check(txt("free")==="25.0000%"&&txt("at").includes("已到上限"),"large budget");
fill("ratio","1e220");check(txt("fixed")==="<0.0001%","extreme ratio");
for(const id of ["fixed","free","v","w","e","q","k","spent","interval","length","choice"]){
  check(!/NaN|Infinity|undefined/.test(txt(id)),"invalid extreme output "+id);
}
click("reset");check(txt("fixed")==="18.7500%"&&$("results").hidden===false,"reset");
states;
"""


def interactions(page, payload, require_node):
    node = shutil.which("node")
    if not node:
        if require_node:
            raise SystemExit("Node.js is required by --require-node.")
        print("SKIP: Node.js unavailable. Only static and independent Python tests ran.")
        return
    program = DOM + "\n" + page.script + "\n" + TESTS
    runner = ("const input=" + json.dumps(dict(ids=page.ids, **payload), allow_nan=False) + ";\n"
              "const result=require('node:vm').runInNewContext(" + json.dumps(program) +
              ",{input},{timeout:30000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "console.log(result);")
    proc = subprocess.run([node, "-"], input=runner, encoding="utf-8", text=True,
                          capture_output=True, timeout=45)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2400:])
    count = sum(len(row["points"]) for row in payload["cases"])
    assert proc.stdout.strip() == str(count)
    print(f"PASS: {count} boundary and interior states, 501 slider positions, "
          "both curves, data table, scheme controls and invalid inputs.")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true",
                        help="Fail if Node.js cannot run the interaction tests.")
    args = parser.parse_args()
    page = read_page()
    interactions(page, reference(page), args.require_node)


if __name__ == "__main__":
    main()
