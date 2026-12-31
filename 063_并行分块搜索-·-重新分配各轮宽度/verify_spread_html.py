"""Check spread.html against sibling manuscripts and exercise the inline JS.

Python 3.10+ standard library. Optional Node.js 18+ runs a local DOM stub.
No browser, network access or writes. This checks the presentation, not the
analytical theorems. The scripts referenced below are read as text only.
"""
import ast
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.scripts = {}, {}
        self.refs, self.stack = [], []
        self.csp = ""
        self.styles = ""

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        assert tag not in {"link", "object", "iframe", "img", "form", "base"}
        assert not {"src", "srcset", "data", "action"} & attrs.keys()
        assert not any(k.startswith("on") for k in attrs)
        if tag == "meta" and attrs.get("http-equiv") == "Content-Security-Policy":
            self.csp = attrs["content"]
        if "id" in attrs:
            name = attrs["id"]
            assert name not in self.ids
            self.ids[name] = attrs
        if "href" in attrs:
            assert attrs["href"].startswith("#")
            self.refs.append(attrs["href"][1:])
        for key in ("for", "aria-labelledby", "aria-describedby"):
            self.refs.extend(attrs.get(key, "").split())
        if tag == "script":
            self.which = attrs.get("type", "main")
            assert self.which not in self.scripts
            self.scripts[self.which] = ""
        if tag not in {"br", "input", "meta"}:
            self.stack.append(tag)

    def handle_endtag(self, tag):
        assert self.stack.pop() == tag, tag

    def handle_data(self, data):
        if self.stack and self.stack[-1] == "script":
            self.scripts[self.which] += data
        if self.stack and self.stack[-1] == "style":
            self.styles += data


def read_page():
    source = (ROOT / "spread.html").read_text("utf-8")
    page = Page()
    page.feed(source)
    page.close()
    assert not page.stack and set(page.refs) <= page.ids.keys()
    assert "default-src 'none'" in page.csp and "base-uri 'none'" in page.csp
    assert not re.search(r"url\s*\(|@import", page.styles, re.I)
    assert set(page.scripts) == {"main", "application/json"}
    assert page.ids["factor"]["type"] == "text" and "maxlength" not in page.ids["factor"]
    code = page.scripts["main"]
    assert "BigInt" in code and not re.search(r"\b(Number|parseInt|parseFloat|fetch|eval)\(", code)
    for name in re.findall(r'(?:\$|text)\("(\w+)"', code):
        assert name in page.ids, name
 for word in ("本地理论研究稿", "理想并行查询模型", "
                 "不按分支权重平均", "块长和每轮查询宽度同时乘", "上界", "零错误"):
        assert word in source
    return page, json.loads(page.scripts["application/json"])


def table(slug, width):
    rows = []
    source = (ROOT / ("capacity-spread-" + slug + ".md")).read_text("utf-8")
    for line in source.splitlines():
        if line.startswith("|") and line.endswith("|"):
            cells = [x.strip() for x in line[1:-1].split("|")]
            if len(cells) == width and cells[0].isdigit():
                rows.append(cells)
    assert len(rows) == 5, slug
    return rows


def constant(slug, key):
    source = (ROOT / ("verify_spread_" + slug + ".py")).read_text("utf-8")
    for stmt in ast.parse(source).body:
        if isinstance(stmt, ast.Assign) and getattr(stmt.targets[0], "id", None) == key:
            return ast.literal_eval(stmt.value)
    raise KeyError(key)


def verify_data(rows):
    assert len(rows) == 5
    scale = 10**34
    lower = constant("threshold", "LOWER")
    width = constant("width", "BOUNDS")
    for i, (row, th, ex, tr, wi) in enumerate(zip(
            rows, table("threshold", 6), table("example", 8),
            table("transfer", 7), table("width", 6))):
        K, n, m, J = [row[k] for k in ("K", "n", "m", "J")]
        assert [K, n, m, J] == list(map(int, th[:4])) == list(map(int, tr[:4]))
        assert [J, K, n, m] == list(map(int, ex[:4]))
        assert [n, J, row["qmax"]] == list(map(int, wi[:3])) == [n, J, width[i][1]]
        assert re.fullmatch(r"\d+\.\d{34}", th[4])
        assert row["U"] == lower[i] == th[4].replace(".", "")
        u = int(row["U"])
        b, a = m-n, u//scale + 1
        assert (u+scale)//scale == a == int(th[-1])
        assert [b, a, (J-1)*b+a] == list(map(int, tr[4:]))
        assert [b, a] == list(map(int, ex[4:6]))
        assert ex[6] == f"({m-a}, {a})" and row["weight"] == ex[7]
        # Recover Farey parents from the first interior rational p/d.
        # Every reduced fraction strictly between them has denominator >= d.
        d = int(row["first"])
        p = u*d//scale+1
        assert 64 * 10**15 < d and u*d < p*scale < (u+1)*d
        left = pow(p, -1, d)
        right = d-left
        x = (p*left-1)//d
        y = p-x
        assert right > 0 and y*left-x*right == 1
        assert x*scale < u*left and (u+1)*right < y*scale
        for q in (1, 10, 100, d-1, d, d+1, 10**34, 10**110+1):
            lo = u*q//scale+1
            hi = -(-(u+1)*q//scale)
            assert q*b < lo <= hi and 2*hi < m*q
            if q < d or q == scale:
                assert lo == hi
            if q == d:
                assert hi == lo+1
    print("PASS: five rows, 34-digit intervals, first ambiguity, weights, budgets and width limits.")


STUB = r"""
class Element {
  constructor(attrs={}){
    this.attrs=attrs;
    this.value=attrs.value||"";
    this.hidden="hidden" in attrs;
    this.disabled=false;
    this.textContent="";
    this.children=[];
    this.events={};
    this.style={};
  }
  setAttribute(k,v){this.attrs[k]=String(v);}
  appendChild(el){this.children.push(el);return el;}
  replaceChildren(){this.children=[];}
  addEventListener(k,f){this.events[k]=f;}
  click(){if(!this.disabled)this.events.click();}
}
const elements={};
for(const [id,attrs] of Object.entries(input.ids))elements[id]=new Element(attrs);
elements.data.textContent=input.data;
elements.cases.appendChild(new Element());
const document={
  getElementById(id){if(!elements[id])throw new Error("Missing "+id);return elements[id];},
  createElement(){return new Element();}
};
"""

TESTS = r"""
function check(ok,label){if(!ok)throw new Error(label);}
function show(id){return $(id).textContent;}
function type(s){$("factor").value=s;$("factor").events.input();}
function label(lo,hi){return lo===hi?String(lo):"["+lo+", "+hi+"]";}
let checks=0;
function one(i,q){
  const r=rows[i], n=q*BigInt(r.n), m=q*BigInt(r.m), b=m-n, S=10n**34n;
  const u=BigInt(r.U)*q, v=u+q, sum=BigInt(r.J-1)*b;
  const lo=(u+S)/S, hi=v/S+(v%S===0n?0n:1n), exact=lo===hi;
  check((lo-1n)*S<=u&&lo*S>u&&(hi-1n)*S<v&&hi*S>=v,"bound convention");
  check(!$("result").hidden&&$("empty").hidden&&$("invalid").hidden&&!$("more").hidden,"valid");
  check(show("K")===String(r.K)&&show("J")===String(r.J),"block count and rounds");
  check(show("length")===String(n)&&show("budget")===String(m),"scaling");
  check(show("answer")===label(lo,hi)&&show("last")===label(lo,hi),"last");
  check(show("prefix")===String(b)&&show("total")===label(sum+lo,sum+hi),"total");
  check(show("vector")==="("+b+" × "+(r.J-1)+" 轮，"+label(lo,hi)+")","vector");
  check(show("numerator")===r.U&&show("first")===r.first,"constants");
  check(show("status")===(exact?"唯一整数":"仅有上下界"),"ambiguity label");
  check(show("ePair")===n+" + "+b&&show("gPair")===(m-hi)+" + "+hi,"allocation");
  check(exact||show("gLabel").includes("上界"),"upper endpoint only");
  check($("plot").children.length===r.J&&$("plot").attrs["data-state"]===(exact?"exact":"range"),"chart");
  check($("plot").children.every((el,j)=>el.title.endsWith(j===r.J-1?label(lo,hi):String(b))),"all rounds");
  check($("unit").hidden===(q!==1n)&&$("scaled").hidden===(q===1n),"single scale");
  check(show("weight")===(q!==1n?"":r.weight==="1"?"1":"≈ "+r.weight),"weight");
  if(q===1n)check(show("recipe").includes(i<2?"全部使用 G":"相干混合"),"mixture");
  check(show("coverage")==="1 ≤ q ≤ "+r.qmax,"coverage");
  const covered=q<=BigInt(r.qmax);
  check($("scope").attrs["data-state"]===(covered?"proved":"unknown"),"width range");
  if(covered)check(show("limitNote").includes("降至 "+(m-1n))&&show("limitNote").includes("放开所有"),"width model");
  else check(show("limitNote").includes("未覆盖"),"outside range");
  checks++;
}
check(show("answer")==="318"&&show("total")==="2220","initial");
for(let i=0;i<5;i++){
  $("cases").children[i+1].click();
  check(choices[i].attrs["aria-pressed"]==="true","case selection");
  const r=rows[i], f=BigInt(r.first);
  $("reset").click();one(i,1n);check($("minus").disabled,"lower limit");
  $("plus").click();one(i,2n);$("minus").click();one(i,1n);
  $("ten").click();one(i,10n);$("hundred").click();one(i,100n);
  $("widthCheck").click();one(i,BigInt(r.qmax));
  $("plus").click();one(i,BigInt(r.qmax)+1n);
  $("ambiguous").click();one(i,f);
  check(show("status")==="仅有上下界","first ambiguous");
  $("minus").click();one(i,f-1n);
  for(const q of [f+1n,9007199254740993n,10n**34n,10n**35n+7n,10n**4800n+99n]){
    type(String(q));one(i,q);
  }
}
type(" ００３ ");one(4,3n);
$("cases").children[1].click();one(0,3n);
for(const s of ["","0"," 000 ","-1","1.2","2e9","1,000","0x10","<b>","5 0"]){
  type(s);check($("result").hidden&&$("more").hidden&&!$("invalid").hidden&&$("plus").disabled,"invalid");
}
$("reset").click();one(0,1n);
checks;
"""


def interactions(page):
    node = shutil.which("node")
    if not node:
        print("SKIP: Node.js missing. Static and arithmetic checks only.")
        return
    payload = dict(ids=page.ids, data=page.scripts["application/json"])
    js = STUB + "\n" + page.scripts["main"] + "\n" + TESTS
    runner = ('const input=' + json.dumps(payload) + ';\n'
              'const count=require("node:vm").runInNewContext(' + json.dumps(js) +
              ',{input},{timeout:10000,contextCodeGeneration:{strings:false,wasm:false}});\n'
              'console.log(count);\n')
    proc = subprocess.run([node, "-"], input=runner, text=True, encoding="utf-8",
                          capture_output=True, timeout=20)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-1700:])
    assert proc.stdout.strip() == "73", proc.stdout
    print("PASS: 73 states, 4801-digit inputs, all ambiguity and width boundaries, invalid input recovery.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    page, data = read_page()
    verify_data(data)
    interactions(page)
