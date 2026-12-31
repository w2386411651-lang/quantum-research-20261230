"""Presentation tests for unequal.html, using only local sibling data.

Python 3.10+ standard library. With Node.js 18+ also exercise the controls in
a small DOM stub. For rigorous proof verification see verify_unequal_dual.py,
verify_unequal_threshold.py, and verify_unequal_locate.py. This file only
checks the page and uses ordinary floats for separate sanity checks.
"""
import csv
from html.parser import HTMLParser
import json
from math import acos, asin, ceil, cos, pi, sin, sqrt
from pathlib import Path
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent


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
    source = (ROOT / "unequal.html").read_text("utf-8")
    page = LocalPage()
    page.feed(source)
    page.close()
    assert not page.stack and page.refs <= page.ids.keys()
    assert "default-src 'none'" in page.policy and "base-uri 'none'" in page.policy
    assert "form-action 'none'" in page.policy and "@media" in page.style
    assert not re.search(r"@import|url\s*\(", page.style, re.I)
    assert set(page.scripts) == {"main", "application/json"}
    code = page.scripts["main"]
    assert "BigInt" in code and "maxlength" not in page.ids["size"]
    assert not re.search(r"fetch|XMLHttpRequest|WebSocket|innerHTML|eval\(|https?://", code)
    for name in re.findall(r'(?:\$|show|click)\("(\w+)"', code):
        assert name in page.ids, name
 for snippet in ("本地理论研究稿", "
                    "每轮槽数 m", "判别轮数 T", "每个输入都要答对", "200 个精确分界",
                    "unequal-threshold.csv", "unequal-dual.csv", "A_ok", "离散下界",
                    "只查小侧", "9922", "4895"):
        assert snippet in source, snippet
    return page, json.loads(page.scripts["application/json"])


def load_bounds(data):
    with (ROOT / "unequal-threshold.csv").open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == "m T S feasible_A impossible_A c_1e11".split()
        table = [list(map(int, r)) for r in reader]
    assert table == data["rows"]
    keys = [(1, j) for j in range(2, 14)]
    keys += [(m, j) for m in (1, 2, 3, 8) for j in range(14, 61)]
    assert len(table) == 200 and [(r[0], r[1]) for r in table] == keys
    dual = {}
    with (ROOT / "unequal-dual.csv").open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == "m T S A_ok i angle p u v h g".split()
        for fields in reader:
            assert len(fields) == 11
            m, j, S, ok, index = map(int, fields[:5])
            order = dual.setdefault((m, j, S, ok), [])
            assert index == len(order) + 1
            order.append(index)
    assert list(dual) == [tuple(r[:4]) for r in table]
    for m, j, S, lo, hi, coefficient in table:
        assert len(dual[m, j, S, lo]) == j
        assert S < m / sin(pi / (4 * j))**2 < S + 1
        assert 2*m <= S and S + 9 <= lo < hi and 0 < coefficient < 2**53
    assert sum(r[4] > r[3] + 1 for r in table) == 122
    assert next(r[3] for r in table if r[:3] == [3, 46, 10291]) == 853424
    print("PASS: all 200 cutoffs agree with unequal-dual.csv and unequal-threshold.csv,",
          sum(map(len, dual.values())), "dual rows.")


def null_models(data):
    # Recompute an independent numeric version of the single-slot test.
    # Exact signs are certified separately by verify_unequal_locate.py.
    caps = [1, 4] + [int(1/sin(pi/(4*j+2))**2) for j in range(2, 79)]
    assert data["uniqueMax"] == caps
    tests = []
    extra = []
    improved = 0
    for S in range(1, 10001):
        h = 1/sqrt(S)
        t = 1 if S <= 2 else ceil(pi/(4*asin(h)))
        check = (0 if S == 1 else 1 if S <= 4 else ceil(pi/(4*asin(h))-.5)) + 1
        if S <= 2:
            required = S
        else:
            lo, hi = 0, pi/(4*t)
            for _ in range(55):
                d = (lo+hi)/2
                if (S-1)*sin(d) > cos(2*t*d):
                    hi = d
                else:
                    lo = d
            value = cos(2*t*acos(sqrt(1-h*h)*cos(d))) + h*sin(2*t*d)
            assert abs(value) > 1e-10
            required = t + int(value > 0)
        if required > t:
            extra.append(S)
        improved += required < check
        tests.append([t, check, required])
    assert extra == data["exceptions"] and len(extra) == 78 and improved == 4895
    print("PASS: 10000 single-slot results, 78 exceptions, 4895 savings over verification.")
    return tests


DOM = r"""
class Element {
  constructor(attrs={}){
    this.attrs=attrs;
    this.value=attrs.value||"";
    this.textContent="";
    this.hidden="hidden" in attrs;
    this.disabled=false;
    this.events={};
    this.children=[];
  }
  setAttribute(k,v){this.attrs[k]=String(v);}
  addEventListener(k,f){this.events[k]=f;}
  appendChild(e){this.children.push(e);return e;}
  replaceChildren(){this.children=[];}
  click(){if(!this.disabled)this.events.click();}
  focus(){this.focused=true;}
  scrollIntoView(){this.scrolled=true;}
}
const elements={};
for(const [id,attrs] of Object.entries(input.ids))elements[id]=new Element(attrs);
elements.data.textContent=input.json;
const document={
  getElementById(id){if(!elements[id])throw Error("unknown id "+id);return elements[id];},
  createElement(){return new Element();}
};
"""

TESTS = r"""
function check(x,label){if(!x)throw Error(label);}
const get=id=>$(id).textContent;
function fill(id,v,action="input"){$(id).value=String(v);$(id).events[action]();}
function go(id){$(id).click();}
function assertState(m,t,S,lo,A){
  const soon=BigInt(A)<=BigInt(lo), answer=soon?t:t+1;
  check(get("result")===answer+" 轮","answer "+[m,t,S,lo,A]);
  check(get("singletons")===String(S)&&$("tier").value===String(t),"row");
  check(get("blockCount")===String(S+1)&&get("addressCount")===(BigInt(A)+BigInt(S)).toString(),"address count");
  check($("panel").attrs["data-result"]===(soon?"fast":"late"),"result style");
  check($("rounds").children.length===t+1,"round count");
  check(get("fastBand")===S+" ≤ A ≤ "+lo&&get("lateBand")==="A ≥ "+(lo+1),"bands");
  check(get("positive").includes(String(lo))&&get("negative").includes(String(lo+1)),"two proofs");
  check(get("coverage").includes(lo+" 增到 "+(lo+1)),"adjacent cutoff");
  check($("copy").disabled===(m!==1)&&$("bad").hidden,"scope");
  check($("prev").disabled===(BigInt(A)===BigInt(S)),"minimum size");
}
assertState(1,4,26,35,35);
go("case35");assertState(1,4,26,35,36);
go("case35");assertState(1,4,26,35,35);
for(const [id,m,t,S,lo] of [["caseSmall",1,2,6,27],["case113",1,8,104,113],["caseWide",3,46,10291,853424]]){
  go(id);assertState(m,t,S,lo,lo);
  go(id);assertState(m,t,S,lo,lo+1);
}
let groups=0;
for(const [m,t,S,lo,oldHi,c] of input.bounds){
  const i=[1,2,3,8].indexOf(m);
  $("slots").children[i].click();
  check($("tier").children.length===(m===1?59:47),"selector size");
  fill("tier",t,"change");
  assertState(m,t,S,lo,lo);
  check(get("positive").includes(String(c)),"old witness");
  check(get("earlier").includes(oldHi===lo+1?"即可确定":String(oldHi-lo-1)+" 个长度"),"history");
  check($("early").hidden===(m!==1)&&$("regularGrid").children.length===47,"grid size");
  check($("slider").min===String(lo-9)&&$("slider").max===String(lo+10),"zoom");
  go("next");assertState(m,t,S,lo,lo+1);
  go("prev");assertState(m,t,S,lo,lo);
  go("late");assertState(m,t,S,lo,lo+1);
  go("fast");assertState(m,t,S,lo,lo);
  for(const A of [lo-9,lo,lo+1,lo+10]){
    fill("slider",A);assertState(m,t,S,lo,A);
    check($("slider").attrs["data-away"]==="false","inside");
  }
  for(const A of [S,oldHi,oldHi+1,10n**45n+1n]){
    fill("size",A);assertState(m,t,S,lo,A);
  }
  check($("slider").attrs["data-away"]==="true","outside");
  const cell=t<14?$("earlyGrid").children[t-2]:$("regularGrid").children[t-14];
  check(cell.children[0].textContent===String(lo+1)&&cell.attrs["data-selected"]==="true","chart");
  cell.click();assertState(m,t,S,lo,lo+1);
  if(m===1){
    go("copy");check(get("locate")===(t+1)+" 轮"&&get("aside").includes("相同"),"single-side match");
    go("prev");check(get("aside").includes("省一轮"),"single-side saving");
  }
  groups++;
}
for(let i=0;i<4;i++){
  $("stats").children[i].click();
  check($("slots").children[i].attrs["aria-pressed"]==="true","selector linkage");
  check($("stats").children[i].children[1].textContent===(i===0?59:47)+" 组","group sizes");
}
go("case35");
for(const raw of ["",0,25,"1e2","-1","35.0","1 0"]){
  fill("size",raw);
  check(!$("bad").hidden&&get("result")==="待输入"&&$("prev").disabled&&$("next").disabled,"invalid A");
  go("late");assertState(1,4,26,35,36);
}
fill("size"," ０３５ ");assertState(1,4,26,35,35);
const large=10n**4800n+1n;
fill("size",large);go("next");assertState(1,4,26,35,large+1n);
for(let S=1;S<=10000;S++){
  fill("nullSize",S);
  const [t,verify,needed]=input.single[S-1];
  check(get("decide")===t+" 轮"&&get("verify")===verify+" 轮"&&get("locate")===needed+" 轮","null "+S);
}
for(const raw of ["",0,"-1",10001,"1.2","1e4"]){
  fill("nullSize",raw);check($("nullResults").hidden&&!$("nullError").hidden,"bad S");
}
go("ordinary");check(get("locate")==="4 轮"&&!$("nullResults").hidden,"25");
go("exception");check(get("locate")==="5 轮","26");
groups;
"""


def interactions(page, data, expected):
    node = shutil.which("node")
    if not node:
        print("SKIP: Node.js unavailable. Only the noninteractive checks ran.")
        return
    payload = dict(ids=page.ids, json=page.scripts["application/json"],
                   single=expected, bounds=data["rows"])
    program = DOM + "\n" + page.scripts["main"] + "\n" + TESTS
    runner = ("const input=" + json.dumps(payload) + ";\n"
              "const result=require('node:vm').runInNewContext(" + json.dumps(program)
              + ",{input},{timeout:15000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "console.log(result);")
    proc = subprocess.run([node, "-"], input=runner, text=True, encoding="utf-8",
                          capture_output=True, timeout=25)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-1500:])
    assert proc.stdout.strip() == "200"
    print("PASS: all 200 interactive cases, 10000 single-slot entries, invalid input and 4801-digit A.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    page, data = read_page()
    load_bounds(data)
    expected = null_models(data)
    interactions(page, data, expected)
