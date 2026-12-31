"""Verify the offline groups.html against the rigorous sibling certificates.

Run from any directory with Python 3.11+ and python-flint 0.9.0. When
Node.js 18+ is available, exercise the page in a small DOM stub as well.
Use --require-node to require both checks. No browser, network or output
files. The graph is checked separately and never determines a query count.
"""
import argparse
import contextlib
from html.parser import HTMLParser
import io
import json
from math import isqrt
from pathlib import Path
import re
import shutil
import subprocess
import sys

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
    source = (ROOT / "groups.html").read_text(encoding="utf-8")
    page = LocalPage()
    page.feed(source)
    page.close()
    assert not page.stack and page.refs <= page.ids.keys()
    assert "default-src 'none'" in page.policy and "base-uri 'none'" in page.policy
    assert "form-action 'none'" in page.policy
    assert not re.search(r"@import|url\s*\(", page.style, re.I)
    assert set(page.scripts) == {"main", "application/json"}
    code = page.scripts["main"]
    assert not re.search(r"fetch|XMLHttpRequest|WebSocket|innerHTML|eval\(|https?://", code)
    for name in re.findall(r'(?:\$|show|attr|click)\("(\w+)"(?:,|\))', code):
        assert name in page.ids, name
    assert [page.ids["range"][key] for key in ("min", "max", "step")] == ["2", "5000", "1"]
 for snippet in ("
                    "117 组", "95 组", "22 组", "平面构造", "有限规模的查询次数以严格证书为准",
                    "verify_groups_ranges.py", "verify_groups_bounds.py", "groups-bounds.csv",
                    "98,301,600", "359 种等分", "104 种", "255 种", "1312 块 × 74925",
                    "1332 块 × 73800", "7787 次", "7788 次", "capacity-groups-refine.md",
                    "verify_groups_large_upper.py", "verify_groups_large_lower.py"):
        assert snippet in source, snippet
    return page


def verify_data(page):
    # Imports are relative to this standalone script's directory. The sibling
    # verifier locates its CSV via __file__, independently of the working dir.
    sys.dont_write_bytecode = True
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from verify_groups_bounds import bounds
    from verify_unequal_nullparallel import decide
    from verify_groups_ranges import check, rotate, trials
    lower = bounds()
    special = set(trials)
    expected, by_case = [], {}
    for K in (2, 3, 4, 8):
        ends, split, turn, extra = [], [], [], []
        counts = [0] * 4
        start = decide(1, 2*K)[0]
        by_case[K] = []
        for n in range(2, 5001):
            T, Q = decide(1, K*n)
            assert Q in (T, T+1)
            if T == len(ends) + start:
                ends.append(n)
            else:
                assert T == len(ends) + start - 1
                ends[-1] = n
            if Q == T:
                index = 0
            elif check(K, n):
                index = 1
                split.append(n)
            elif (K, n) in special:
                index = 2
                with contextlib.redirect_stdout(io.StringIO()):
                    rotate(K, n, T)
                special.remove((K, n))
                turn.append([n, *trials[K, n]])
            else:
                index = 3
                lower.remove((K, n, T))
                extra.append(n)
            counts[index] += 1
            # Feed an uncompressed oracle to the DOM test. Its expectations
            # use the proof results rather than the page's own lookup logic.
            by_case[K].append([T, T + int(index == 3), Q, index])
        assert sum(counts) == 4999
        expected.append(dict(K=K, start=start, ends=ends, split=split, turn=turn,
                             extra=extra, counts=counts))
    assert not lower and not special
    assert [sum(g["counts"][i] for g in expected) for i in range(4)] == [19879, 89, 6, 22]
    assert json.loads(page.scripts["application/json"]) == expected
    print("PASS: offline structure and all 19996 certified cases (19879 / 89 / 6 / 22).",
          flush=True)
    return by_case


def verify_large(page):
    """Replay both finite certificates and enumerate the divisors independently."""
    from flint import arb as R, ctx
    import verify_groups_large_upper as upper
    import verify_groups_large_lower as lower
    total, base, cutoff = (int(page.ids["large"][key]) for key in
                           ("data-total", "data-base", "data-cutoff"))
    assert (total, base, cutoff) == (upper.S, upper.T, upper.LIMIT) == (98_301_600, 7787, 1312)
    ks = sorted({k for d in range(1, isqrt(total)+1) if total % d == 0
                 for k in (d, total//d) if k >= 2})
    assert len(ks) == 359 and ks[103:105] == [1312, 1332]
    assert [total//k for k in ks[103:105]] == [74925, 73800]
    assert ks[0] == 2 and ks[-1] == total
    assert [page.ids["largeRank"][k] for k in ("min", "max", "step", "value")] == [
        "1", "359", "1", "104"]
    assert page.ids["largeK"]["id"] == "largeK"
    with contextlib.redirect_stdout(io.StringIO()):
        upper.main()  # All 104 constructions, including the final mixing weights.
        ctx.prec = 192
        margin = lower.calculate(total, base, 1000, ks[104])
        assert margin > R("0.00155")
    expected = [[k, total//k, base + int(k >= ks[104])] for k in ks]
    assert sum(row[2] == base+1 for row in expected) == 255
    print("PASS: 359 exact equal partitions of 98301600 (104 upper and 255 lower cases).",
          flush=True)
    return expected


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
  getAttribute(k){return this.attrs[k]??null;}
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
function check(x,w){if(!x)throw Error(w);}
const txt=id=>$(id).textContent;
const fill=(id,v)=>{$(id).value=String(v);$(id).events.input();};
const pick=id=>$(id).click();
const kinds=["plain","split","turn","extra"];
const labels=["直接定位","末两步调整","平面构造","严格下界"];
const rare=new Set();
let checked=0;

function assertCase(K,n){
  const [t,target,address,index]=input.oracle[K][n-2];
  const where=K+"/"+n;
  check(txt("size")===String(K*n),"count "+where);
  check(txt("answer")===target+" 次"&&txt("report")===target+" 次","block "+where);
  check(txt("decision")===t+" 次"&&txt("locate")===address+" 次","address "+where);
  check($("hero").attrs["data-kind"]===kinds[index]&&txt("badge")===labels[index],"certificate "+where);
  check($("params").hidden===(index!==2),"trials "+where);
  if(index===2){
    const [,u,v]=input.totals.find(r=>r.K===K).turn.find(x=>x[0]===n);
    check(txt("params").includes("u = "+u+"，v = "+v+"。"),"parameters "+where);
  }
  check($("minus").disabled===(n===2)&&$("plus").disabled===(n===5000),"edges "+where);
  check($("blocks").children.length===K&&$("error").hidden,"blocks "+where);
  check($("more1").attrs["data-more"]===String(target>t),"report lane "+where);
  check($("more2").attrs["data-more"]===String(address>t),"address lane "+where);
  const S=K*n, k=(K-1)/Math.sqrt(S),p=Math.PI/2;
  const f=k>=p?p/2:2.5*k-8*k*k/(p+3*k);
  const sd=S*(2*t*Math.asin(1/Math.sqrt(S))-p);
  check(txt("limit")===f.toFixed(5)&&txt("surplus")===sd.toFixed(5),"asymptotic "+where);
  check($("arrow").attrs.visibility===(sd>1?"visible":"hidden"),"arrow "+where);
}
function assertLarge(i){
  const [k,n,t]=input.large[i];
  const where=" K="+k;
  check($("largeK").value===String(k)&&$("largeRank").value===String(i+1),"large control"+where);
  check(txt("largeIndex")==="第 "+(i+1)+" / 359 种","large index"+where);
  check(txt("largeAnswer")===t+" 次"&&txt("largeN")===String(n),"large result"+where);
  check(txt("largeReason")===k+" 块 × "+n+" 个地址","large factors"+where);
  check($("largeHero").attrs["data-kind"]===(t===7787?"split":"extra"),"large status"+where);
  check($("largePrev").disabled===(i===0)&&$("largeNext").disabled===(i===358),"large edge"+where);
  check($("largeLeft").attrs["aria-pressed"]===String(i===103),"large left"+where);
  check($("largeRight").attrs["aria-pressed"]===String(i===104),"large right"+where);
}
assertCase(4,10);
assertLarge(103);
check($("choices").children.length===4&&$("entries").children.length===4,"selector counts");
for(const [i,g] of input.totals.entries()){
  $("choices").children[i].click();
  for(let n=2;n<=5000;n++){
    fill("n",n);
    assertCase(g.K,n);
    checked++;
  }
  const cells=$("entries").children[i].children;
  check(cells.length===4,"catalog columns");
  check(cells[0].children[1].textContent.includes(String(g.counts[0])),"ordinary count");
  for(let j=1;j<=3;j++){
    const buttons=cells[j].children.slice(1);
    check(buttons.length===g.counts[j],"catalog counts");
    for(const item of buttons){
      const n=Number(item.textContent),key=g.K+"/"+n;
      check(!rare.has(key)&&input.oracle[g.K][n-2][3]===j,"rare case "+key);
      item.click();
      assertCase(g.K,n);
      check(item.attrs["aria-pressed"]==="true","shortcut "+key);
      rare.add(key);
    }
  }
}
check(rare.size===117,"rare count");
for(const [id,k,v] of [["two",2,20],["four",4,10],["eight",8,5]]){
  pick(id);
  assertCase(k,v);
}
pick("small");assertCase(2,3);
pick("ordinary");assertCase(4,11);
pick("plus");assertCase(4,12);
pick("minus");assertCase(4,11);
for(const n of [2,5000,13,106,1117]){fill("range",n);assertCase(4,n);}
for(const raw of ["",0,"1e2","3.0",1,"5001","-23","2 3"]){
  fill("n",raw);
  check(!$("error").hidden&&$("minus").disabled&&$("plus").disabled,"invalid input");
  check($("hero").attrs["data-kind"]==="invalid"&&txt("answer")==="待输入","stale result");
}
fill("n"," ００１０ ");
assertCase(4,10);
assertLarge(103);  // The two experiments have independent controls.
check($("largeK").children.length===359,"all divisor options");
pick("largeNext");assertLarge(104);
pick("largePrev");assertLarge(103);
for(let i=0;i<input.large.length;i++){
  const item=$("largeK").children[i];
  check(item.value===String(input.large[i][0])&&item.textContent===item.value,"divisor option "+i);
  $("largeK").value=item.value;
  $("largeK").events.change();
  assertLarge(i);
}
pick("largeNext");assertLarge(358);
for(let i=358;i>=0;i--){
  fill("largeRank",i+1);
  assertLarge(i);
}
pick("largePrev");assertLarge(0);
pick("largeRight");assertLarge(104);
pick("largeLeft");assertLarge(103);
assertCase(4,10);
checked;
"""


def interactions(page, oracle, large, require_node):
    node = shutil.which("node")
    if not node:
        if require_node:
            raise SystemExit("Node.js is required by --require-node.")
        print("SKIP: Node.js unavailable. Only data and static checks ran.")
        return
    blob = page.scripts["application/json"]
    payload = dict(ids=page.ids, json=blob, oracle=oracle, totals=json.loads(blob), large=large)
    program = DOM + "\n" + page.scripts["main"] + "\n" + TESTS
    runner = ("const input=" + json.dumps(payload) + ";\n"
              "const result=require('node:vm').runInNewContext(" + json.dumps(program)
              + ",{input},{timeout:30000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "console.log(result);")
    proc = subprocess.run([node, "-"], input=runner, encoding="utf-8", text=True,
                          capture_output=True, timeout=45)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2000:])
    assert proc.stdout.strip() == "19996"
    print("PASS: 19996 DOM states, 117 quick picks, trends, 40-address comparison, input validation.")
    print("PASS: 359 large divisors by selector and slider, adjacent endpoints and isolation.")


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true",
                        help="Fail if the JavaScript tests cannot run.")
    args = parser.parse_args()
    page = read_page()
    oracle = verify_data(page)
    large = verify_large(page)
    interactions(page, oracle, large, args.require_node)


if __name__ == "__main__":
    main()
