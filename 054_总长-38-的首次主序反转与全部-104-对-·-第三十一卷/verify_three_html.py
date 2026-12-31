"""Cross-check the offline page against the volume's classification routines.

Run python -B verify_three_html.py --require-node from any directory. Keep
three.html, verify_continuum_example.py, verify_three_small.py,
three_certificates.py and verify_three_large.py alongside this file.
The paper's certificate checkers can be run separately. This script tests
the classification and the user interface, not the underlying SDP witnesses.
"""
import argparse
from collections import Counter
from fractions import Fraction
from html.parser import HTMLParser
import json
from math import inf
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
    source = (ROOT / "three.html").read_text(encoding="utf-8")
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
 for text in ("第三十卷", "恰有一个标记", "最坏情况下", "单槽标准位查询", "
                 "理想查询模型", "未测量硬件耗时", "总长 N ≤ 33 或余长 S ≤ 25",
                 "135 种分拆", "12 个有限阈值", "65 种", "70 种", "至少 4 次",
                 "verify_continuum_example.py", "verify_three_small.py",
                 "verify_three_large.py", "verify_three_html.py"):
        assert text in source, text
    assert "BigInt(" in code
    assert [int(page.ids["slider"][name]) for name in ("min", "max", "step")] == [15,647,1]
    print("PASS: standalone page, references, scope and offline policy.", flush=True)
    return page


def reference():
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(ROOT))
    import verify_continuum_example as prev
    import verify_three_small as small
    import verify_three_large as large
    for mod in (prev, small, large):
        assert Path(mod.__file__).resolve().parent == ROOT

    # pi < 22/7 and the fifth-degree upper Taylor polynomial for sine.
    # Exact location at N<=33, or empty-or-single identification at S<=25.
    for den, lower in ((18, 33), (16, 26 + Fraction(1,128))):
        x = Fraction(22, 7*den)
        assert 0 < x < 1 and lower * (x - x**3/6 + x**5/120)**2 < 1

    totals = [1] + [0]*33
    for k in range(1,34):
        for n in range(k,34):
            totals[n] += totals[n-k]

    catalog = []
    counts = Counter()
    for n in range(1,34):
        seen = set()
        for p in prev.partitions(n):
            assert sum(p) == n and min(p) >= 1 and p not in seen
            assert p == tuple(sorted(p, reverse=True))
            seen.add(p)
            q = small.queries(p)
            assert q in range(5) and (q <= 3) == small.at_most_three(p)
            if n <= 22 or q <= 2:
                assert q == prev.queries(p)
            if p[0] >= 15:
                assert (q <= 3) == large.at_most_three_large(p)
            counts[q] += 1
            label = "+".join(str(a) if m==1 else f"{a}×{m}" for a,m in Counter(p).items())
            catalog.append((label, q, n, p[0]))
        assert len(seen) == totals[n]
    assert len(catalog) == 53962
    assert [counts[j] for j in range(5)] == [33,65,758,10319,42787]
    assert list(small.FRONT) == list(range(23,30))
    assert sum(map(len, small.FRONT.values())) == 26

    examples = []
    bins = Counter()
    for p in sorted(prev.partitions(14), reverse=True):
        t = large.threshold14(p)
        for a in ((15,647,10**180) if t == inf else (15,t,t+1,10**180)):
            assert small.queries((a,)+p) == (3 if a <= t else 4)
        examples.append((p, None if t == inf else t))
        bins[t] += 1
    assert len(examples) == totals[14] == 135
    assert bins[inf] == 65 and sum(bins.values()) - bins[inf] == 70
    assert len(bins) == 13 and min(bins) == 143 and max(t for t in bins if t != inf) == 646

    extra = []
    big = 10**180
    for s in [1,2,5,6,7,13,14,15,24,25,26,90]:
        for a in [15,27,28,147,647,big]:
            for tail in {(1,)*s, (s,), (min(4,s),)+(1,)*max(0,s-4)}:
                p = tuple(sorted((a,)+tail, reverse=True))
                q = small.queries(p)
                assert (q is not None) == (sum(p) <= 33 or sum(p[1:]) <= 25)
                extra.append((" , ".join(map(str,tail+(a,))), q, str(sum(p)), str(p[0])))
    extra += [
        (str(big),0,str(big),str(big)),
        ("4x"+str(big),None,str(4*big),"4"),
        ("２　＋ ４＊２ 、５",3,"15","5"),
        (" 1 2X2  5,4 ",3,"14","5"),
        ("７、 ４ + 4， １ × ８",3,"23","7"),
        ("0"*30+"14 +  9 +6",3,"29","14"),
    ]
    print("PASS: 53,962 reference partitions, 26 prefix tests and 135 partitions of 14.",
          flush=True)
    return dict(catalog=catalog, front=small.FRONT, examples=examples, extra=extra)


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
  appendChild(e){this.children.push(e);return e;}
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
const check=(value,msg)=>{if(!value)throw Error(msg);};
const txt=id=>$(id).textContent;
const pressed=id=>$(id).attrs["aria-pressed"]==="true";
const pick=id=>$(id).click();
const fill=(id,val,event="input")=>{$(id).value=String(val);$(id).events[event]();};
const select=(id,val)=>fill(id,val,"change");
function verifyResult(q,N,A){
  const key=$("part").value;
  const v=id=>txt(id).split(",").join("");
  check($("error").hidden&&$("part").attrs["aria-invalid"]==="false","invalid "+key);
  check(txt("answer")===(q===null?"至少 4 次":q+" 次"),"answer "+key+" got "+txt("answer"));
  check($("score").attrs["data-mode"]===(q===null?"lower":"exact"),"mode "+key);
  check(txt("kind")===(q===null?"已证下界":"精确最优次数"),"claim "+key);
  check(!$("s3").hidden&&txt("s3")===(q!==null&&q<=3?"三次足够":"三次不够"),"flag "+key);
  check(v("total")===String(N)&&v("longest")===String(A)&&v("rest")===String(BigInt(N)-BigInt(A)),"totals "+key);
  check(txt("why").length>5&&txt("order").length>1,"rationale "+key);
}
function testHero(q,A,cut){
  check(txt("heroQ")===String(q)&&$("largest").value===String(A),"hero "+A);
  check($("hero").attrs["data-mode"]===(q===3?"three":"four"),"hero color");
  check(txt("limit")===(cut===null?"无上限":String(cut)),"threshold "+cut);
  check($("last").disabled===(cut===null)&&$("over").hidden===(cut===null),"threshold buttons");
  check($("slider").value===String(BigInt(A)>647n?647:A),"range");
  check($("minus").disabled===(BigInt(A)===15n)&&!$("plus").disabled,"step buttons");
  check($("largeError").hidden&&$("largest").attrs["aria-invalid"]==="false","length validation");
  verifyResult(q,BigInt(A)+14n,A);
}
check(pressed("ex1"),"initial example");
testHero(4,147,146);
for(const [id,q,A,cut] of [["ex1",4,147,146],["ex2",3,147,149],["ex3",4,153,152],["ex4",3,153,157]]){
  pick(id);
  check(pressed(id),"selected "+id);
  testHero(q,A,cut);
}
const buckets=new Map();
const huge=10n**180n;
check($("tail").children.length===135,"tail count");
for(const [i,[row,cut]] of input.examples.entries()){
  if(!buckets.has(cut))buckets.set(cut,[]);
  buckets.get(cut).push(i);
  select("tail",i);
  const option=$("tail").children[i];
  check(option.value===String(i)&&option.textContent.startsWith(row.join(" + ")+"　"),"selector row "+i);
  check($("tiles").children.map(e=>e.textContent).join()===row.join(),"tiles "+i);
  fill("slider",15);testHero(3,15,cut);
  if(cut!==null){
    pick("last");testHero(3,cut,cut);
    pick("plus");testHero(4,cut+1,cut);
    pick("minus");testHero(3,cut,cut);
    pick("over");testHero(4,cut+1,cut);
  }
  fill("largest",huge);testHero(cut===null?3:4,huge,cut);
  pick("plus");testHero(cut===null?3:4,huge+1n,cut);
}
const cuts=[...buckets.keys()].sort((x,y)=>(x??Infinity)-(y??Infinity));
check($("thresholds").children.length===cuts.length,"histogram size");
for(const [j,t] of cuts.entries()){
  const button=$("thresholds").children[j], [label,bar,qty]=button.children;
  const count=buckets.get(t).length;
  check(label.textContent===(t===null?"∞":String(t))&&qty.textContent===count+" 种","histogram label "+t);
  check(Math.abs(parseFloat(bar.children[0].style.height)/100-count/65)<1e-12,"histogram bar");
  button.click();
  check(button.attrs["aria-pressed"]==="true"&&$("tail").value===String(buckets.get(t)[0]),"histogram select");
  testHero(3,t??647,t);
}
for(const raw of ["","0","14","15.0","15,000","NaN","-25","1e5","<script>"]){
  fill("largest",raw);
  check(!$("largeError").hidden&&txt("heroQ")==="—"&&txt("answer")==="—","bad largest "+raw);
  check($("minus").disabled&&$("plus").disabled,"invalid steps");
}
fill("slider",647);
testHero(3,647,null);
fill("largest","１５");
check(txt("heroQ")==="3"&&$("minus").disabled,"full-width largest");
for(const [id,q,N,A] of [["p23",3,23,7],["p29",3,29,14],["p33",4,33,1],["p25",4,125,100],["p26",null,126,100]]){
  pick(id);verifyResult(q,N,A);
}
check($("chooseN").children.length===7,"prefix tabs");
for(const [key,rows] of Object.entries(input.front)){
  const n=Number(key);
  const tab=$("chooseN").children[n-23];tab.click();
  check(tab.attrs["aria-pressed"]==="true"&&$("leadRows").children.length===rows.length,"tab "+n);
  for(const [i,row] of rows.entries()){
    const button=$("leadRows").children[i];
    const sums=row.map((_,j)=>row.slice(0,j+1).reduce((a,b)=>a+b));
    check(button.children[0].textContent==="门槛 "+sums.join(" · "),"row "+row);
    button.click();verifyResult(3,n,row[0]);
    check($("leadRows").children[i].attrs["data-hit"]==="yes"&&txt("leadHint").includes("达到 1 行"),"row sample");
    check(txt("leadHint").includes(sums.join("、")),"visible prefix sums");
  }
}
let checked=0;
for(const [raw,q,n,a] of input.catalog){
  fill("part",raw);verifyResult(q,n,a);checked++;
  if(n>=23&&n<=29&&a<=14){
    const hit=$("leadRows").children.some(b=>b.attrs["data-hit"]==="yes");
    check(hit===(q<=3),"prefix decision "+raw);
    check($("chooseN").children[n-23].attrs["aria-pressed"]==="true","auto select "+n);
  }
}
for(const [raw,q,n,a] of input.extra){fill("part",raw);verifyResult(q,n,a);}
for(const raw of ["", " ", "0","1+0","1×0","1,2,","1,,2","+1","1++2","3.1","-2","一","2××3","4*","1e5","0xff","3/4","<script>","∞"]){
  fill("part",raw);
  check(!$("error").hidden&&$("part").attrs["aria-invalid"]==="true","validation "+raw);
  for(const id of ["answer","total","longest","rest"])check(txt(id)==="—","stale "+id);
  check($("score").attrs["data-mode"]==="error"&&!txt("order")&&$("s3").hidden,"clear error");
}
pick("ex1");testHero(4,147,146);
checked;
"""


def interactions(page, data, require_node):
    node = shutil.which("node")
    if not node:
        if require_node:
            raise SystemExit("Node.js is required by --require-node.")
        print("SKIP: Node.js unavailable. Only Python and markup checks ran.")
        return
    payload = dict(ids=page.ids, **data)
    program = DOM + "\n" + page.scripts["main"] + "\n" + TESTS
    runner = ("const input=" + json.dumps(payload,allow_nan=False) + ";\n"
              "const result=require('node:vm').runInNewContext(" + json.dumps(program)
              + ",{input},{timeout:45000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "console.log(result);")
    proc = subprocess.run([node, "-"], input=runner, encoding="utf-8", text=True,
                          capture_output=True, timeout=65)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2500:])
    assert proc.stdout.strip() == str(len(data["catalog"]))
    print(f"PASS: Node.js DOM tests of all {len(data['catalog']):,} decisions, 135 tails,"
          f" 13 histogram columns, prefix rows, {len(data['extra'])} more inputs and validation.")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true",
                        help="Fail if the JavaScript tests cannot run.")
    args = parser.parse_args()
    page = read_page()
    interactions(page, reference(), args.require_node)


if __name__ == "__main__":
    main()
