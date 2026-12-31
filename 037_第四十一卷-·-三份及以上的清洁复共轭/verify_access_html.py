"""Offline data and interaction checks for access.html.

Run with Python 3.10+ from any directory. The optional --require-node flag
makes Node.js mandatory for the in-memory DOM checks. No files are written.
Checks the presentation against the stated finite thresholds. The interval
proofs of these thresholds are separate (verify_access_windows.py).
"""
import argparse
from html.parser import HTMLParser
from math import comb
import json
from pathlib import Path
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
S, A, T = 98_301_600, 147_452_400, 7787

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
    source = (ROOT / "access.html").read_text(encoding="utf-8")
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
    expected = dict(small=S, large=A, depth=T, minima=[73906, 26148],
                    maxima=[S//1331, S//3792])
    assert json.loads(page.scripts["application/json"]) == expected
    assert [page.ids["rank"][k] for k in ("min","max","value","step")] == ["1","359","121","1"]
    assert [page.ids[k]["value"] for k in ("minBlock","maxBlock")] == ["46927","48977"]
 for part in ("
                 "147,452,400", "98,301,600", "359 种等分中，39 种省一次",
                 "104fr 39fr 216fr", "104 种 · 两种方式均为 7787 次",
                 "216 种 · 两种方式均为 7788 次", "1,332 ≤ K ≤ 3,700",
                 "m ≥ 73,906 → 7787 次", "M ≤ 73,855 → 7788 次",
                 "m ≥ 26,148 → 7787 次", "M ≤ 25,923 → 7788 次",
                 "若还要定位小侧的具体地址", "均为 7788 次",
                 "8.71 × 10<sup>3579</sup>", "verify_access_windows.py", "capacity-access-transfer.md"):
        assert part in source, part
    return page


def factors(n):
    """Generate all divisors from prime powers, unlike the page's pair scan."""
    out = [1]
    p = 2
    while p <= n:
        if p*p > n:
            p = n
        base = out[:]
        power = 1
        while n % p == 0:
            n //= p
            power *= p
            out.extend(k*power for k in base)
        p += 1
    return sorted(out)


def by_length(m, M):
    # For the lower bound compare S/M to the certified integer parameters.
    off = 7788 if S >= 1331*M else 7787 if m >= 73906 else None
    on = 7788 if S >= 3792*M else 7787 if m >= 26148 else None
    return off, on


def oracle():
    keys = factors(S)[1:]
    assert len(keys) == len(set(keys)) == 359 and keys[-1] == S
    assert keys[103:105] == [1312, 1332] and keys[142:144] == [3700, 3936]
    assert keys[120] == 2050 and S // 2050 == 47952
    equal = []
    for k in keys:
        n, r = divmod(S, k)
        assert not r
        off, on = T+int(k > 1312), T+int(k > 3700)
        assert (off,on) == by_length(n,n)
        equal.append([k, n, off, on])
    assert sum(off-on for _,_,off,on in equal) == 39
    symmetric = [47952+i for i in range(-1025,1026) if i != 0]
    assert len(set(symmetric)) == 2050 and sum(symmetric) == S
    denominator = 1025*(21804-1025)+1
    assert comb(21804,1025)**2 > denominator*871*10**3577
    assert 47952-21804 >= 26148 and 47952+21804 <= 73855
    assert (min(symmetric), max(symmetric)) == (46927,48977)
    # Include both sides of each inequality and endpoints of feasibility.
    points = {1, 2, 3, 47_952, 46_927, 48_977, 80_000, 25_900, S}
    for c in [25923, 26148, 73855, 73906, S//2, S//3]:
        points.update([c-1,c,c+1])
    pairs = {(m,M) for m in points for M in points}
    pairs |= {(n,n) for _,n,_,_ in equal}
    pairs |= {(1,S-1), (2,S-2), (S//3,S//3+1), (S//2-1,S//2+1)}
    spans = []
    combos = set()
    for m,M in sorted(pairs):
        # If there are k>=2 blocks, fix one m and one M. Then
        # (k-1)*m + M <= S <= (k-1)*M + m is necessary and sufficient.
        low = max(2, 1+(S-m+M-1)//M)
        high = 1+(S-M)//m
        if m == M == S:
            low = high = 1
        if m > M or low > high:
            spans.append([m,M,None])
            continue
        assert (low-1)*m + M <= S <= (low-1)*M + m
        assert (high-1)*m + M <= S <= (high-1)*M + m
        q = by_length(m,M)
        combos.add(q)
        spans.append([m,M,[low,high,*q]])
    assert combos == {(T,T),(T+1,T),(T+1,T+1),(None,T),(T+1,None),(None,None)}
    print(f"PASS: offline structure, {len(equal)} divisors, 39 savings, four thresholds,"
          f" {len(spans)} extrema pairs, symmetric example.", flush=True)
    return equal, spans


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
elements.data.textContent=input.json;
const document={
  getElementById(id){if(!elements[id])throw Error("unknown id "+id);return elements[id];},
  createElement(){return new Element();}
};
"""


TESTS = r"""
function check(v,w){if(!v)throw Error(w);}
const txt=id=>$(id).textContent;
const fill=(id,v,event="input")=>{$(id).value=String(v);$(id).events[event]();};
const pick=id=>$(id).click();
const pressed=id=>$(id).attrs["aria-pressed"];
const pretty=n=>n.toLocaleString("en-US");
const message=delta=>delta?"允许查大块可省 1 次":"两种方式次数相同";
const {equal,spans}=input;
function checkEqual(i){
  const [k,n,no,yes]=equal[i],at=" K="+k;
  const item=$("count").children[i];
  check(item.value===String(k)&&item.textContent===pretty(k),"option"+at);
  check($("count").value===String(k)&&$("rank").value===String(i+1),"inputs"+at);
  check(txt("index")==="第 "+(i+1)+" / 359 种"&&txt("headline")==="小侧等分为 "+pretty(k)+" 块","label"+at);
  check(txt("size")===pretty(n)&&txt("total")===pretty(k+1),"size"+at);
  check($("prev").disabled===(i===0)&&$("next").disabled===(i===358),"arrows"+at);
  check(txt("closed")===String(no)&&txt("open")===String(yes),"depth"+at);
  check($("openCard").attrs["data-q"]===String(yes)&&$("closedCard").attrs["data-q"]===String(no),"cards"+at);
  check(txt("address")==="均为 7788 次"&&txt("gain")===message(no-yes),"address and gain"+at);
  check($("result").attrs["data-gain"]===(no>yes?"yes":"no"),"gain flag"+at);
  const pct=Number.parseFloat($("pin").style.left);
  check(Math.floor(pct*359/100)===i,"marker"+at);
  for(const [j,id] of ["left","middle","right"].entries()){
    check(pressed(id)===String((i<104?0:i<143?1:2)===j),"segment"+at);
  }
  for(const sel of [1312,1332,2050,3700,3936]){
    check(pressed("k"+sel)===String(k===sel),"quick button"+at);
  }
}
function invalid(){
  check($("status").attrs["data-error"]==="yes"&&txt("summary")==="请检查输入","invalid status");
  for(let i=0;i<2;i++){
    check(txt("q"+i)==="—"&&$("rule"+i).attrs["data-q"]==="","stale rule");
    check($("short"+i).attrs["data-hit"]==="false"&&$("long"+i).attrs["data-hit"]==="false","stale condition");
  }
  check($("example").hidden,"stale example");
}
function checkPair(m,M,expected){
  if(!expected){invalid();return;}
  const [lo,hi,no,yes]=expected,at=" m="+m+" M="+M;
  const label=lo===hi?"小块数为 "+pretty(lo)+"。":"可能的小块数为 "+pretty(lo)+" 至 "+pretty(hi)+"。";
  check(txt("status")===label&&$("status").attrs["data-error"]==="no","block counts"+at);
  check($("minBlock").attrs["aria-invalid"]==="false"&&$("maxBlock").attrs["aria-invalid"]==="false","valid"+at);
  check($("example").hidden!==(m===46927&&M===48977),"example"+at);
  for(const [i,q] of [no,yes].entries()){
    check(txt("q"+i)===(q===null?"未定":q+" 次"),"rule"+i+at);
    check($("rule"+i).attrs["data-q"]===String(q??""),"rule style"+i+at);
    check($("short"+i).attrs["data-hit"]===String(q===7787),"short condition"+i+at);
    check($("long"+i).attrs["data-hit"]===String(q===7788),"long condition"+i+at);
  }
  check(txt("summary")===(no===null||yes===null?"能否省一次仍未定":message(no-yes)),"summary"+at);
}
check($("count").children.length===359,"option count");
checkEqual(120);
checkPair(46927,48977,[2008,2094,7788,7787]);
for(let i=0;i<equal.length;i++){
  fill("rank",i+1);checkEqual(i);
}
pick("next");checkEqual(358);
for(let i=equal.length-1;i>=0;i--){
  fill("count",equal[i][0],"change");checkEqual(i);
}
pick("prev");checkEqual(0);pick("next");checkEqual(1);pick("prev");checkEqual(0);
for(const [id,i] of [["k1312",103],["k1332",104],["k2050",120],["k3700",142],["k3936",143],
                      ["left",103],["middle",120],["right",143]]){
  pick(id);checkEqual(i);
}
for(const [m,M,expected] of spans){
  fill("minBlock",m);fill("maxBlock",M);
  checkPair(m,M,expected);
}
for(const id of ["minBlock","maxBlock"]){
  for(const raw of ["",0,"1e2","3.0",-23,"2 3","2,000",98301601,"9".repeat(600)]){
    pick("symmetric");fill(id,raw);invalid();
    check($(id).attrs["aria-invalid"]==="true","invalid input");
  }
}
fill("minBlock"," ０４６９２７ ");fill("maxBlock","４８９７７");
checkPair(46927,48977,[2008,2094,7788,7787]);
for(const [id,m,M] of [["coarse",73906,80000],["fine",25900,25923],["unsure",1,80000],
                       ["wide",26148,73855],["symmetric",46927,48977]]){
  pick(id);
  check($("minBlock").value===String(m)&&$("maxBlock").value===String(M)&&pressed(id)==="true","preset "+id);
  checkPair(...spans.find(([x,y])=>x===m&&y===M));
}
checkEqual(143);
equal.length+spans.length;
"""


def interactions(page, oracle, require_node):
    node = shutil.which("node")
    if not node:
        if require_node:
            raise SystemExit("Node.js is required by --require-node.")
        print("SKIP: Node.js unavailable. Only data and static checks ran.")
        return
    blob = page.scripts["application/json"]
    equal, spans = oracle
    payload = dict(ids=page.ids, json=blob, equal=equal, spans=spans)
    program = DOM + "\n" + page.scripts["main"] + "\n" + TESTS
    runner = ("const input=" + json.dumps(payload) + ";\n"
              "const result=require('node:vm').runInNewContext(" + json.dumps(program)
              + ",{input},{timeout:30000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "console.log(result);")
    proc = subprocess.run([node, "-"], input=runner, encoding="utf-8", text=True,
                          capture_output=True, timeout=45)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2000:])
    assert proc.stdout.strip() == str(len(equal)+len(spans))
    print("PASS: DOM checks for every divisor, both endpoints, extrema, presets and invalid inputs.")


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true",
                        help="Fail if the JavaScript tests cannot run.")
    args = parser.parse_args()
    page = read_page()
    interactions(page, oracle(), args.require_node)


if __name__ == "__main__":
    main()
