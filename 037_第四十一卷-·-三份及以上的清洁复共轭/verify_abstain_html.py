"""Cross-check the self-contained abstain.html data and its JavaScript.

Run python -B verify_abstain_html.py --require-node from any directory.
Needs Python 3.11+ and abstain.py. Put exact.py beside abstain.py in a
standalone package, or leave it in the sibling project directory. This
checker recomputes all the enclosures, not a proof of the underlying theorem.
"""
import argparse
from fractions import Fraction as F
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
EXACT = ROOT if (ROOT / "exact.py").is_file() else ROOT.parent / "quantum_partial_work_20261229"
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT),str(EXACT)]
import abstain
import exact
assert Path(abstain.__file__).resolve() == ROOT / "abstain.py"
assert Path(exact.__file__).resolve() == EXACT / "exact.py"

CASES = [(3,40,5), (4,50,5), (2,4,1), (20,1,2), (3,40,0), (4,1,1)]
UNIT = 10**12


def enclose(lo,hi):
    a,b = int((lo*UNIT)//1),int(-((-hi*UNIT)//1))
    assert F(a,UNIT)<=lo<=hi<=F(b,UNIT)
    assert b-a<=2
    return [a,b]


def data():
    result = []
    for K,b,T in CASES:
        args = (K,b,T)
        x,y = abstain.zero_error(*args,58)
        assert 0<=x<=y<=1 and y-x<=F(1,2**58)
        points = []
        for r in range(101):
            R = F(r,100)
            lo,hi,lam,route = abstain.minimize(*args,R,52)
            assert 0<=lo<=hi<=1-R and hi-lo<=F(1,2**52)
            assert (lo>0 and R<x) or (hi==0 and R>=y)
            a,c = enclose(lo,hi)
            if points:
                assert a<=points[-1][0] and c<=points[-1][1]
            if route is None:
                sol = exact.solve(*args)
                assert sol.meets(1) and (K,b,T)==(4,1,1) and not sol.switch
                assert lo==hi==0 and lam is None
                g,n,k = sol.global_steps,sol.local_steps,None
            else:
                assert 0<=lam<=1 and route==abstain.route(*args,lam)
                g,n = route.global_steps,route.local_steps
                k = None
                if route.kappa is not None:
                    assert (1+route.kappa).sign()>=0 and (1-route.kappa).sign()>=0
                    k = enclose(*route.kappa.bounds(100))
                if T:
                    # Re-evaluate the route's certified upper bound at higher precision.
                    _,upper = abstain.bounds(*args,R,lam,224)
                    assert upper<=hi and (upper==0)==(hi==0)
                else:
                    assert lo==hi==F(K-1,K)*(1-R)
            assert g+n+int(k is not None)==T
            points.append([a,c,g,n,k,str(lam) if lam is not None else None])
        result.append(dict(args=list(args),cut=enclose(x,y),points=points))
    return result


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
    source = (ROOT / "abstain.html").read_text(encoding="utf-8")
    page = LocalPage()
    page.feed(source)
    page.close()
    assert not page.stack and page.refs <= page.ids.keys()
    assert "default-src 'none'" in page.policy and "base-uri 'none'" in page.policy
    assert "form-action 'none'" in page.policy
    assert not re.search(r"@import|url\s*\(", page.style, re.I)
    assert set(page.scripts) == {"main","application/json"}
    code = page.scripts["main"]
    assert not re.search(r"fetch|XMLHttpRequest|WebSocket|innerHTML|eval\(|https?://", code)
    for name in re.findall(r'(?:\$|show|attr|click)\("(\w+)"(?:,|\))', code):
        assert name in page.ids, name
    for text in ("恰有一个标记","无条件误答","拒答率","条件误答率","连线只辅助读图",
 "样点","
        assert text in source
    assert [page.ids["rate"][k] for k in ("min","max","step")] == ["0","100","1"]
    return page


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
  click(info={}){if(!this.disabled)this.events.click(info);}
  getBoundingClientRect(){return {left:10,width:800};}
  focus(){this.focused=true;}
  scrollIntoView(){this.scrolled=true;}
}
const elements={};
for(const [id,attrs] of Object.entries(input.ids))elements[id]=new Element(attrs);

elements.values.textContent=JSON.stringify(input.samples);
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
const near=(a,b)=>Math.abs(a-b)<2e-9;
const percentAt=(id,value)=>{
  check(txt(id).endsWith("%"),id+" unit");
  check(Math.abs(parseFloat(txt(id))-100*value)<0.0000501,id+" "+value+" got "+txt(id));
};
const reftext=v=>(v/1e12).toFixed(12);
const tight=p=>p[0]===p[1]?reftext(p[0]):"["+reftext(p[0])+", "+reftext(p[1])+"]";
function assertPoint(j,x){
  const {points,cut,args}=input.samples[j];
  const p=points[x],e=(p[0]+p[1])/2e12,r=x/100;
  check($("rate").value===String(x)&&txt("rvalue")===x+"%","rate");
  check(txt("rflag")==="拒答 "+x+"%","refusal badge");
  check($("prev").disabled===(x===0)&&$("next").disabled===(x===100),"step limits");
  check($("reading").attrs["data-zero"]===(p[1]===0?"yes":"no"),"zero flag");
  percentAt("evalue",e);percentAt("wrong",e);percentAt("right",1-r-e);percentAt("reject",r);
  check(e===0||parseFloat(txt("evalue"))>0,"positive error must stay visible");
  if(x===100)check(txt("cond")==="无作答","conditional undefined");
  else percentAt("cond",e/(1-r));
  for(const [id,f] of [["bc",1-r-e],["br",r],["be",e]]){
    check(near(parseFloat($(id).style.width),100*f),"bar "+id);
  }
  check(txt("eBound")===tight(p)&&txt("rBound")===tight(cut),"outward brackets");
  check(txt("lam")===(p[5]??"直接精确定位"),"route parameter");
  check(txt("kappa")===(p[4]?tight(p[4]):"无过渡轮"),"signed coefficient");
  const steps=[...Array(p[2]).fill("global"),...(p[4]?["bridge"]:[]),...Array(p[3]).fill("local")];
  if(!steps.length)steps.push("empty");
  check($("tracks").children.map(b=>b.attrs["data-step"]).join()===steps.join(),"strategy");
  check(txt("explanation").length>=12&&txt("delta").length>=8,"description");
  check($("switches").children.filter(b=>b.attrs["aria-pressed"]==="true").length===1,"active witness");
  const n=$("dots").children.length-1;
  check(x<=n&&n<=100&&n>0,"point window");
  check(near(parseFloat($("marker").style.left),100*x/n),"highlight x");
  check(near(parseFloat($("marker").style.top),parseFloat($("dots").children[x].style.top)),"highlight y");
  check(near(parseFloat($("limit").style.left),(cut[0]+cut[1])/(2e12)*10000/n),"cutoff");
  check($("curve").attrs.d.split("L").length===n+1,"polyline length");
  check(!$("curve").attrs.d.includes("NaN"),"polyline validity");
}
check($("scenarios").children.length===6,"six cases");
pick("toBounds");check($("bounds").open,"show enclosures from navigation");
assertPoint(0,20);
pick("all");
assertPoint(0,0);
check(txt("kappa")==="[-0.348037303057, -0.348037303056]","negative coefficient formatting");
let visited=0,totalSegments=0;
for(const [j,{args,points,cut}] of input.samples.entries()){
  fill("rate",20);
  $("scenarios").children[j].click();
  const [K,b,T]=args;
  assertPoint(j,20);
  check(txt("model").includes("K = "+K+" 块，每块 b = "+b+" 个地址，共 "+(K*b)+" 个地址。最多查询 T = "+T+" 次。"),"scenario");
  check($("scenarios").children.every((b,i)=>(b.attrs["aria-pressed"]==="true")===(i===j)),"scenario focus");
  const first=points.findIndex(p=>p[1]===0);
  pick("firstZero");assertPoint(j,first);
  pick("half");assertPoint(j,50);
  pick("prev");assertPoint(j,49);
  pick("next");assertPoint(j,50);
  pick("all");assertPoint(j,0);
  pick("prev");assertPoint(j,0);
  $("plot").click({clientX:10+8*78.7});assertPoint(j,79);
  const full=$("dots").children;
  check(full.length===101,"full plot");
  const ceil=Number($("ylabels").children[0].textContent.split("%")[0]);
  for(let x=0;x<=100;x++){
    fill("rate",x);
    assertPoint(j,x);visited++;
    const e=(points[x][0]+points[x][1])/2e12;
    check(near(parseFloat(full[x].style.top),100*(1-e*100/ceil)),"point y");
    check(near(parseFloat(full[x].style.left),x),"point x");
    check((full[x].className==="ok")===(e===0),"point color");
  }
  pick("next");assertPoint(j,100);
  const seq=points.map(p=>[p[2],p[3],!!p[4]].join());
  const starts=seq.map((_,i)=>i).filter(i=>!i||seq[i]!==seq[i-1]);
  check($("switches").children.length===starts.length,"strategy runs");
  for(const [k,x] of starts.entries()){
    const b=$("switches").children[k],end=(starts[k+1]??101)-1;
    b.click();assertPoint(j,x);
    check(b.attrs["aria-pressed"]==="true","jump to witness");
    check(b.children[0].textContent===(end===x?x+"%":x+"%–"+end+"%"),"run label");
    totalSegments++;
  }
  if(!$("zoom").hidden){
    pick("all");pick("zoom");assertPoint(j,0);
    const width=$("dots").children.length-1;
    check(width<100&&first<=width,"zoom");
    $("plot").click({clientX:810});assertPoint(j,width);
    fill("rate",100);assertPoint(j,100);
    check(!pressed("zoom")&&$("dots").children.length===101,"reset zoom");
  }
}
check(totalSegments===15,"segment count "+totalSegments);
visited;
"""


def interactions(page, data, require_node):
    node = shutil.which("node")
    if not node:
        if require_node:
            raise SystemExit("Node.js is required by --require-node.")
        print("SKIP: Node.js unavailable. Only Python and markup checks ran.")
        return
    payload = dict(ids=page.ids, samples=data)
    program = DOM + "\n" + page.scripts["main"] + "\n" + TESTS
    runner = ("const input=" + json.dumps(payload,allow_nan=False) + ";\n"
              "const result=require('node:vm').runInNewContext(" + json.dumps(program)
              + ",{input},{timeout:30000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "console.log(result);")
    proc = subprocess.run([node, "-"], input=runner, encoding="utf-8", text=True,
                          capture_output=True, timeout=45)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2500:])
    assert proc.stdout.strip()=="606"
    print("PASS: Node.js simulated controls, bounds, trial outcomes, all 606 plot points,"
          " 15 runs of query schedules, zoom and exact zero cases.")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true",
                        help="Fail if the JavaScript tests cannot run.")
    args = parser.parse_args()
    page = read_page()
    samples = json.loads(page.scripts["application/json"])
    assert samples==data()
    assert [next(i for i,p in enumerate(c["points"]) if p[1]==0)
            for c in samples]==[32,57,50,36,100,0]
    assert samples[0]["points"][0][4]==[-348037303057,-348037303056]
    print("PASS: all 606 stored samples agree with abstain.py and exact.py.", flush=True)
    interactions(page, samples, args.require_node)


if __name__ == "__main__":
    main()
