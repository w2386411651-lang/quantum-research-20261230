"""Check redistribute.html against sibling manuscripts and exercise the inline JS.

Python 3.10+ standard library. Optional Node.js 18+ runs a local DOM stub.
No browser, network access or writes. This checks the presentation, not the
analytical theorems. The two schedule replay modules use integer intervals.
"""
import csv
from decimal import Decimal
import sys
sys.dont_write_bytecode = True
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
    source = (ROOT / "redistribute.html").read_text("utf-8")
    page = Page()
    page.feed(source)
    page.close()
    assert not page.stack and set(page.refs) <= page.ids.keys()
    assert "default-src 'none'" in page.csp and "base-uri 'none'" in page.csp
    assert not re.search(r"url\s*\(|@import", page.styles, re.I)
    assert set(page.scripts) == {"main", "application/json"}
    for key in ("J","q"):
        assert page.ids[key]["type"] == "text" and "maxlength" not in page.ids[key]
    code = page.scripts["main"]
    assert "BigInt" in code and not re.search(r"\b(Number|parseInt|parseFloat|fetch|eval)\(", code)
    for name in re.findall(r'(?:\$|show)\("(\w+)"', code):
        assert name in page.ids, name
 for word in ("本地理论研究稿", "理想查询模型", "
                 "最优方案不唯一", "初始下界", "可行上界", "零错误", "任意大轮数",
                 "五组都已求得全局最小总数", "capacity-redistribute-bound.md",
                 "capacity-redistribute-sharp.md"):
        assert word in source
    return page, json.loads(page.scripts["application/json"])


def table(slug, width):
    rows = []
    source = (ROOT / ("capacity-redistribute-" + slug + ".md")).read_text("utf-8")
    for line in source.splitlines():
        if line.startswith("|") and line.endswith("|"):
            cells = [x.strip().strip("*") for x in line[1:-1].split("|")]
            if len(cells) == width and cells[0].isdigit():
                rows.append(cells)
    size = {("uniform",4):3, ("bound",4):3, ("sharp",7):3, ("sharp",5):2}
    assert len(rows) == size.get((slug,width),5), (slug,rows)
    return rows


def read_csv(kind):
    rows={}
    with (ROOT / ("redistribute-"+kind+".csv")).open(encoding="utf8",newline="") as f:
        for r in csv.DictReader(f):
            key=tuple(int(r[k]) for k in ("K","n","m"))
            w,p=rows.setdefault(key,([],[]))
            assert int(r["i"])==len(w)+1
            if w:
                if kind=="replay":
                    p.append(int(r["parameter_1e5"]))
                else:
                    p.append([int(r[k]) for k in ("y","p","r","b")])
            w.append(int(r["width"]))
    assert len(rows)==5
    return rows


def verify_data(data):
    from verify_redistribute_replay import replay as single
    from verify_redistribute_mixed import replay as mixed
    rows=data["cases"]
    assert len(rows)==5
    a,b=read_csv("replay"),read_csv("mixed")
    sharp=table("sharp",7)
    limits={K:W for K,J,W,*_ in table("bound",4) if K=="99"}
    limits.update({K:W for K,J,W,*_ in table("sharp",5)})
    assert data["limits"]==limits
    for i,(r,bound,ex,weights,pk) in enumerate(zip(
            rows,table("bound",8),table("replay",7),table("replay",4),table("peak",8))):
        K,n,m,J,eq,angle,low,upper=map(int,bound)
        assert [r[k] for k in ("K","n","m","jensen","low")]==[K,n,m,angle,low]
        assert list(map(int,ex))==[K,n,J,m,m*J,upper,m*J-upper]
        w,p=a[K,n,m]
        y,z=b[K,n,m]
        assert w==r["w"] and y==r["alt"] and len(w)==len(y)==J
        assert max(w)>m and max(y)>m and y!=w
        assert angle<low<=sum(y)<=sum(w)==upper<eq
        assert sum(y)==[26207,26703,152064,791191,1121013][i]
        assert int(Decimal(limits[str(K)])*n)+1==sum(y)
        assert (sum(y)==low)==(i<2)
        assert (sum(y)==sum(w))==(i<2)
        if i>=2:
            assert list(map(int,sharp[i-2]))==[K,n,J,m,low,sum(y),eq-sum(y)]
        assert [k for k,x in enumerate(z,2) if any(x[1:])]==r["mix"]
        assert all(y[k-1]%2==0 for k in r["mix"])
        assert [x.decimal() for x in single(K,n,w,p)]==r["weights"]==weights[1:]
        assert int(weights[0])==n
        assert [x.decimal() for x in mixed(K,n,y,z)]==r["weightsB"]
        assert list(map(int,pk[:4]))==[K,n,m,J]
        assert r["save"]==list(map(int,pk[4:7]))
        assert m+next(k for k,save in enumerate(r["save"]) if save)==int(pk[7])
    assert data["samples"]==table("uniform",4)
    for j,k,eq,var in data["samples"]:
        assert int(j)>=10000 and int(k)>2 and int(eq)==220*int(j)==int(var)+27
    print("PASS: five exact minima (bound + sharp), ten certified schedules and weights, 15 peak cases, three long examples.")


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

const document={
  getElementById(id){if(!elements[id])throw new Error("Missing "+id);return elements[id];},
  createElement(){return new Element();}
};
"""

TESTS = r"""
function check(value,why){if(!value)throw new Error(why);}
const get=id=>$(id).textContent;
let count=0;
check(get("answer")==="26207"&&get("savingRange").includes("50"),"initial result");
for(let i=0;i<5;i++){
  $("cases").children[i].click();
  const row=cases[i], J=row.w.length, n=row.n, eq=row.m*J;
  const sum=w=>w.reduce((a,b)=>a+b,0);
  const low=row.low,high=sum(row.alt);
  check(get("answer")===String(high)&&get("resultName")==="变宽全局最小总数","exact answer");
  check(get("savingRange")==="最多节省 "+(eq-high)+" 槽","exact savings");
  check($("cases").children[i].children[2].textContent===get("savingRange"),"selector savings");
  check(get("equal")===String(eq),"equal width total");
  check(i<2?get("proof").includes("不唯一"):get("proof").includes("再省 "+(sum(row.w)-high)),"proof status");
  const doc="capacity-redistribute-"+(i<2?"bound":"sharp")+".md";
  check(get("certificate").includes(doc)&&get("certificate").includes("至少要 "+high+" 槽"),"proof source");
  check(get("bounds").includes(String(low))&&get("bounds").includes(String(high)),"bounds");
  for(let h=0;h<3;h++){
    const cap=row.m+h, cost=eq-row.save[h];
    const cells=$("peakRows").children[h].children.map(x=>x.textContent);
    check(cells.join("/")===[cap,cap,cost-(J-1)*cap,cost,row.save[h]].join("/"),"peak limit");
  }
  for(const alt of [false,true]){
    $(alt?"mixed":"single").click();
    const w=alt?row.alt:row.w;
    check(get("maximum")===String(Math.max(...w)),"maximum");
    check(get("schedule").includes(String(sum(w))),"total");
    check(get("schedule").includes(sum(w)===high?"全局最优":"比最优多 "+(sum(w)-high)+" 槽"),"selected status");
    check(get("compare").includes("净省 "+(eq-sum(w))),"savings");
    for(const delta of [true,false]){
      $(delta?"change":"absolute").click();
      check($("bars").children.length===J,"chart size");
      for(let j=0;j<J;j++){
        const bar=$("bars").children[j];bar.click();
        const diff=w[j]-row.m;
        const displayed=diff>0?"+"+diff:diff<0?"−"+(-diff):"0";
        check(bar.children[1].textContent===(delta?displayed:String(w[j])),"bar labels");
        check(bar.attrs["aria-pressed"]==="true"&&get("slots")===w[j]+" 槽 · "+displayed,"slots");
        check($("prev").disabled===(j===0)&&$("next").disabled===(j===J-1),"controls");
        if(j===0){
          const rem=w[0]-n,half=Math.floor(rem/2);
          const pairs=[n+"  ·  闲置 "+rem+" 槽",n+" + "+rem,n+" + "+half+" + "+(rem-half)];
          for(let k=0;k<3;k++){
            const cols=$("weights").children[k].children;
            check(cols[0].textContent===pairs[k],"first split");
            check(cols[1].textContent.endsWith((alt?row.weightsB:row.weights)[k]),"weight");
          }
        }else if(j===J-1){
          check(get("split")===w[j]+" 个地址","last round");
        }else{
          const two=alt&&row.mix.includes(j+1);
          const extra=two?"  与  "+w[j]/2+" + "+w[j]/2:"";
          check(get("split")===n+" + "+(w[j]-n)+extra,"intermediate round");
        }
        count++;
      }
      $("start").click();check(state.round===0,"first");
      $("next").click();check(state.round===1,"next");
      $("penultimate").click();check(state.round===J-2,"penultimate");
      $("end").click();check(state.round===J-1,"last");
      $("prev").click();check(state.round===J-2,"previous");
    }
  }
}
const set=(id,s)=>{$(id).value=s;$(id).events.input();};
for(let i=0;i<3;i++){
  $("examples").children[i].click();
  const [j,k,eq,v]=samples[i];
  check(get("blocks")===k&&get("constant")===eq&&get("variable")===v&&get("saving")==="27","long examples");
}
for(const [j,q] of [[10000n,400n],[10000n,401n],[10001n,401n],[10001n,10n**90n+1n],[10n**4800n+7n,10n**4800n+1n]]){
  set("J",String(j));set("q",String(q));
  const v=(220n*j-27n)*q,high=220n*j*q,low=high-((25n*q-1n)/j)*j;
  check(!$("calculation").hidden&&$("error").hidden,"valid");
  check(get("variable")===String(v)&&get("saving")===String(low-v),"integer lower");
  check(get("constant")===(low===high?String(high):"["+low+", "+high+"]"),"equal range");
  check(low-v>2n*q,"strict savings");
}
for(const [id,s] of [["J","9999"],["J","1e8"],["q",""],["q","0"],["q","2.5"],["q","-1"],["q","1 0"]]){
  $("examples").children[0].click();set(id,s);
  check($("calculation").hidden&&!$("error").hidden,"invalid");
}
set("J","１００００");set("q"," ０２ ");
check(get("variable")==="4399946"&&$("error").hidden,"full width digits");
count;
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
    assert proc.stdout.strip() == "360", proc.stdout
    print("PASS: 360 bar selections, 10 schedules, peak comparisons, 4801-digit inputs and invalid input recovery.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    page, data = read_page()
    verify_data(data)
    interactions(page)
