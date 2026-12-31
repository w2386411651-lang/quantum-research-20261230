"""Cross-check saving.html against sibling manuscripts and exercise its UI.

Python 3.10+ standard library only. If Node.js 18+ is available, run the
embedded script against a local DOM stub. No browser, network or temp files.
This is a data and interaction check, not a replacement for the proofs.
"""
from decimal import Decimal as D, localcontext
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
        self.ids = {}
        self.refs = []
        self.stack = []
        self.scripts = {}
        self.css = []
        self.csp = ""

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "meta" and attrs.get("http-equiv") == "Content-Security-Policy":
            self.csp = attrs["content"]
        assert tag not in {"link", "iframe", "img", "object", "base", "form"}
        assert not ({"src", "srcset", "data", "action"} & set(attrs))
        assert not any(name.startswith("on") for name in attrs)
        if "id" in attrs:
            i = attrs["id"]
            assert i not in self.ids
            self.ids[i] = attrs
        if "href" in attrs:
            assert attrs["href"].startswith("#")
            self.refs.append(attrs["href"][1:])
        for key in ("aria-labelledby", "aria-describedby", "for"):
            self.refs.extend(attrs.get(key, "").split())
        if tag == "script":
            assert attrs.get("type", "main") not in self.scripts
            self.current = attrs.get("type", "main")
            self.scripts[self.current] = ""
        if tag not in {"meta", "input", "br"}:
            self.stack.append(tag)

    def handle_endtag(self, tag):
        assert self.stack.pop() == tag, tag

    def handle_data(self, data):
        if self.stack and self.stack[-1] == "script":
            self.scripts[self.current] += data
        if self.stack and self.stack[-1] == "style":
            self.css.append(data)


def parse_page():
    s = (ROOT / "saving.html").read_text(encoding="utf-8")
    page = Page()
    page.feed(s)
    page.close()
    assert not page.stack
    assert "default-src 'none'" in page.csp and "base-uri 'none'" in page.csp
    assert set(page.refs) <= set(page.ids)
    assert set(page.scripts) == {"main", "application/json"}
    assert page.ids["factor"]["type"] == "text" and "maxlength" not in page.ids["factor"]
    assert not re.search(r"url\s*\(|@import", "".join(page.css), re.I)
    assert "BigInt" in page.scripts["main"]
    for ref in re.findall(r'\$\("(\w+)"\)', page.scripts["main"]):
        assert ref in page.ids, ref
    for word in ("相干混合", "按", "零错误", "长期频率", "理想并行查询", "自然密度",
                 "每个分支", "0 &lt; p ≤ 1", "不参与这项统计", "不能预测"):
        assert word in s, word
    return page, json.loads(page.scripts["application/json"])


def table(path):
    s = (ROOT / path).read_text(encoding="utf-8")
    for row in s.splitlines():
        if row.startswith("|") and row.endswith("|"):
            yield [v.strip() for v in row[1:-1].split("|")]


def check_data(data):
    found = []
    for cells in table("capacity-saving-example.md"):
        if len(cells) != 7 or not cells[0].isdigit():
            continue
        assert all(x.isdigit() for x in cells[:5])
        x = re.fullmatch(r"\\\((\d\.\d{10})\\cdot10\^\{(-\d+)\}\\\)",cells[5])
        y = re.fullmatch(r"\\\(10\^\{(-\d+)\}\\\)",cells[6])
        assert x and y
        found.append([*map(int,cells[:5]), x[1],int(x[2]),int(y[1])])
    assert len(found) == 5 and data["rows"] == found
    assert found[0][:5] == [99,3434,3751,7,8]
    for K,n,m,J,R,b,e,w in found:
        assert R==J+1 and K>1
        assert 109230*n < 100000*m < 109242*n and m*65 != n*71
        assert w==e-10 and D(0)<D(b)*D(10)**e+D(10)**w<1
        for q in (1,2,3,11,10**90+1):
            assert q*n+q*(m-n)==q*m
            assert q*((m+1)//2)+q*(m//2)==q*m
            assert q*((m+1)//2)-q*(m//2)==q*(m%2)
    limits = dict()
    for cells in table("capacity-saving-limit.md"):
        if len(cells)==3 and cells[0] in ("连续减集中","原网格减集中","连续减原网格"):
            limits[cells[0]] = cells[1:]
    keys = [("C 比 A 少一轮","连续减集中","偶数倍相对集中"),
            ("B 比 A 少一轮","原网格减集中","一倍相对集中"),
            ("C 比 B 少一轮","连续减原网格","偶数倍相对一倍")]
    assert data["rates"] == [[name,limits[key][1]] for name,key,_ in keys]
    if (ROOT / "capacity-saving-count.md").exists():
        counts = dict(row for row in table("capacity-saving-count.md") if len(row)==2)
        assert [counts[k] for _,_,k in keys]==[s for name,s in data["rates"]]
    with localcontext() as ctx:
        ctx.prec=88
        width=D("1e-40")
        scale=2*(D(71)/65).sqrt()
        for gain,density in limits.values():
            assert re.fullmatch(r"0\.\d{40}",density)
            lo,rate=D(gain),D(density)
            assert 0<rate<(lo+width)/scale and lo/scale < rate+width
        a,b,c=[D(s) for name,s in data["rates"]]
        assert a>b>c>0 and b+c<a+width and a<b+c+2*width
    print("PASS: 5 finite rows, failure intervals, 3 density bounds and offline markup.")


DOM = r"""
class Element {
  constructor(attrs={}){
    this.attrs=attrs;
    this.textContent="";
    this.hidden="hidden" in attrs;
    this.value=attrs.value||"";
    this.children=[];
    this.events={};
    this.disabled=false;
    this.style={};
  }
  setAttribute(k,v){this.attrs[k]=String(v);}
  appendChild(el){this.children.push(el);return el;}
  replaceChildren(){this.children=[];}
  addEventListener(k,fn){this.events[k]=fn;}
  click(){if(!this.disabled) this.events.click();}
  focus(){}
}
const elements={};
for(const [id,attrs] of Object.entries(inputs.ids)) elements[id]=new Element(attrs);
elements.data.textContent=inputs.data;
elements.cases.appendChild(new Element()); // Static column headings.
const document={
  getElementById(id){
    if(!elements[id]) throw new Error("Unknown element "+id);
    return elements[id];
  },
  createElement(){return new Element();}
};
"""

CHECKS = r"""
function check(ok,msg){if(!ok) throw new Error(msg);}
function shown(id){return $(id).textContent;}
function setInput(s){$("factor").value=s;$("factor").events.input();}
function selected(el){return el.attrs["aria-pressed"]==="true";}
check(shown("from")==="8" && shown("to")==="7","initial rounds");
check(shown("ePair")==="3434 + 317" && shown("fPair")==="1876 + 1875","initial allocation");
$("plus").click();
check(shown("fPair")==="3752 + 3750","original integer split retained at 2x");
$("minus").click();
check($("factor").value==="1" && $("minus").disabled,"lower limit");
let total=0;
for(let k=0;k<5;k++){
  $("cases").children[k+1].click();
  const [K,n,m,J,E,low,ex]=rows[k];
  check(state.index===k && state.round===J && selected(selectors[k]),"selection");
  check(shown("from")===String(E) && shown("to")===String(J),"minimum rounds");
  const above=String(BigInt(low.replace(".",""))+1n);
  check(shown("low")===low+" × 10"+power(ex),"lower");
  check(shown("high")===above.slice(0,1)+"."+above.slice(1)+" × 10"+power(ex),"upper");
  for(const q of [1n,2n,3n,19n,9007199254740993n,10n**4800n+1n]){
    setInput(String(q));
    check(!$("result").hidden && $("error").hidden,"valid scale");
    check(shown("blocks")===String(K),"K invariant");
    check(shown("length")===String(BigInt(n)*q) && shown("budget")===String(BigInt(m)*q),"resources");
    const a=BigInt(n)*q,b=BigInt(m)*q;
    check(shown("ePair")===a+" + "+(b-a),"concentrated split");
    const delta=BigInt(m%2)*q;
    check(shown("fPair")===(b+delta)/2n+" + "+(b-delta)/2n,"scaled split");
    check($("events").children[0].children[2].textContent==="≈ 1.38118 × 10⁻¹⁰","independent density");
    check(shown("from")===String(E) && shown("to")===String(J),"invariant rounds");
    check($("track").children.length===J,"round count");
    for(let i=0;i<J;i++){
      $("track").children[i].click();
      check(shown("round")===(i+1)+" / "+J && selected($("track").children[i]),"round marker");
      check($("extra").hidden===(i!==J-1),"only mix at final step");
      check($("prev").disabled===(i===0) && $("next").disabled===(i===J-1),"round limits");
      total++;
    }
    $("prev").click();check($("extra").hidden,"previous");
    $("next").click();check(!$("extra").hidden,"next");
    $("track").children[0].click();check(shown("stage").includes("闲置"),"idle");
    $("last").click();check(shown("stage").includes("相干混合"),"jump to last");
  }
}
setInput(" ００３ ");check(shown("budget")===String(rows[4][2]*3),"full width digits");
$("cases").children[1].click();check(shown("length")==="10302","selection preserves scale");
for(const s of ["","  ","0","00","-2","4.0","1e6","0x10","∞","1 2","<img>"]){
  setInput(s);
  check($("result").hidden && $("proof").hidden && !$("error").hidden,"reject "+s);
}
$("reset").click();
check(!$("result").hidden && $("error").hidden && shown("length")==="3434","reset");
$("unitScale").click();check(selected($("unitScale")),"scale toggle");
const labels=()=>Array.from($("events").children,el=>el.children[2].textContent).join("|");
check(labels()==="≈ 138.118|≈ 136.191|≈ 1.927","scaled labels");
$("unitRaw").click();
check(labels()==="≈ 1.38118 × 10⁻¹⁰|≈ 1.36191 × 10⁻¹⁰|≈ 1.92710 × 10⁻¹²","raw labels");
for(let i=0;i<3;i++)
  check($("precise").children[i].children[1].textContent===rates[i][1],"exact density");
total;
"""


def interactions(page):
    node = shutil.which("node")
    if not node:
        print("SKIP: Node.js not installed. Interactive checks were not run.")
        return
    code = page.scripts["main"]
    payload = dict(ids=page.ids, data=page.scripts["application/json"])
    runner = (
        'const inputs='+json.dumps(payload,ensure_ascii=True)+';\n'
        'const vm = require("node:vm");\n'
        'const out = vm.runInNewContext('+json.dumps(DOM+"\n"+code+"\n"+CHECKS)+
        ', {inputs}, {timeout:10000,contextCodeGeneration:{strings:false,wasm:false}});\n'
        'console.log(out);\n'
    )
    r = subprocess.run([node,"-"], input=runner, capture_output=True,
                       text=True, encoding="utf-8",cwd=ROOT, timeout=20)
    if r.returncode:
        raise RuntimeError(r.stderr[-1800:])
    assert r.stdout.strip()==str(6*(7+7+22+27+27))
    print("PASS: 540 round selections, exact big integers, errors, reset and both density units.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    page,data=parse_page()
    check_data(data)
    interactions(page)
