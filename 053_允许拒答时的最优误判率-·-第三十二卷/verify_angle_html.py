"""Audit the self-contained 38-address demo. Python 3.11+ and Node.js.

Run python -B verify_angle_html.py --require-node. Keep angle.html and
verify_angle_counterexample.py beside this file. The first-size checks
and full N=38 enumeration have their own scripts, verify_angle_first.py
and verify_angle_38.py respectively.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from html.parser import HTMLParser
from itertools import accumulate, combinations_with_replacement
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.stack = []
        self.attrs = {}
        self.refs = set()
        self.code = self.css = self.policy = ""
        self.script_count = 0

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        assert tag not in {"iframe","img","link","form","object","embed","base","use"}
        assert not {"src","srcset","poster","data","action","xlink:href"} & a.keys()
        assert not any(k.startswith("on") for k in a)
        if "id" in a:
            assert a["id"] not in self.attrs
            self.attrs[a["id"]] = a
        if "href" in a:
            assert a["href"].startswith("#")
            self.refs.add(a["href"][1:])
        for k in ("for","aria-labelledby","aria-describedby"):
            self.refs.update(a.get(k,"").split())
        if tag=="meta" and a.get("http-equiv")=="Content-Security-Policy":
            self.policy = a["content"]
        if tag=="script":
            self.script_count += 1
        if tag not in ("input","meta","br"):
            self.stack.append(tag)

    def handle_endtag(self, tag):
        assert self.stack.pop()==tag

    def handle_data(self, data):
        if self.stack and self.stack[-1]=="script":
            self.code += data
        if self.stack and self.stack[-1]=="style":
            self.css += data


def load_page():
    source = (ROOT/"angle.html").read_text(encoding="utf-8")
    page = Page()
    page.feed(source)
    page.close()
    assert page.script_count==1 and not page.stack and page.refs<=page.attrs.keys()
    assert all(s in page.policy for s in ("default-src 'none'","base-uri 'none'","form-action 'none'"))
    assert not re.search(r"@import|url\s*\(|https?://|fetch\(|XMLHttpRequest|WebSocket|innerHTML|eval\(",source,re.I)
    assert "@media" in page.css and "prefers-reduced-motion" in page.css
    assert all(page.attrs["prefix"][k]==v for k,v in {"min":"1","max":"8","value":"3","step":"1"}.items())
    for s in ("第三十一卷","恰有一个标记","最坏情况下","单槽标准位查询","零错误",
              "22 种","10 种","12 种","66 个配置","38 是主序","66,807","26,015","196,454","104 对",
              "verify_angle_counterexample.py","verify_angle_first.py","verify_angle_38.py",
 "verify_angle_html.py --require-node","
        assert s in source, s
    print("PASS: offline policy, local references, scope and markup.")
    return page


def catalog():
    sys.dont_write_bytecode = True
    sys.path.insert(0,str(ROOT))
    import verify_angle_counterexample as proof
    assert Path(proof.__file__).resolve().parent==ROOT
    assert len(proof.YES)==3 and len(proof.NO)==2
    for p,z in proof.YES.items():
        proof.certify_yes(p,z)
    bad = {p:proof.certify_no(p,z) for p,z in proof.NO.items()}
    assert set(bad.values())=={F(-12223,30),F(-7901,30)}
    # Three queries cannot suffice; five even locate the marked address.
    assert (2-F(8,38))**2>3 and 38<7**2
    tails = [tuple(reversed(p)) for k in range(1,9)
             for p in combinations_with_replacement(range(1,9),k) if sum(p)==8]
    assert len(tails)==22 and set(tails)==set(proof.partitions(8))
    out = {}
    freqs = Counter()
    prefixes = 0
    for p in tails:
        records = []
        for i in range(3):
            row = tuple(sorted((6+i,6-i,6,6,6)+p,reverse=True))
            assert sum(row)==38 and row[0]<=8
            yes = [v for v in proof.YES if proof.merge_into(row,v)]
            no = {",".join(map(str,v)):str(bad[v]).replace("-","−")
                  for v in bad if proof.merge_into(v,row)}
            assert bool(yes)!=bool(no)
            q = 4 if yes else 5
            pref = list(accumulate(row))
            if records:
                old = records[-1]["pref"]
                assert pref!=old and all(x>=y for x,y in zip(pref,old))
            records.append(dict(row=row,pref=pref,q=q,yes=yes,no=no))
            prefixes += len(pref)
        pattern = tuple(z["q"] for z in records)
        assert pattern==((4,5,4) if p[0]<=3 else (4,4,4))
        freqs[pattern]+=1
        out[",".join(map(str,p))] = records
    assert freqs=={(4,5,4):10,(4,4,4):12}
    print("PASS: five exact certificates, 22 partitions, 66 configurations,",prefixes,"prefix sums.")
    return out

MOCK = r"""
const chk=(test,msg)=>{if(!test)throw Error(msg);};
class Element{
 constructor(a={}){
  this.attrs={...a};this.style={};this.children=[];this.ev={};
  this.textContent="";this.value=a.value||"";this.max=a.max||"";this.disabled=false;
 }
 replaceChildren(...v){this.children=v;}
 appendChild(x){this.children.push(x);return x;}
 setAttribute(k,v){this.attrs[k]=String(v);}
 addEventListener(k,fn){chk(!this.ev[k],"duplicate event "+k);this.ev[k]=fn;}
 click(){if(!this.disabled)this.ev.click();}
}
const ids=new Map(Object.entries(input.attrs).map(([k,a])=>[k,new Element(a)]));
const document={
 getElementById(id){chk(ids.has(id),"missing "+id);return ids.get(id);},
 createElement(tag){return new Element();}
};
"""

TESTS = r"""
const txt=id=>$(id).textContent, hit=id=>$(id).click();
const fire=(id,val,evt)=>{$(id).value=String(val);$(id).ev[evt]();};
const choose=a=>fire("tail",a,"change");
const data=(el,k)=>el.attrs["data-"+k];
const pressed=id=>$(id).attrs["aria-pressed"]==="true";
const sorted=a=>a.slice().sort((x,y)=>y-x).join();
const equal=(a,b)=>a.join()===b.join();
let tests=0,preCount=0;
function verify(key,index){
 const phases=input.cases[key],row=phases[index],tailNumbers=key.split(",").map(Number);
 const qs=phases.map(r=>r.q);
 chk($("tail").value===key,"selector");
 chk(+txt("lenA")===6+index&&+txt("lenB")===6-index,"A and B");
 chk(txt("stage")===(6+index)+" + "+(6-index),"stage");
 chk(txt("distance")==="已移 "+index+" 个","moved");
 chk(+txt("best")===row.q&&txt("sequence")===qs.join(" → "),"query count");
 chk($("trend").attrs.points==="0,56 100,"+(qs[1]===4?56:0)+" 200,56","polyline");
 chk(txt("pattern").includes("无单点块")===!tailNumbers.includes(1),"singleton caption");
 chk($("back").disabled===(index===0)&&$("go").disabled===(index===2),"end stops");
 chk(equal($("tailBlocks").children.map(b=>+b.style.flex),tailNumbers),"tail widths");
 const dots=$("lanes").children.filter(e=>e.className==="tile");
 chk(dots.length===12&&new Set(dots.map(x=>x.textContent)).size===12,"12 distinct addresses");
 const used=new Set();
 for(const dot of dots){
  const n=+dot.textContent,upper=n<=6+index,x=upper?n-1:12-n;
  chk(n>=1&&n<=12&&data(dot,"row")===(upper?"A":"B")&&+data(dot,"slot")===x,"tile move");
  chk(dot.style.left==="calc("+x*12.5+"% + var(--g))"&&dot.style.top===(upper?"0px":"calc(50% + 5px)"),"position");
  chk((data(dot,"kind")==="m")===(n===7||n===8),"two mobile addresses");
  used.add(dot.style.left+dot.style.top);
 }
 chk(used.size===12,"tile collision");
 for(const [s,r] of phases.entries()){
  chk(+txt("v"+s)===r.q && +data($("v"+s),"value")===r.q,"plotted value");
  chk(pressed("point"+s)===(s===index),"selected step");
  chk(data($("row"+s),"selected")===(s===index?"yes":"no"),"highlight");
 }
 const w=proof(tailNumbers,index);
 chk(w.yes===(row.q===4),"certificate direction");
 chk(sorted(w.bins.flat())===sorted(w.source),"witness lost a block");
 chk(equal(w.bins.map(b=>b.reduce((a,n)=>a+n,0)),w.target),"witness totals");
 const base=[6+index,6-index,6,6,6];
 if(w.yes){
  chk(equal(w.target,tailNumbers)&&row.yes.some(v=>v.join()===sorted(base.concat(w.source))),"yes certificate");
  chk(txt("certificate").includes("四次可行"),"yes message");
 }else{
  const val=row.no[sorted(base.concat(w.target))];
  chk(equal(w.source,tailNumbers)&&val&&w.bound===val&&txt("reason").includes(val),"dual score");
  chk(txt("certificate").includes("四次不可能"),"no message");
 }
 chk(txt("report")===w.bins.map(a=>"("+a.join("+")+")").join("  ")+"  →  "+w.target.join(" + "),"visible assignment");
 chk(txt("sorted").endsWith(row.row.join(" + ")+" = 38"),"full partition");
 chk(+$("prefix").max===row.row.length,"prefix count");
 tests++;
}
const options=$("tail").children;
chk(options.length===22&&new Set(options.map(o=>o.value)).size===22,"22 distinct choices");
verify("3,3,2",1);
for(const o of options){
 const key=o.value;
 const ns=o.textContent.split(" + ").flatMap(tok=>{const [x,n=1]=tok.split("×").map(Number);return Array(n).fill(x);});
 chk(ns.join()===key,"menu label "+key);
 choose(key); hit("point0");hit("back");
 for(let s=0;s<3;++s){
  verify(key,s);
  if(s<2)hit("go");
 }
 hit("go");verify(key,2);
 hit("back");verify(key,1);
 hit("back");verify(key,0);
 hit("point1");
 const phases=input.cases[key];
 for(let i=1;i<=phases[0].row.length;i++){
  fire("prefix",i,"input");
  const sums=phases.map(p=>p.pref[i-1]);
  chk(+txt("count")===i,"range label");
  chk(txt("sum")===sums[0]+(sums[0]===sums[1]?" = ":" < ")+sums[1]+(sums[1]===sums[2]?" = ":" < ")+sums[2],"prefix comparisons");
  for(const [s,phase] of phases.entries()){
   const cells=$("bars"+s).children;
   chk(+txt("s"+s)===phase.pref[i-1],"prefix total");
   chk(equal(cells.map(el=>+el.textContent),phase.row),"row lengths");
   chk(cells.every((el,j)=>+el.style.flex===phase.row[j]&&data(el,"on")===(j<i?"yes":"no")),"width and prefix highlight");
   preCount++;
  }
 }
}
for(const [name,k] of [["plain","3,3,2"],["pairs","2,2,2,2"],["ones","1,1,1,1,1,1,1,1"],["flat","4,2,2"]]){
 hit(name);chk(pressed(name),"shortcut "+name);
 for(const j of [2,0,1]){hit("point"+j);verify(k,j);}
}
hit("ones");fire("prefix",13,"input");choose("8");chk(+$("prefix").value===6,"range clamp");
hit("point2");hit("reset");verify("3,3,2",1);chk(+$("prefix").value===3,"range reset");
[tests,preCount];
"""

def interactions(page,cases,require_node):
    node = shutil.which("node")
    if not node:
        if require_node:
            raise SystemExit("--require-node needs Node.js.")
        print("SKIP: Node.js not found. No page JavaScript was run.")
        return
    payload = json.dumps(dict(attrs=page.attrs,cases=cases),allow_nan=False)
    code = json.dumps(MOCK+"\n"+page.code+"\n"+TESTS)
    program = ('const input='+payload+';\nconst result = require("node:vm").runInNewContext('
               +code+',{input},{timeout:30000,contextCodeGeneration:{strings:false,wasm:false}});\n'
               'console.log(JSON.stringify(result));')
    proc = subprocess.run([node,"-"],input=program,encoding="utf-8",capture_output=True,timeout=45)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-1800:])
    tests,prefixes = json.loads(proc.stdout)
    assert tests==1+22*6+4*3+1
    assert prefixes==sum(len(z["pref"]) for rows in cases.values() for z in rows)
    print(f"PASS: Node.js DOM checks of {tests} states and {prefixes} prefix sums.")


def main():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--require-node", action="store_true", help="Fail when Node.js is unavailable.")
    args = ap.parse_args()
    page = load_page()
    interactions(page,catalog(),args.require_node)


if __name__=="__main__":
    main()
