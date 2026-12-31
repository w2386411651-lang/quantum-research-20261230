"""Verify continuum.html against the volume's exact rational certificates.

Run with Python 3.10+ from any directory. Keep the sibling file
verify_continuum_example.py next to this script and the page. Add
--require-node to require the offline Node.js DOM checks. No browser,
external data or third-party Python packages are needed.
"""
import argparse
from collections import Counter
import contextlib
from html.parser import HTMLParser
import io
import json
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
    source = (ROOT / "continuum.html").read_text(encoding="utf-8")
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
    for text in ("22 个地址", "最少查询次数从 4 降到 3", "第 13 号地址", "4,507",
                 "恰有一个标记", "最坏情况下", "单槽标准位查询",
 "至少 3 次", "16 份可行证书", "27 份排除证书", "
                 "理想查询模型", "未测量硬件耗时", "verify_continuum_example.py"):
        assert text in source, text
    assert "BigInt(" in code
    print("PASS: offline markup, local references and claim scope.", flush=True)
    return page


def reference():
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(ROOT))
    import verify_continuum_example as proof
    assert Path(proof.__file__).resolve().parent == ROOT
    with contextlib.redirect_stdout(io.StringIO()) as log:
        proof.main()
    assert "PASS" in log.getvalue()
    # An independent recurrence checks the number of partitions at every N.
    counts = [1]+[0]*22
    for k in range(1,23):
        for n in range(k,23):
            counts[n] += counts[n-k]
    groups = []
    strict = 0
    for n in range(1,23):
        group = []
        seen = set()
        for p in proof.partitions(n):
            assert sum(p) == n and min(p) >= 1 and p not in seen
            assert p == tuple(sorted(p, reverse=True))
            seen.add(p)
            q = proof.queries(p)
            assert q in range(5)
            strict += 2*p[0] < n
            label = " + ".join(str(a) if m == 1 else f"{a}×{m}"
                               for a,m in Counter(p).items())
            group.append([p,label,q])
        assert len(group) == counts[n]
        groups.append(sorted(group, reverse=True))
    assert sum(map(len,groups)) == 4507 and strict == 3467
    large = 10**240 + 17
    tests = []
    for a in [17, 21, 22, 23, 26, 27, 28, 29, 10**17+1, large]:
        for n in range(0,8):
            for p in proof.partitions(n):
                shape = (a,)+p
                tests.append([" + ".join(map(str,shape)), proof.queries(shape),
                              f"{sum(shape):,}", f"{len(shape):,}", f"{n:,}"])
    tests.extend([
        ["２ ＋ ３， ３ 、 ３",2,"11","4","8"],
        ["4  * 3",2,"12","3","8"],
        ["0004X０２ + 4",2,"12","3","8"],
        ["3x2 \n2×2 1",3,"11","5","8"],
        [f"1×{large}",None,f"{large:,}",f"{large:,}",f"{large-1:,}"],
        [f"{large} × {large}",None,f"{large**2:,}",f"{large:,}",f"{large*(large-1):,}"],
        [f"{large} + 1×6",None,f"{large+6:,}","7","6"],
        [f"1, 4, {large}, 1",2,f"{large+6:,}","4","6"],
    ])
    print("PASS: exact certificates and coverage, 4507 shapes, 3467 with max < N/2.",
          flush=True)
    return dict(groups=groups,tests=tests)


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
function verifyResult(q,N,K,S){
  const key=$("part").value;
  check($("error").hidden&&$("part").attrs["aria-invalid"]==="false","invalid "+key);
  check(txt("answer")===(q===null?"至少 3 次":q+" 次"),"answer "+key);
  check($("score").attrs["data-mode"]===(q===null?"lower":"exact"),"mode "+key);
  check(txt("kind")===(q===null?"已证下界":"精确最优次数"),"claim "+key);
  check(txt("total")===String(N)&&txt("groups")===String(K)&&txt("rest")===String(S),"totals "+key);
  check(txt("why").length>5&&txt("order").length>1,"rationale "+key);
}
function checkDemo(changed,joined){
  const tail=joined?[2]:[1,1];
  for(const [id,lens,q] of [["before",[5,4,3,3,3,2,...tail],4],["after",[5,4,4,2,3,2,...tail],3]]){
    const cells=$(id+"Blocks").children;
    check(cells.length===lens.length,"demo blocks");
    let count=0;
    for(const [j,cell] of cells.entries()){
      const points=cell.children[1].children;
      check(points.length===lens[j]&&cell.children[0].textContent===String(lens[j]),"lengths");
      check(cell.style.gridColumn==="span "+lens[j],"width");
      for(const point of points){
        count++;
        check(point.attrs["data-address"]===String(count),"address id");
        check((point.attrs["data-moving"]==="true")===(count===13),"moving address");
        if(count===13)check(j===(id==="before"?3:2),"address 13 changed group");
      }
    }
    check(count===22&&txt(id+"Q")===q+" 次","demo result");
    check(pressed(id)===(changed===(id==="after")),"selected row");
    if(pressed(id))check($("part").value===lens.join(", "),"loaded row");
  }
  check(pressed("merge")===joined&&txt("demoQ")===(changed?3:4).toString(),"move");
  check(txt("demoTitle")==="22 个地址 · "+(joined?7:8)+" 块","block count");
  check(txt("demoWhy").includes(changed?"5、4、4":"5、4、3"),"demo explanation");
  verifyResult(changed?3:4,22,joined?7:8,17);
}
checkDemo(false,false);
pick("move");checkDemo(true,false);
pick("merge");checkDemo(true,true);
pick("before");checkDemo(false,true);
pick("after");checkDemo(true,true);
pick("move");checkDemo(false,true);
pick("merge");checkDemo(false,false);
pick("pAfter");checkDemo(true,false);
pick("pBefore");checkDemo(false,false);
pick("p11");verifyResult(3,11,5,8);
pick("p444");verifyResult(2,12,3,8);
pick("p27");verifyResult(2,33,7,6);
pick("p28");verifyResult(null,34,7,6);
check($("size").children.length===22,"size choices");
let complete=0,subset=0;
for(const reduced of [false,true]){
  if(reduced)pick("strict");
  check(pressed("strict")===reduced,"catalog setting");
  for(let N=1;N<=22;N++){
    select("size",N);
    const rows=input.groups[N-1].filter(([p])=>!reduced||2*p[0]<N);
    check($("shape").children.length===(rows.length||1),"catalog count "+N);
    check($("shape").disabled===!rows.length&&$("copy").disabled===!rows.length,"empty state");
    for(const [j,[p,label,q]] of rows.entries()){
      const opt=$("shape").children[j];
      check(opt.value===String(j)&&opt.textContent===label,"catalog order "+N+" "+j);
      select("shape",j);
      check(txt("catalogAnswer")==="最少 "+q+" 次","display entry");
      pick("copy");check($("part").value===label&&$("part").focused,"copy");
      verifyResult(q,N,p.length,N-p[0]);
      if(reduced)subset++;
      else{
        complete++;
        fill("part",p.slice().reverse().join(", "));
        verifyResult(q,N,p.length,N-p[0]);
        check(txt("order").includes(label),"normalized output");
      }
    }
    check($("stats").children.length===5,"bars");
    for(let j=0;j<=4;j++){
      const bar=$("stats").children[j],filtered=rows.filter(row=>row[2]===j);
      check(bar.children[1].textContent===filtered.length.toLocaleString("en-US"),"bar count");
      const expected=rows.length===0?0:100*filtered.length/rows.length;
      check(Math.abs(Number.parseFloat(bar.children[2].style.width)-expected)<1e-9,"bar width");
      check(bar.disabled===(filtered.length===0),"filter state");
      if(!filtered.length)continue;
      bar.click();check(bar.attrs["aria-pressed"]==="true","filter");
      check($("shape").children.length===filtered.length,"filtered count");
      for(const [k,item] of $("shape").children.entries()){
        check(item.textContent===filtered[k][1],"filtered list");
      }
      bar.click();check(bar.attrs["aria-pressed"]==="false","unfilter");
      check($("shape").children.length===rows.length,"restored list");
    }
  }
}
check(complete===4507&&subset===3467,"all shapes checked");
for(const [raw,q,N,K,S] of input.tests){fill("part",raw);verifyResult(q,N,K,S);}
for(const raw of ["", " ", "0","1+0","1×0","1,2,","1,,2","+1","1++2","3.1","-2","一","2××3","4*","1e5","0xff","3/4","<script>","∞"]){
  fill("part",raw);
  check(!$("error").hidden&&$("part").attrs["aria-invalid"]==="true","validation "+raw);
  for(const id of ["answer","total","groups","rest"])check(txt(id)==="—","stale "+id);
  check($("score").attrs["data-mode"]==="error"&&!txt("order"),"clear error");
}
pick("pAfter");checkDemo(true,false);
complete+subset;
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
              + ",{input},{timeout:30000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "console.log(result);")
    proc = subprocess.run([node, "-"], input=runner, encoding="utf-8", text=True,
                          capture_output=True, timeout=45)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2500:])
    assert proc.stdout.strip() == "7974"
    print("PASS: all 4507 catalog rows, 3467 strictly sub-half rows, movement of"
          f" address 13, filters, {len(data['tests'])} extra inputs and invalid states.")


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


if __name__=="__main__":
    from pathlib import Path
    source=Path(__file__).with_name("continuum.html").read_text(encoding="utf-8")
    assert source.count("第二十九卷")==2 and "第二十八卷" not in source
