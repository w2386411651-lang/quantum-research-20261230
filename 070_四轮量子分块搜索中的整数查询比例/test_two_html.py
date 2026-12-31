"""Check two.html's embedded integers and UI without network or real clipboard.

Run python -B test_two_html.py. Python 3.9+ checks the local source records
and arithmetic with decimal.Decimal. With Node 18+ on PATH, it additionally
checks the original JavaScript, UI handlers, paging, copying and TXT export.
The mathematical proofs are separate from this presentation test.
"""
import json
import re
import shutil
import subprocess
from decimal import Decimal, localcontext
from pathlib import Path

BASE = Path(__file__).resolve().parent
HTML = (BASE / "two.html").read_text(encoding="utf-8")


def source_rows():
    census = json.loads((BASE / "capacity-census.json").read_text(encoding="utf-8"))
    first = min((r for r in census["candidates"] if r["extra"] == 1), key=lambda r: int(r["n"]))
    rows = {"11": {"n": first["n"], "d": str(int(first["slots"])-int(first["n"])-1), "L": 1}}
    for k, multiple in [(19, 2), (27, 3), (42, 5), (57, 7)]:
        lines = (BASE / f"threshold-{k}.txt").read_text(encoding="ascii").splitlines()
        assert len(lines) == 7 and lines[0] == str(k)
        rows[str(k)] = {"n": lines[2], "d": lines[3], "L": multiple}
    assert [len(r["n"]) for r in rows.values()] == [41, 3026, 6438, 5091, 327812]
    return rows


def reference(rows):
    out = {}
    for k, row in rows.items():
        n, d, mult = row["n"], row["d"], row["L"]
        assert all(re.fullmatch(r"[1-9][0-9]*", v) for v in (n, d))
        with localcontext() as ctx:
            ctx.prec = len(n)+10
            ctx.Emax = 9999999
            assert 0 < Decimal(d) < Decimal(n)
            m = Decimal(n)*mult+Decimal(d)
            out[k] = dict(row, k=k, m=format(m, "f"), M=format(m+1, "f"))
    assert out["11"]["M"] == "41755918398242682256154882879076134603102"
    assert len(out["57"]["M"]) == 327813
    return out


NODE = r"""
const fs=require("node:fs"),assert=require("node:assert/strict");
const html=fs.readFileSync("two.html","utf8");
const raw=id=>html.split('<script id="'+id+'"')[1].split("</script>")[0].split(">").slice(1).join(">");
const engine=Function(raw("engine")+"\nreturn twoRounds;")();
const data=JSON.parse(raw("source")),api=engine(data);
const expected=JSON.parse(fs.readFileSync(0,"utf8"));
for(let k=2;k<6000;k++){
  const s=String(k),result=api.classify("  000"+s+" ");
  assert.deepEqual(result,{k:s,hit:Object.hasOwn(data,s),after:k>=58});
}
assert.equal(api.classify("9".repeat(2000)).after,true);
for(const invalid of ["","0","1"," 001 ","-11","1.0","12,000","1e3","2.3","0x11","x","<script>","Infinity","2\n3"])
  assert.throws(()=>api.classify(invalid),RangeError);
for(const invalid of [-1,0,3,NaN,1.1,Infinity])assert.throws(()=>api.chunk("12",invalid),RangeError);
let reads=0;
for(const [k,row] of Object.entries(expected)){
  const r=api.load(k);
  assert.deepEqual(r,row);
  for(const field of ["n","d","m","M"]){
    const chunks=[];
    for(let p=1;p<=r[field].length;p+=300){
      const c=api.chunk(r[field],p);
      assert.equal(c.start,p-1);
      assert.equal(c.end,Math.min(r[field].length,p+299));
      assert.equal(c.text.length,c.end-c.start);
      assert.ok(c.text.length<=300);
      chunks.push(c.text);
      reads++;
    }
    assert.equal(chunks.join(""),row[field]);
  }
}
const carry=engine({a:{n:"999999",L:7,d:"6"}}).load("a");
assert.equal(carry.m,"6999999");assert.equal(carry.M,"7000000");
let downloaded=null,blob=null,copy=null;
class El{
  constructor(){
    this.attrs={};this.children=[];this.textContent="";this.hidden=false;
    this.classList={toggle:(name,b)=>{this[name]=b;}};
    this.value="";
  }
  append(...nodes){this.children.push(...nodes);}
  replaceChildren(...nodes){this.children=nodes;}
  setAttribute(k,v){this.attrs[k]=v;}
  removeAttribute(k){delete this.attrs[k];}
  focus(){}
  select(){this.selected=true;}
  scrollIntoView(){}
  click(){if(this.download)downloaded=this.download;else this.onclick();}
  remove(){}
}
const pool={},id=k=>pool[k]??(pool[k]=new El());
const document={body:new El(),createElement:()=>new El(),createTextNode:x=>x,getElementById:id};
const clipboard={writeText:async v=>{copy=v;}};
const URL={createObjectURL:b=>{blob=b;return "blob:local";},revokeObjectURL(){}};
id("source").textContent=raw("source");
id("reader").hidden=true;
const app=Function("document","navigator","URL","setTimeout","twoRounds",raw("ui"));
app(document,{clipboard},URL,()=>{},engine);
const ev={preventDefault(){}};
(async()=>{
  assert.equal(id("cells").children.length,56);
  assert.equal(id("tabs").children.length,5);
  id("after").click();assert.equal(id("jump").hidden,true);
  for(const [j,btn] of id("cells").children.entries()){
    btn.click();
    assert.equal(id("blocks").value,String(j+2));
    assert.equal(id("jump").hidden,!Object.hasOwn(data,String(j+2)));
  }
  id("blocks").value="1";id("check").onsubmit(ev);assert.equal(id("invalid").hidden,false);
  id("blocks").value="000101";id("check").onsubmit(ev);assert.equal(id("blocks").value,"101");
  for(const [index,k] of Object.keys(data).entries()){
    const row=expected[k];
    id("tabs").children[index].click();
    assert.equal(id("caseNote").textContent.includes(k==="11"?"已证明":"尚未证明"),true);
    id("save").click();
    assert.equal(downloaded,"two-K"+k+".txt");
    const txt=(await blob.text()).split("\r\n");
    for(const name of ["n","d","m","M"])assert.ok(txt.includes(name+"="+row[name]));
    for(const [number,field] of ["n","m","M"].entries()){
      const ops=id("rows").children[number].children[2];
      await ops.children[1].onclick();
      assert.equal(copy,row[field]);
      ops.children[0].click();
      assert.equal(id("field").value,field);
      assert.equal(id("reader").hidden,false);
      id("last").click();
      const last=api.chunk(row[field],row[field].length);
      assert.equal(id("number").children.map(a=>a.textContent).join(""),last.text);
      id("first").click();
      id("pos").value=String(row[field].length);id("go").onsubmit(ev);
      assert.equal(id("number").children.at(-1).children[1].textContent,row[field].at(-1));
      id("pos").value="1e2";id("go").onsubmit(ev);
      assert.ok(id("message").textContent);
      id("close").click();
      assert.equal(id("reader").hidden,true);
    }
    id("viewD").click();await id("copyField").onclick();assert.equal(copy,row.d);
    id("field").value="n";id("field").onchange();
    if(row.n.length>300){
      id("next").click();assert.equal(id("pos").value,"301");
      id("prev").click();assert.equal(id("number").children[0].textContent,row.n.slice(0,10));
    }
    id("close").click();
  }
  clipboard.writeText=async()=>{throw Error("disabled");};
  id("viewD").click();await id("copyField").onclick();
  assert.equal(id("manual").hidden,false);
  assert.equal(id("manual").selected,true);
  assert.equal(id("manual").value,expected["57"].d);
  console.log("PASS: 5998 classifications,",reads,"digit pages, 5 exports, copy and fallback");
})().catch(err=>{console.error(String(err).slice(0,400));process.exitCode=1;});
"""


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    rows=source_rows()
    embedded=json.loads(HTML.split('<script id="source" type="application/json">')[1].split("</script>")[0])
    assert rows==embedded
    assert "default-src 'none'" in HTML
    assert not re.search(r"https?:|<iframe|<script\s+src|fetch\(|XMLHttpRequest",HTML,re.I)
    assert set(re.findall(r'href="([^"]+)"',HTML))=={"two.pdf","many.pdf","capacity.html","README.md","#cases"}
    fields=re.findall(r' id="([^"]+)"',HTML)
    assert len(fields)==len(set(fields))
    assert set(re.findall(r'el\("([^"]+)"\)',HTML))<=set(fields)
    expected=reference(rows)
    print("PASS: local references, five source records and decimal reference values")
    node=shutil.which("node")
    if not node:
        print("Node.js not found: JS and callback tests skipped.")
        return
    subprocess.run([node,"-e",NODE],input=json.dumps(expected).encode("ascii"),cwd=BASE,check=True)


if __name__=="__main__":
    main()
