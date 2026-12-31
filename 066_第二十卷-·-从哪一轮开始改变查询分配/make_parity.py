"""Build parity.html and verify its exact lookup. Python 3.9+ and Node.js 18+."""
from pathlib import Path
import argparse,csv,subprocess,shutil,json
BASE=Path(__file__).resolve().parent
TARGET=BASE/'parity.html'
TEMPLATE=r'''<!DOCTYPE html>
<html lang="zh-CN">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="color-scheme" content="light">
<title>并行分块搜索 · 最少轮数查询</title>
<style>
:root{--ink:#152f38;--teal:#006a61;--deep:#103b3e;--muted:#50666a;--paper:#f7f6f0;--line:#d1dcd7;--spot:#ffcb7b;--light:#e3f2eb}
*{box-sizing:border-box}body{margin:0;font:16px/1.7 system-ui,"Microsoft YaHei",sans-serif;background:var(--paper);color:var(--ink);font-variant-numeric:tabular-nums}
main{max-width:1080px;margin:auto;padding:22px 34px 28px}header,footer,.flex{display:flex;align-items:center;justify-content:space-between;gap:12px;flex-wrap:wrap}
header,footer{font-size:13px;color:var(--muted);border-bottom:1px solid var(--line);padding:0 0 15px}header b{display:flex;align-items:center;gap:12px;letter-spacing:1px;color:var(--teal)}
header b:before{content:'';width:19px;height:19px;background:linear-gradient(90deg,#006a61 42%,transparent 42% 55%,#006a61 55%);clip-path:polygon(0 0,100% 0,100% 100%,55% 100%,55% 65%,0 65%)}
h1,h2,p{margin:0}h1{font-size:clamp(26px,4.3vw,42px);line-height:1.3;letter-spacing:-1px;margin:24px 0 8px}h2{font-size:19px;line-height:1.5}
.lead,small,footer,.quiet{color:var(--muted)}.lead{margin-bottom:23px}.quiet,small{font-size:14px}
.grid{display:grid;grid-template-columns:1fr 1fr;overflow:hidden;border:1px solid var(--line);border-radius:16px;background:#fff}
.fields,.result{padding:24px 28px;min-width:0}
button,input{font:inherit;color:inherit}button{cursor:pointer;border:1px solid #b6c9c4;background:white;border-radius:8px;padding:7px 13px;min-height:42px;font-weight:600;line-height:1.4;transition:background .15s}button:disabled{opacity:.42;cursor:default}
button:hover:enabled,button[aria-pressed=true]{background:var(--light);color:var(--teal);border-color:var(--teal)}
:focus-visible{outline:3px solid #ca7811;outline-offset:3px}
label{display:block;font-weight:650;font-size:14px;margin-bottom:6px}.step{display:flex;gap:6px;align-items:stretch}.step button{width:44px;font-size:20px;padding:0}
input{font-weight:620;border:1px solid #a9beb9;min-width:0;width:100%;font-size:19px;background:#fff;border-radius:8px;padding:7px 12px;font-variant-numeric:tabular-nums}
input[aria-invalid=true]{border-color:#b33216}
.samples{display:flex;gap:6px;flex-wrap:wrap;margin:10px 0 20px}.samples button{font-size:13px;padding:5px 10px;border-radius:7px;min-height:35px}
.tip{margin-top:7px;font-size:13px;color:var(--muted)}#error{font-size:14px;color:#a22a11;font-weight:600}
.result{background:var(--deep);color:white;display:flex;flex-direction:column;justify-content:space-between;gap:13px}
.tag{letter-spacing:1px;font-size:14px;color:#b8e3db}.number{font-size:clamp(44px,6vw,66px);font-weight:650;line-height:1.22;letter-spacing:-1.5px}.unit{font-size:18px;margin-left:12px}
#note{font-size:15px;line-height:1.6;color:#ffe1af;font-weight:600}
#params{font-size:14px;color:#d7efea;overflow-wrap:anywhere}
.split{border-top:1px solid #ffffff38;padding-top:11px}.split .flex{font-size:13px;gap:4px}.split strong{color:var(--spot);font-size:16px;overflow-wrap:anywhere}
.track{display:flex;gap:3px;height:9px;border-radius:4px;overflow:hidden;margin:9px 0 0}.track i{background:#a8e2d5}.track i+i{background:var(--spot);flex:1}
section{margin-top:25px}
table{width:100%;border-collapse:collapse;text-align:right;margin:11px 0 7px;font-size:16px}th,td{border-block:1px solid var(--line);padding:10px 14px}th:first-child,td:first-child{text-align:left}thead th{font-size:13px;color:var(--muted);font-weight:600}tbody th{font-weight:600}
tbody tr.active{background:#e1efea;color:#005e55;font-weight:bold}td.extra{color:#9a410b}td span{font-size:12px;font-weight:700;display:inline-block;margin-left:5px}.active th{box-shadow:inset 4px 0 #007469}
details{border-top:1px solid var(--line);margin-top:18px;padding-top:11px}summary{font-weight:650;cursor:pointer}details p{margin:8px 0;font-size:15px;overflow-wrap:anywhere}#proof{background:#ebeee9;border-radius:8px;padding:12px 16px;margin-top:10px;overflow-wrap:anywhere}
footer{margin-top:22px;border-bottom:0;padding:12px 0 0;border-top:1px solid var(--line);line-height:1.7}
[hidden]{display:none!important}
@media(max-width:740px){main{padding:15px 17px 24px}.grid{grid-template-columns:1fr}.fields,.result{padding:19px 20px}
.lead{font-size:15px}h1{margin-top:18px}header{font-size:12px;gap:5px}.samples{margin-bottom:15px}.result{gap:9px}td,th{padding:9px 6px;font-size:14px}thead th{font-size:12px}td span{font-size:11px}.quiet{font-size:13px}.number{font-size:48px}}
@media(max-width:370px){main{padding-inline:11px}.fields,.result{padding:15px 13px}.samples button{font-size:12px;padding-inline:8px}td,th{font-size:13px;padding-inline:4px}td span{margin-left:3px}}
@media print{button,.samples{display:none}.grid{grid-template-columns:1fr 1fr}.result{print-color-adjust:exact}main{padding:0}section,details{break-inside:avoid}}
</style>
<main>
<header><b>量子查询研究　/　11</b><span>并行分块搜索　·　离线查询</span></header>
<h1>保证找对块，最少需要几轮？</h1>
<p class="lead">数据库里只有一个标记。每块有 12q 个位置，每轮最多查 13q 次。把两者同时放大，比较保证答对所需的轮数。</p>
<div class="grid">
 <div class="fields">
 <label for="blocks">块数 K</label>
 <div class="step"><button id="prev" aria-label="减少一块">−</button><input id="blocks" inputmode="numeric" autocomplete="off" value="800116017" aria-describedby="range"><button id="next" aria-label="增加一块">+</button></div>
 <div class="tip" id="range">已核验 2 至 800,116,017 块</div>
 <div class="samples"><button data-k="540213700">首次少一轮</button><button data-k="800116017">首次多一轮</button><button data-k="11">11 块</button></div>
 <label for="factor">放大倍数 q</label>
 <div class="step"><button id="dec" aria-label="减少一倍">−</button><input id="factor" inputmode="numeric" autocomplete="off" value="3" aria-describedby="hint"><button id="inc" aria-label="增加一倍">+</button></div>
 <div id="hint" class="tip">请输入正整数，最多 120 位</div>
 <div id="error" role="alert"></div>
 </div>
 <div class="result" aria-live="polite">
 <div><div class="tag">最少并行轮数</div><b class="number" id="answer">—</b><span class="unit">轮</span>
 <p id="params"></p></div>
 <p id="note"></p>
 <div id="balance" class="split">
 <div class="flex"><span>两块尽量平分查询槽</span><strong id="split"></strong></div>
 <div class="track" aria-hidden="true"><i id="part"></i><i></i></div>
 </div>
 </div>
</div>
<noscript>请启用 JavaScript，或阅读同目录的 parity.pdf。</noscript>
<section id="comparison">
<div class="flex"><h2>同一块数下的比较</h2><small id="current"></small></div>
<table><thead><tr><th scope="col">倍数</th><th scope="col">每块位置</th><th scope="col">每轮槽数</th><th scope="col">最少轮数</th></tr></thead><tbody id="rows"></tbody></table>
<div class="quiet" id="guide"></div>
<details open><summary>怎样核对这个答案？</summary><div id="proof"></div>
<p class="quiet">轮数少一轮就无法保证答对。共同边界可查研究包中的 parity-common.csv。两处特殊边界见研究稿第 3 章，复算程序为 verify_parity_first.py。</p></details>
</section>
<details><summary>为什么增加查询槽有时反而要多一轮？</summary>
<p>数据库的大小也在增加。偶数倍时，每轮可以给两个块各分一半槽数。奇数倍时，两个块至少相差一个槽。图中只展示一种候选分配，算法还可以查询其他块，并把多种分配叠加起来。</p>
<p>研究稿证明了两处严格变化。在 540,213,700 块时，一倍比其余倍数多一轮。在 800,116,017 块时，一倍和三倍都要多一轮。其余已核验块数的结果一致。若数据库大小不变，多出的查询槽可以闲置。</p>
<p>这里采用标准位查询，允许辅助空间、相干控制和闲置，按最坏分支计轮数。页面不估计物理耗时、纠错或门数。</p>
</details>
<footer><span>RuoyuLiu　·　
</main>
<script>
"use strict";
const cuts=[__DATA__];
const MAX=800116017, FIRST=540213700, T1=17538, T2=21344;
const qMax=10n**120n-1n;
function parse(s,max,min=1n){
 let v=s.trim().normalize('NFKC');
 if(!/^(?:[0-9]+|[0-9]{1,3}(?:,[0-9]{3})+)$/.test(v))return null;
 v=v.replaceAll(',',"");if(v.length>120)return null;
 const n=BigInt(v);return n<=max&&n>=min?n:null;
}
function limit(t,q){
 if(t===T1)return FIRST-Number(q===1n);
 if(t===T2)return MAX-Number(q===1n||q===3n);
 if(t>T2)return MAX;
 return cuts[t];
}
function solve(k,q){
 if(!Number.isInteger(k)||k<2||k>MAX||typeof q!=="bigint"||q<1n||q>qMax)throw RangeError("超出核验范围");
 let l=1,r=T2+1;
 while(l<r){const m=(l+r)>>1;if(k<=limit(m,q))r=m;else l=m+1}
 return l;
}
const $=id=>document.getElementById(id);
function fmt(n){return n.toLocaleString("en-US")}
const block=$("blocks"),factor=$("factor");
function update(){
 const K=parse(block.value,BigInt(MAX),2n),q=parse(factor.value,qMax);
 const k=Number(K),ok=K!==null&&q!==null;
 block.setAttribute("aria-invalid",String(K===null));factor.setAttribute("aria-invalid",String(q===null));
 $("prev").disabled=k<=2;$("next").disabled=K===null||k===MAX;
 $("dec").disabled=q===null||q<=1n;$("inc").disabled=q===null||q===qMax;
 $("comparison").hidden=$("balance").hidden=!ok;
 document.querySelectorAll('[data-k]').forEach(b=>b.setAttribute('aria-pressed',String(k===Number(b.dataset.k))));
 $("error").textContent=K===null?"块数须为 2 至 800,116,017 的整数。":q===null?"倍数须为 1 至 120 位的正整数。":"";
 if(!ok){$("answer").textContent="—";$("params").textContent="";$("note").textContent="请在核验范围内输入。";return}
 const t=solve(k,q),fast=solve(k,2n),lost=t-fast;
 $("answer").textContent=fmt(t);
 $("params").textContent="每块 "+fmt(q*12n)+" 个位置 · 每轮 "+fmt(q*13n)+" 槽";
 $("note").textContent=k===FIRST?(lost?"一倍比其余倍数多一轮。":"比一倍少一轮，继续放大时轮数相同。"):
 k===MAX?(lost?"此处一倍和三倍都比两倍多一轮。":"比一倍和三倍各少一轮。"):"在这个块数下，所有正整数倍数的最少轮数相同。";
 const a=q*13n/2n,b=q*13n-a;
 $("split").textContent=fmt(a)+" + "+fmt(b);
 $("part").style.flex=String(Number(a)/Number(b));
 $("current").textContent=fmt(k)+" 块";
 const rows=$("rows");rows.replaceChildren();
 for(const i of [1n,2n,3n,4n]){
  let tr=document.createElement("tr"),n=solve(k,i);
  if(q===i)tr.className="active";
  for(const [j,value] of [i+" 倍",fmt(12n*i),fmt(13n*i),fmt(n)].entries()){
   let td=document.createElement(j?"td":"th");td.textContent=value;if(!j)td.scope="row";
   if(j===3&&n>fast){td.className="extra";let mark=document.createElement("span");mark.textContent="+1";td.append(mark)}
   tr.append(td);
  }
  rows.append(tr);
 }
 $("guide").textContent=(q>4n?"所选倍数的结果与四倍相同。":"")+"所有四倍及以上的最少轮数相同。"+(k===MAX||k===FIRST?" +1 表示比表中最低值多一轮。":"");
 const lo=limit(t-1,q)+1,hi=limit(t,q);
 $("proof").textContent="在所选倍数下，"+(t===1?"零轮只能猜测。":fmt(t-1)+" 轮最多能保证在 "+fmt(lo-1)+" 块中答对。")+
 (t>T2?"在所查块数上，"+fmt(t)+" 轮已有可行构造。此处是页面核验范围的上限。":
 fmt(t)+" 轮最多能覆盖 "+fmt(hi)+" 块。")+
 (t<=T2&&hi>lo?"所以从 "+fmt(lo)+" 到 "+fmt(hi)+" 块都恰需 "+fmt(t)+" 轮。":"");
}
for(const f of [block,factor])f.addEventListener("input",update);
for(const [id,f,d] of [["prev",block,-1n],["next",block,1n],["dec",factor,-1n],["inc",factor,1n]]){
 $(id).addEventListener("click",()=>{const n=parse(f.value,qMax);if(n!==null){f.value=String(n+d);update()}});
}
document.querySelectorAll('[data-k]').forEach(el=>el.addEventListener('click',()=>{
 block.value=el.dataset.k;factor.value=block.value===String(MAX)?"3":block.value===String(FIRST)?"2":"1";update();
}));
update();
</script>
</html>
'''
def cutoffs():
    with (BASE/'parity-common.csv').open('r',encoding='ascii') as f:
        D={int(r['rounds']):int(r['last_all']) for r in csv.DictReader(f)}
    assert set(D)==set(range(1,21344))-{17538}
    D[0]=1
    D[17538]=540213699
    D[21344]=800116016
    assert all(D[t]<D[t+1] for t in range(21344))
    return D
def build(D):
    lst=[D[i] if i not in (17538,21344) else None for i in range(21345)]
    return TEMPLATE.replace('__DATA__',json.dumps(lst,separators=(',',':'))[1:-1])
def check(D):
    html=TARGET.read_text(encoding='utf8')
    assert html==build(D)
    assert not any(t in html for t in ('https://','http://','fetch(','XMLHttpRequest','<iframe','<link '))
    script=html.split('<script>')[1].split('const $=')[0]
    expected=[]
    for q in [1,2,3,4,5,41,10**120-1]:
        limits=[D[i] for i in range(21345)]
        if q!=1:limits[17538]+=1
        if q not in (1,3):limits[21344]+=1
        expected.append([str(q),limits])
    test=r"""
const assert=require("node:assert/strict");
let count=0;
for(const [qs,L] of expected){
 const q=BigInt(qs);
 for(let j=1;j<=21344;j++){
   assert.equal(solve(L[j-1]+1,q),j);
   assert.equal(solve(L[j],q),j);count+=2;
 }
 if(L[21344]<MAX){assert.equal(solve(MAX,q),21345);count++}
}
for(let k of [0,1,1.5,800116018,NaN])assert.throws(()=>solve(k,1n));
for(let q of [-1n,0n,10n**120n])assert.throws(()=>solve(5,q));
for(let s of ["", " ", "0", "e", "1.2","13,1","-3","1e6","1"+"0".repeat(120)])assert.equal(parse(s,qMax),null);
assert.equal(parse("８００，１１６，０１７",800116017n),800116017n);
assert.equal(parse(" 42 ",qMax),42n);
console.log("PASS",count,"limit checks and input validation");
"""
    js=script+'\nconst expected='+json.dumps(expected,separators=(',',':'))+';\n'+test
    subprocess.run(['node','-'],input=js.encode('utf8'),check=True)
    # Isolate event handling from any browser, disk or network resources.
    import re
    ids=re.findall(r' id="([^"]+)"',html)
    assert len(ids)==len(set(ids))
    keys=re.findall(r' data-k="(\d+)"',html)
    harness=r"""
const assert=require('node:assert/strict');
const el=()=>({style:{},child:[],dataset:{},hidden:false,events:{},
  append(x){this.child.push(x)},replaceChildren(){this.child=[]},
  setAttribute(k,v){this[k]=v},addEventListener(k,f){this.events[k]=f}});
const E=Object.fromEntries(ids.map(i=>[i,el()]));
const preset=keys.map(k=>Object.assign(el(),{dataset:{k}}));
E.blocks.value='800116017';E.factor.value='3';
const document={getElementById:k=>E[k],createElement:()=>el(),querySelectorAll:s=>preset};
"""
    tests=r"""
const read=()=>E.answer.textContent.replaceAll(',','');
assert.equal(read(),'21345');assert.equal(E.rows.child.length,4);
E.dec.events.click();assert.equal(read(),'21344');
E.inc.events.click();assert.equal(read(),'21345');
E.prev.events.click();assert.equal(read(),'21344');E.next.events.click();
preset[0].events.click();assert.equal(read(),'17538');
E.dec.events.click();assert.equal(read(),'17539');
preset[2].events.click();assert.equal(read(),'2');E.next.events.click();assert.equal(read(),'3');
E.blocks.value='800,116,018';E.blocks.events.input();assert(E.comparison.hidden);
E.blocks.value='2';E.blocks.events.input();assert.equal(read(),'1');assert(E.prev.disabled);
E.factor.value='0';E.factor.events.input();assert(E.comparison.hidden);
preset[1].events.click();assert(!E.comparison.hidden);assert.equal(read(),'21345');
E.factor.value='9'.repeat(120);E.factor.events.input();assert(E.inc.disabled);
assert.equal(read(),'21344');console.log('PASS: isolated control logic for all presets, endpoints and adjacent inputs');
"""
    controls='const ids='+json.dumps(ids)+',keys='+json.dumps(keys)+';\n'+harness
    controls+=html.split('<script>')[1].split('</script>')[0]+tests
    subprocess.run(['node','-'],input=controls.encode('utf8'),check=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit("Keep assertions on")
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    D=cutoffs()
    if args.write:TARGET.write_bytes(build(D).encode('utf8'))
    check(D)
