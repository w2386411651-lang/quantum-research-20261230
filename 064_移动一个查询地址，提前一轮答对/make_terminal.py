"""Build and check the local, standalone terminal.html.

python -B make_terminal.py             check the distributed HTML (Python 3.9+, Node 18+)
python -B make_terminal.py --write     recreate the HTML from this file and check it
python -B make_terminal.py --build-only    recreate the HTML with Python only

The check also uses this volume's local verify_terminal_one, verify_terminal_narrow
and verify_terminal_pair. The HTML itself has no runtime dependencies.
The tests execute JS arithmetic and event handlers in a minimal DOM mock in Node.
They make no browser layout or accessibility claims.
"""
import argparse
from decimal import Decimal, localcontext
from html.parser import HTMLParser
import json
import math
from pathlib import Path
import shutil
import subprocess

TARGET = Path(__file__).with_name("terminal.html")

PAGE = r"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>并行分块搜索能省多少轮？ · 末轮研究</title>
<style>
:root{--paper:#f8f8f2;--ink:#182c29;--green:#086351;--mint:#d3ebdc;--amber:#914617;--faint:#e7e9df;--line:#ccd6cd;--muted:#51645c;--serif:Georgia,"Noto Serif CJK SC","Source Han Serif SC","Songti SC","STSong","SimSun",serif;--mono:ui-monospace,"Cascadia Mono",Consolas,"SFMono-Regular",monospace}
*{box-sizing:border-box}
body{margin:0;color:var(--ink);background:var(--paper);font:16px/1.7 "PingFang SC","Microsoft YaHei","Noto Sans CJK SC",sans-serif;font-variant-numeric:tabular-nums;overflow-wrap:anywhere}
a{color:var(--green);text-decoration:underline;text-decoration-thickness:1px;text-underline-offset:4px}
button,input{font:inherit;color:inherit;border-radius:5px;border:1px solid var(--line);background:#fff;min-width:0}
button{cursor:pointer;min-height:40px;touch-action:manipulation;padding:6px 12px;font-size:14px;line-height:1.5}
button:hover,button[aria-pressed=true]{border-color:var(--green);background:#e2f2e7;color:#044939}
button:disabled{cursor:default;color:#7f8c86;background:var(--faint);border-color:transparent}
button:focus-visible,input:focus-visible,a:focus-visible,summary:focus-visible{outline:3px solid #cc742e;outline-offset:3px}
input{font:500 18px/1.5 var(--mono);padding:10px 12px;width:100%;display:block;margin-top:5px}
input[aria-invalid=true]{border-color:#a34723}
h1,h2,h3,p,figure{margin:0}
p+p{margin-top:10px}
h1,h2,h3{font-family:var(--serif);font-weight:700;line-height:1.35}
h1{font-size:clamp(29px,4.5vw,50px);margin:5px 0 12px}
h2{font-size:clamp(23px,3vw,33px);margin:4px 0 14px}
h3{font-size:21px;margin-bottom:10px}
small,figcaption,.note{font-size:14px;line-height:1.7;color:var(--muted)}
.mono,.digit,.stat,.figure{font-family:var(--mono);letter-spacing:-.025em}
.math{font-family:Georgia,"Times New Roman",var(--serif);font-size:1.08em}
.eyebrow{display:flex;align-items:center;gap:10px;font-size:13px;font-weight:650;color:var(--green);letter-spacing:.08em}
.eyebrow::before{content:"";display:inline-block;width:23px;height:2px;background:currentColor}
.page{width:min(calc(100% - 68px),1080px);margin:auto}
header,footer,.between,.nav,.brand,.chips,.pairtabs{display:flex;align-items:center;gap:12px;flex-wrap:wrap}
header,footer,.between{justify-content:space-between}
header{padding:21px 0 18px;border-bottom:1px solid var(--line);font-size:14px}
.brand{font-weight:650;gap:10px}
.nav{gap:22px}
.intro{padding:30px 0 24px;max-width:860px}
.intro p{max-width:770px;color:var(--muted)}
.block{padding:36px 0;border-top:1px solid var(--line)}
.calc,.cols,.paircols{display:grid;grid-template-columns:minmax(270px,.73fr) minmax(0,1.27fr);gap:32px}
.calc{gap:0;border:1px solid var(--line);border-radius:10px;overflow:hidden;background:#fff}
.tools,.result{padding:clamp(20px,3.1vw,36px)}
.tools{background:#f0f2e9;display:flex;flex-direction:column;gap:17px}
.fields{display:grid;grid-template-columns:1fr 1fr;gap:12px}
label{font-size:14px;font-weight:600;display:block}
.chips,.pairtabs{gap:7px}
.chips button{padding:6px 11px}
#double{border:1px solid var(--green);color:#fff;background:var(--green)}
#double:hover{background:#084e43}
#double:disabled{opacity:.55}
.examples{margin-top:1px;padding-top:16px;border-top:1px solid #d4dbcf}
.examples p{font-weight:600;font-size:14px;margin-bottom:9px}
#ratio{color:var(--green);font:600 18px var(--mono)}
.warning{color:#9d330f;font-size:14px;margin:0}
.warning:empty{display:none}
.stat{font-weight:600;letter-spacing:-.055em;line-height:1.3;font-size:clamp(27px,3.3vw,41px);color:var(--green);margin:9px 0}
.stat.range{font-size:clamp(20px,2.55vw,30px)}
.stat span{white-space:nowrap}
.stat i{font:400 16px/1.4 sans-serif;letter-spacing:0;margin-inline:9px}
.muted{font-size:14px;color:var(--muted)}
#B{font:600 15px var(--mono);letter-spacing:-.02em}
#verdict{margin:20px 0 6px;border-top:1px solid var(--line);padding-top:15px}
#reason{font-size:15px;margin-bottom:12px}
.boundrow,.ticks{display:flex;justify-content:space-between;align-items:center;gap:6px}
.boundrow{margin-top:22px;color:var(--muted);font-size:13px}
.boundrow div:last-child{text-align:right}
.boundrow b{display:block;font:500 14px var(--mono);color:var(--ink)}
.track{height:6px;background:#dfe8df;position:relative;margin:10px 7px 9px;border-radius:4px}
.track::after,.track::before{content:"";position:absolute;width:1px;height:14px;top:-4px;background:var(--muted)}
.track::after{right:0}
.track i{display:block;height:100%;position:absolute;top:0;border-radius:5px;background:var(--green)}
.track .point{width:13px!important;height:13px;top:-4px;transform:translateX(-6px);outline:3px solid #fff;border-radius:50%}
.track .span{background:#40816a}
#zone{font-size:14px;border-top:1px dashed var(--line);margin-top:16px;padding-top:14px}
#zone .mono{font-size:14px}
.zrow{display:flex;justify-content:space-between;align-items:baseline;flex-wrap:wrap;gap:2px 12px}
#zone em{font-weight:600;font-style:normal;color:var(--amber)}
details{padding:17px 0;color:var(--muted);font-size:14px}
summary{font-weight:600;color:var(--green);cursor:pointer;width:fit-content}
details p{max-width:890px;margin-top:10px}
#grid{margin-top:14px}
#grid h2{margin-top:8px}
.standfirst{max-width:780px}
.paircols{grid-template-columns:1fr 1fr;margin-top:24px}
.experiment{padding:25px 28px;background:#f1f3ea;border:1px solid var(--line);border-radius:8px}
#q{width:110px;display:inline-block;margin:0 0 0 12px;vertical-align:middle}
.pairtabs{padding-top:13px}
.pairtabs button{width:41px;font:500 15px var(--mono)}
#pq{font-size:15px}
.bars{margin:24px 0 12px}
.bar{display:grid;grid-template-columns:3em 1fr minmax(4em,auto);gap:11px;align-items:center;font-size:14px;margin:10px 0}
.bar b{text-align:right;font:600 15px var(--mono)}
.capacity{height:26px;background:#dfe6dd;border:1px solid #d2dacf;border-radius:3px;position:relative;overflow:hidden}
.capacity i{display:block;height:100%;background:#137560}
.capacity::after{content:"";position:absolute;inset:0;background:var(--lines,transparent);pointer-events:none}
#barB{background:#207b65}
#gapbody{margin-top:22px;border-top:1px solid var(--line);padding-top:18px}
#gap{font:600 15px/1.6 var(--mono);color:var(--green);margin:5px 0}
#comparison{font-size:14px}
.pairs{padding:4px 0}
.exact{display:flex;align-items:baseline;justify-content:space-between;flex-wrap:wrap;gap:2px 14px;padding:13px 0;border-bottom:1px solid var(--line)}
.exact .mono{font-size:16px;color:var(--green);font-weight:600}
.exact b{color:var(--ink)}
.density{margin-top:21px}
.figure{font-size:clamp(20px,2.7vw,31px);color:var(--green);letter-spacing:-.045em;font-weight:600;line-height:1.5}
.density p{font-size:15px}
.formula{padding:12px 16px;border-left:2px solid #ad683f;color:var(--ink);background:#f1f2e9;margin:15px 0;font-size:18px}
.quarter{display:grid;grid-template-columns:1fr 1fr;gap:36px;align-items:center}
.qgrid{border-top:1px solid var(--line)}
.qgrid button{display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;width:100%;border:0;border-radius:0;border-bottom:1px solid var(--line);background:transparent;padding:12px 10px;text-align:left;gap:5px;font-size:15px}
.qgrid button:hover{background:#e6efe5}
.qgrid .mono{font-weight:600;color:var(--green)}
footer{border-top:1px solid var(--line);padding:20px 0 34px;font-size:13px;color:var(--muted)}
[hidden]{display:none!important}
@media(max-width:820px){
.page{width:min(calc(100% - 38px),670px)}
.calc,.paircols,.quarter{grid-template-columns:1fr}
.quarter,.paircols{gap:20px}
.tools,.result{padding:21px}
.fields input{font-size:16px}
.intro,.block{padding:23px 0}
.tools{gap:12px}
.examples{padding-top:12px}
.nav{gap:14px}
.experiment{padding:20px}
}
@media(max-width:440px){
.page{width:calc(100% - 28px)}
header{padding:14px 0;font-size:13px;gap:8px}
header nav{width:100%;justify-content:space-between}
body{font-size:15px}
h1{font-size:27px}
.tools,.result,.experiment{padding:17px}
.stat.range{font-size:20px}
.stat i{font-size:14px;margin-inline:5px}
.boundrow b{font-size:13px}
#q{width:100px}
.exact{display:grid;grid-template-columns:1fr;gap:4px}
#B,.exact .mono{font-size:14px}
.eyebrow{letter-spacing:.035em}
.chips button{padding:6px 10px}
}
@media print{
body{font-size:11pt;background:white}
.page{width:100%}
header nav,.chips,.pairtabs,.examples,#double,.nav{display:none}
.calc,.experiment,.exact,.quarter{break-inside:avoid}
.calc,.paircols{display:grid;grid-template-columns:1fr 1.6fr}
.fields{display:block}
input{background:transparent;border:none;padding:0}
}
</style>
</head>
<body>
<div class="page">
<header>
  <div class="brand">
    <svg role="img" aria-label="平行查询" width="33" height="26" viewBox="0 0 33 26" fill="none" stroke="#086351" stroke-width="1.8"><path d="M1 4H25M1 13H25M1 22H25M29 2V24"/><circle cx="9" cy="4" r="3" fill="#f8f8f2"/><circle cx="20" cy="13" r="3" fill="#086351"/><circle cx="14" cy="22" r="3" fill="#f8f8f2"/></svg>
    量子分块搜索 · 第十卷
  </div>
  <nav class="nav" aria-label="文内与本地资料"><a href="#calc">估算节省量</a><a href="#grid">奇偶规律</a><a href="terminal.pdf">论文 PDF</a></nav>
</header>
<main>
<div class="intro">
  <h1>并行分块搜索能省多少轮？</h1>
  <p>在 <span class="math">K</span> 个等长块里找出唯一标记所在的块。固定每轮查询数与块长的比例，随着块数增大，最优算法能把全局搜索的轮数主项往前移多少？</p>
</div>
<noscript>此页需要启用 JavaScript 的现代浏览器。可离线打开，不发送数据。</noscript>
<section class="calc" id="calc" aria-label="轮数节省计算器">
  <div class="tools">
    <div class="fields">
      <label>每轮槽数 m<input id="m" type="text" inputmode="numeric" maxlength="12" autocomplete="off" value="13" aria-describedby="inputhelp error"></label>
      <label>每块地址数 n<input id="n" type="text" inputmode="numeric" maxlength="12" autocomplete="off" value="12" aria-describedby="inputhelp error"></label>
    </div>
    <div class="between"><span id="ratio" aria-live="polite"></span><button id="double" type="button">同时 × 2</button></div>
    <div id="inputhelp" class="note">每轮至多并行查 m 次。两项各填 1 至 1,000,000 的整数，输入后自动更新。</div>
    <p class="warning" role="alert" id="error"></p>
    <div class="examples">
      <p>切换示例 · m / n</p>
      <div class="chips">
        <button data-mn="13,12">13/12</button><button data-mn="26,24">26/24</button><button data-mn="7,5">7/5</button><button data-mn="17,12">17/12</button><button data-mn="10,7">10/7</button><button data-mn="2,1">2/1</button><button data-mn="1,4">1/4</button><button data-mn="2,8">2/8</button>
      </div>
    </div>
    <div class="note">固定任意最坏输入成功率目标 0 &lt; A ≤ 1，包括保证答对。这里比较并行轮数，各轮消耗的查询次数可以不同。</div>
  </div>
  <div class="result">
    <p id="placeholder" hidden>请先填写有效参数。</p>
    <div id="readout" aria-live="polite" aria-atomic="true">
      <div class="eyebrow">取整前节省的轮数 <span class="math">B / (2√ρ)</span></div>
      <div class="stat" id="save"></div>
      <div class="muted">极限增益 <span id="B"></span></div>
      <figure id="spanfigure">
        <div class="boundrow"><div>集中查询的下界<b id="base"></b></div><div>自由末轮上界<b id="cap"></b></div></div>
        <div class="track" aria-hidden="true"><i id="mark"></i></div>
        <figcaption id="legend"></figcaption>
      </figure>
      <h3 id="verdict"></h3>
      <p id="reason"></p>
      <div id="zone" hidden>
        <div class="zrow"><span>整块数 L 与余数 f</span><em id="parts" class="mono"></em></div>
        <div class="zrow"><span>有限步分界 η<sub>L</sub></span><span id="eta" class="mono"></span></div>
        <div class="zrow"><span>一步分界 ξ<sub>L</sub></span><span id="xi" class="mono"></span></div>
      </div>
    </div>
  </div>
</section>
<details>
  <summary>小数轮数、区间和“末段”怎么读？</summary>
  <p>设 ρ = m/n、λ = arcsin √A。随 K 增大，最少轮数为 <span class="math">⌈λ√K / (2√ρ) − B / (2√ρ) + o(1)⌉</span>。本页报告其中被减去的常数。小数体现实数阈值的平移，仍需在括号内计入趋于零的误差，再向上取整。仅凭这个常数无法保证某个具体 K 一定少一轮查询。</p>
  <p>先用全局搜索最快地推进，再用最后若干步调整分配。把这些调整步的起点完全放开，就得到上界。如果某个固定长度下，能接上最快前缀的构造也达到该上界，就称这段长度足够。即使任何固定长度都有损失，增加步数仍可逼近最优增益。</p>
  <p>令 L = ⌊ρ⌋，f = ρ − L，S = L + f²。通用范围为 <span class="math">√(S/ρ) ≤ B ≤ √(1 + 4ρ + 4√S) − 2√ρ</span>。宽槽的两条临界线由 η<sub>L</sub> = √(L(L+1)) − L 和方程 4(2ρf − S)√S + 4ρf² − S = 0 的根 ξ<sub>L</sub> 决定，求根时 ρ = L + f。此处 0 &lt; η<sub>L</sub> &lt; ξ<sub>L</sub> &lt; 1/2。</p>
  <p>分类直接用整数判号。数值用 54 位定点整数区间运算向外舍入。“≈”表示区间的两个端点在所示位数上舍入一致，“至”保留两侧边界。图中位置仅作示意。一般宽槽显示通用范围，13/12 系列使用更紧的证书。窄槽按本卷的单槽、多槽公式分开计算。</p>
</details>
<section class="block" id="grid">
  <div class="eyebrow">固定比例 13 / 12</div>
  <h2>为什么放大两倍能胜过三倍？</h2>
  <p class="standfirst">令每块有 12q 个地址，每轮可查 13q 次。最优末步会用到一种把查询尽量平分给两块的分配。偶数倍恰好平分，奇数倍总差一个位置。前者在极限增益上达到连续分配的最优值。</p>
  <div class="paircols">
    <div class="experiment">
      <div class="between">
        <label>倍数 q<input type="text" inputmode="numeric" autocomplete="off" value="1" id="q" maxlength="9" aria-label="倍数 q，1 至 76923" aria-describedby="qe"></label>
        <button type="button" id="use">代入上方</button>
      </div>
      <div class="pairtabs" aria-label="切换倍数">
        <button data-q="1">1</button><button data-q="2">2</button><button data-q="3">3</button><button data-q="4">4</button><button data-q="5">5</button><button data-q="7">7</button>
      </div>
      <div class="warning" id="qe" role="alert"></div>
      <div class="note">可输入 1 至 76,923。此处单独比较倍数。</div>
      <div id="parityout" aria-live="polite">
        <figure class="bars">
          <div id="pq"></div>
          <div class="bar"><span>块一</span><div class="capacity"><i id="barA"></i></div><b id="amountA"></b></div>
          <div class="bar"><span>块二</span><div class="capacity"><i id="barB"></i></div><b id="amountB"></b></div>
          <figcaption id="allocation"></figcaption>
        </figure>
        <div id="gapbody">
          <div class="note">与连续分配的增益差 B<sub>∞</sub> − B<sub>q</sub></div>
          <p id="gap"></p>
          <p id="comparison"></p>
        </div>
      </div>
    </div>
    <div class="pairs">
      <h3>前两组的严格区间</h3>
      <p class="note">两端都不取等。每项均为极限增益 B，保留 15 位小数。</p>
      <div class="exact"><b>q = 1</b><div class="mono">0.971724333577836<br>0.971724333577837</div></div>
      <div class="exact"><b>q = 2 及所有偶数倍</b><div class="mono">0.971724349937073<br>0.971724349937074</div></div>
      <div class="density">
        <h3>从一倍变两倍，何时真的少一轮？</h3>
        <div class="figure">7.85872 ~ 7.85873</div>
        <p>每十亿个块数 K 对应的长期平均次数。自然密度严格介于 <span class="mono">0.00000000785872</span> 和 <span class="mono">0.00000000785873</span> 之间。</p>
        <p class="note">这是 K 的取值范围趋于无穷时的占比，无法据此预测首例或短区间中的次数。充分大时，差异只可能是零轮或一轮。</p>
      </div>
    </div>
  </div>
  <div class="formula">B₁ &lt; B₃ &lt; B₅ &lt; ⋯ &lt; B<sub>∞</sub> = B₂ = B₄ = B₆ = ⋯</div>
  <details>
    <summary>所有奇数倍的误差界与两组网格的密度公式</summary>
    <p>写 χ(q) = 1/q²（q 为奇数），偶数倍与连续分配取 0。若 χ(a) &gt; χ(b)，则 <span class="math">11 × 10⁻⁹ ≤ (B<sub>b</sub> − B<sub>a</sub>) / (χ(a) − χ(b)) ≤ 22 × 10⁻⁹</span>。特别地，奇数倍满足 <span class="math">B<sub>∞</sub> − B<sub>q</sub> = κ / q² + O(q⁻⁴)</span>，其中 κ 在上述常数区间内。</p>
    <p>取固定倍数 a、b，若 B<sub>b</sub> &gt; B<sub>a</sub>，则 b 比 a 少一轮的自然密度为 <span class="math">(B<sub>b</sub> − B<sub>a</sub>) / (2√(13/12))</span>。两倍与一倍的密度区间使用更高精度的 30 步证书。30 步只用于给出严格的上下界。</p>
  </details>
</section>
<section class="block quarter">
  <div>
    <div class="eyebrow">对照 · 1 / 4</div>
    <h2>比例为四分之一时，每次放大都改善</h2>
    <p>在 n = 4m 这一族，极限增益随 m 严格增加，趋近 √3 − 1。这里 2√ρ = 1，增益的数值恰好等于取整前节省的轮数。</p>
    <p class="note">选择一行，在上方查看计算结果。</p>
  </div>
  <div class="qgrid" aria-label="四分之一比例的示例">
    <button data-mn="1,4">m = 1，n = 4<span class="mono">≈ 0.65470054 ↗</span></button>
    <button data-mn="2,8">m = 2，n = 8<span class="mono">≈ 0.70823096 ↗</span></button>
    <button data-mn="3,12">m = 3，n = 12<span class="mono">≈ 0.71639031 ↗</span></button>
    <button data-mn="4,16">m = 4，n = 16<span class="mono">≈ 0.72038484 ↗</span></button>
  </div>
</section>
</main>
<footer>
 <span>RuoyuLiu · 
  <nav class="nav"><a href="README.md">研究说明</a><a href="terminal.pdf">本卷全文</a><a href="#calc">回到计算器 ↑</a></nav>
</footer>
</div>
<script>
"use strict";
// All arithmetic for the bounds uses integer intervals of width 10^-54 per unit.
// Signed divisions round outwards. Number() is reserved for the drawing and formatting.
const W=10n**54n, zero=[0n,0n], one=[W,W], two=[2n*W,2n*W];
const min=(a,b)=>a<b?a:b, max=(a,b)=>a>b?a:b;
const down=(a,b)=>a/b-(a%b<0n?1n:0n), up=(a,b)=>-down(-a,b);
function isqrt(n){
  if(n<0n)throw Error("sqrt");
  if(n<2n)return n;
  let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)), y=(x+n/x)/2n;
  while(y<x){x=y;y=(x+n/x)/2n}
  return x;
}
function rat(a,b=1n){return [down(a*W,b),up(a*W,b)]}
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[1],a[1]-b[0]];
const low=(a,b)=>[min(a[0],b[0]),min(a[1],b[1])], high=(a,b)=>[max(a[0],b[0]),max(a[1],b[1])];
const absI=a=>[max(0n,max(a[0],-a[1])),max(a[1],-a[0])];
function mul(a,b){
  const p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];
  return [down(p.reduce(min),W),up(p.reduce(max),W)];
}
function div(a,b){
  if(b[0]<=0n)throw Error("denominator");
  return [down(a[0]*W,a[0]<0n?b[0]:b[1]),up(a[1]*W,a[1]<0n?b[1]:b[0])];
}
function sq(a){const v=absI(a);return mul(v,v)}
function root(a){
  if(a[1]<0n)throw Error("domain");
  let b=isqrt(a[1]*W);
  return [isqrt(max(a[0],0n)*W),b+(b*b===a[1]*W?0n:1n)];
}
const norm=(x,y)=>root(add(sq(x),sq(y)));
function decimal(x,d,side=0){
  const step=10n**BigInt(54-d);
  const k=side>0?up(x,step):side<0?down(x,step):down(x+step/2n,step);
  const s=(k<0n?-k:k).toString().padStart(d+1,"0");
  return (k<0n?"−":"")+(d?s.slice(0,-d)+"."+s.slice(-d):s);
}
function exactRange(a,d){return decimal(a[0],d,-1)+" 至 "+decimal(a[1],d,1)}
function rounded(a,d){
  const lo=decimal(a[0],d), hi=decimal(a[1],d);
  return lo===hi?"≈ "+lo:exactRange(a,d);
}
function smallRange(a){
  const digits=max(6,54-a[1].toString().length+6);
  return exactRange(a,min(36,digits));
}
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function frac(a,b){
  const d=gcd(a,b);
  return b===d?String(a/d):String(a/d)+"/"+String(b/d);
}
function signRoot(a,b,d){
  // Sign of a + b sqrt(d), even if d happens to be a square.
  if(!b||!d)return a<0n?-1:a>0n?1:0;
  if(!a||(a>0n)===(b>0n))return b>0n?1:-1;
  const diff=a*a-b*b*d;
  return diff===0n?0:(a>0n)===(diff>0n)?1:-1;
}
function gate(L,t,n){
  const S=L*n*n+t*t, A=L*n*(2n*t-n)+t*t;
  return signRoot(4n*(L*n+t)*t*t-S*n,4n*A,S);
}
function limits(L){
  const eta=sub(root(rat(L*(L+1n))),rat(L));
  const d=10n**25n;
  let lo=0n,hi=d/2n;
  while(hi-lo>1n){
    const k=(hi+lo)/2n;
    if(gate(L,k,d)<0)lo=k;else hi=k;
  }
  return {eta,xi:[rat(lo,d)[0],rat(hi,d)[1]]};
}
function finiteSteps(f,rho,S,J){
  // S= L + f^2, eta < f < xi. A sufficient length from (10).
  const y=mul(two,f), U=mul(sq(y),mul(f,sub(one,f)));
  const den=add(mul(sq(sub(one,y)),S),U);
  const cut=div(sub(S,mul(sq(y),rho)),den);
  const z1=div(mul(mul(two,root(rho)),add(one,div(f,root(S)))),J);
  let deficit=sub(one,z1),k=2;
  while(deficit[1]>W-cut[1]){
    deficit=sq(deficit);
    if(++k>20)return null;
  }
  return k;
}
// Narrow slots: cos(j delta) and sin(j delta) tan(delta/2)
// share exact integer coordinates x/d and y/d.
function narrow(m,n,rho){
  const a=root(rho), e=root(sub(one,rho)), z=div(a,e), q=mul(two,a);
  const base=sub(one,mul(rat(4n),rho)), w=rat(1n,n);
  let x=1n,y=0n,d=1n,best=zero;
  for(let j=0n;j<600n;j++){
    if(m===1n&&2n*x<d)return best;
    if(m===1n||2n*(x-y)<d){
      const b=div(rat(2n*y,d),z),c=absI(rat(2n*x-d,d)),cost=mul(q,rat(j+1n));
      if(m===1n){
        const h=add(b,z);
        const v=high(base,low(one,div(h,mul(e,norm(h,c)))));
        const ev=mul(e,v),s=root(sub(one,sq(ev)));
        const L=add(add(mul(a,add(one,v)),mul(c,s)),mul(b,ev));
        best=high(best,sub(L,cost));
      }else{
        const U=mul(q,root(w)),R=mul(q,root(sub(one,w)));
        const s=high(zero,low(z,div(sub(mul(b,U),mul(c,R)),add(U,c))));
        return sub(add(norm(sub(b,s),c),norm(add(R,s),U)),cost);
      }
    }
    [x,y,d]=[(n-2n*m)*x-2n*(n-m)*y,2n*m*x+(n-2n*m)*y,n*d];
  }
  throw Error("local cutoff");
}
const pair1=[971724333577836n*10n**39n,971724333577837n*10n**39n];
const pair2=[971724349937073n*10n**39n,971724349937074n*10n**39n];
function parity(q){
  const odd=q%2n===1n;
  let gap=zero,B=pair2;
  if(q===1n){
    gap=sub(pair2,pair1);
    B=pair1;
  }else if(odd){
    const d=1000000000n*q*q;
    gap=[rat(11n,d)[0],rat(22n,d)[1]];
    B=sub(pair2,gap);
  }
  const billion=mul(div(gap,mul(two,root(rat(13n,12n)))),rat(1000000000n));
  return {B,gap,billion,odd};
}
function solve(m,n){
  if(m<1n||n<1n||m>1000000n||n>1000000n)throw Error("range");
  const L=m/n,t=m%n,f=rat(t,n),rho=rat(m,n),S=rat(L*n*n+t*t,n*n);
  const q=mul(two,root(rho)), C=root(div(S,rho));
  const J=root(add(one,mul(rat(4n),add(rho,root(S)))));
  const U=sub(J,q);
  let B=U,mode="integer",steps=0,thresholds=null,special=null;
  if(t!==0n){
    if(!L){
      mode=8n*m<n?"below":(4n*m-n)**2n<n+8n*m?"above":"one";
      B=narrow(m,n,rho);
      steps=mode==="one"?1:null;
    }else{
      thresholds=limits(L);
      if(gate(L,t,n)>=0){mode="one";steps=1}
      else{
        mode=L*n*(2n*t-n)+t*t<0n?"strict":"finite";
        steps=mode==="finite"?finiteSteps(f,rho,S,J):null;
        B=[C[0],U[1]];
        if(12n*m===13n*n){
          special=n/12n;
          B=parity(special).B;
        }
      }
    }
  }
  return {m,n,L,t,f,rho,C,U,B,steps,mode,thresholds,special,save:div(B,q),base:div(C,q),cap:div(U,q)};
}
const el=id=>document.getElementById(id);
const put=(id,v)=>{el(id).textContent=v};
const all=s=>document.querySelectorAll(s);
function read(id,bound){
  const val=el(id).value.trim();
  const n=/^[0-9]{1,12}$/.test(val)?BigInt(val):0n;
  const ok=n>0n&&n<=bound;
  el(id).setAttribute("aria-invalid",String(!ok));
  return ok?n:null;
}
function draw(){
  const m=read("m",1000000n), n=read("n",1000000n),valid=!!(m&&n);
  el("placeholder").hidden=valid;
  el("readout").hidden=!valid;
  el("double").disabled=!valid||max(m,n)>500000n;
  put("error",valid?"":"请填写 1 至 1,000,000 的正整数。");
  put("ratio",valid?"ρ = "+frac(m,n):"ρ = —");
  all("[data-mn]").forEach(b=>b.setAttribute("aria-pressed",String(valid&&b.dataset.mn===m+","+n)));
  if(!valid)return;
  const out=solve(m,n);
  const {L,t,B,save,mode,special,steps,thresholds,base,cap}=out;
  const general=(mode==="finite"||mode==="strict")&&!special;
  const btxt=general?exactRange(B,10):rounded(B,special?15:11);
  const stxt=general?exactRange(save,10):rounded(save,special?10:9);
  const pieces=stxt.split(" 至 ");
  const stat=el("save");
  stat.className=pieces.length===2?"stat range":"stat";
  stat.innerHTML=pieces.map(s=>"<span>"+s+"</span>").join("<i>至</i>")+"<i>轮</i>";
  put("B","B "+btxt);
  el("spanfigure").hidden=mode==="integer";
  put("base",decimal(base[0],9,-1));
  put("cap",decimal(cap[1],9,1));
  if(mode!=="integer"){
    const width=cap[1]-base[0];
    const pct=x=>Math.max(0,Math.min(100,Number((x-base[0])*1000000n/width)/10000));
    const a=pct(save[0]),b=pct(save[1]);
    const line=el("mark");
    line.className=general?"span":"point";
    line.style.left=(general?a:(a+b)/2)+"%";
    line.style.width=(b-a)+"%";
    put("legend",general?"绿色线段为通用范围。两个端点均非最优值。":"圆点为本组估计，两端为通用界，单位为轮。");
  }
  let title="",why="";
  if(mode==="integer"){
    title="整块比例 · 全局搜索就够了";
    why="每轮可以完整覆盖 "+L+" 块。极限增益 B = 1，无需额外的末段调整。";
  }else if(!L){
    title=(m===1n?"单槽":"窄槽")+" · "+(mode==="one"?"自由末轮上界可达":"按窄槽公式求值");
    why=mode==="one"?"最快前缀可以直接接上最优末轮，一步就能取到上界。":"自由末轮所需的块内占比"+(mode==="below"?"低于":"高于")+"最快前缀可提供的范围。上方已用"+(m===1n?"单槽的过渡与旋转":"多槽的末段")+"公式计算。";
  }else if(mode==="one"){
    title="只需调整最后一步";
    why="f > ξ。最快前缀能够接上自由末轮的最佳起点，因而上界等于最优增益。";
  }else if(mode==="finite"){
    title=steps===2?"恰好需要两步调整":"有限步可以取等";
    why="η < f < ξ。自由末轮上界严格偏高。"+(steps===2?"两步末段即可让可达值与两步上界相等。":steps?"至少两步、至多 "+steps+" 步可让两界相等，尚未据此确定最短长度。":"至少两步可使两界相等。")+"此处只给出通用轮数范围。";
  }else{
    title="固定任意步数，仍有严格差距";
    why="0 < f < η。最快前缀接上任意固定长度的末段，所得增益都严格低于 B。随着末段增长，可达值和自由上界逐渐靠拢。";
    if(special)why+="本组 q = "+special+"，显示值采用下方奇偶规律和证书区间。";
  }
  put("verdict",title);
  put("reason",why);
  el("zone").hidden=!thresholds;
  if(thresholds){
    put("parts",L+"  ·  "+frac(t,n));
    put("eta",rounded(thresholds.eta,15));
    put("xi",rounded(thresholds.xi,15));
  }
  if(special){el("q").value=String(special);drawParity()}
}
function setExample(m,n,scroll=false){
  el("m").value=String(m);
  el("n").value=String(n);
  draw();
  if(scroll)el("calc").scrollIntoView({block:"start"});
}
function drawParity(){
  const q=read("q",76923n);
  el("use").disabled=!q;
  el("parityout").hidden=!q;
  put("qe",q?"":"请输入有效的整数倍数。");
  all("[data-q]").forEach(b=>b.setAttribute("aria-pressed",String(!!q&&b.dataset.q===String(q))));
  if(!q)return;
  const n=q*12n,m=q*13n,a=m/2n,b=m-a;
  const {gap,odd,billion}=parity(q);
  put("pq","每块 "+n+" 个地址，两块分配 "+m+" 次查询");
  put("amountA",a+" / "+n);
  put("amountB",b+" / "+n);
  el("barA").style.width=Number(100000n*a/n)/1000+"%";
  el("barB").style.width=Number(100000n*b/n)/1000+"%";
  all(".capacity").forEach(e=>e.style.setProperty("--lines",n<=60n?
    "repeating-linear-gradient(to right,transparent 0 calc("+100/Number(n)+"% - 1px),#f5f7ef "+ "calc("+100/Number(n)+"% - 1px) "+100/Number(n)+"%)":"none"));
  put("allocation",(odd?"奇数倍，两块相差一个位置。":"偶数倍，两块恰好平分。")+"图中只画出末步使用的其中一种分配。");
  put("gap",odd?smallRange(gap):"0");
  put("comparison",odd?"若把这组再翻倍，少一轮的自然密度乘以十亿，介于 "+smallRange(billion)+" 之间。":"增益与所有偶数倍相同。再翻倍也不改变轮数的常数项，具体块数仍可能受取整影响。");
}
["n","m"].forEach(id=>el(id).addEventListener("input",draw));
el("q").addEventListener("input",drawParity);
el("double").addEventListener("click",()=>{
  if(!el("double").disabled)setExample(BigInt(el("m").value)*2n,BigInt(el("n").value)*2n);
});
all("[data-mn]").forEach(b=>b.addEventListener("click",()=>setExample(...b.dataset.mn.split(","),!!b.closest(".qgrid"))));
all("[data-q]").forEach(b=>b.addEventListener("click",()=>{el("q").value=b.dataset.q;drawParity()}));
el("use").addEventListener("click",()=>{
  const q=read("q",76923n);
  if(q)setExample(13n*q,12n*q,true);
});
draw();
</script>
</body>
</html>
"""


class Scan(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.q, self.mn, self.labels = [], [], [], []
        self.external = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.append(attrs["id"])
        if "data-mn" in attrs:
            self.mn.append(attrs["data-mn"])
        if "data-q" in attrs:
            self.q.append(attrs["data-q"])
        if "for" in attrs:
            self.labels.append(attrs["for"])
        for name in ("src", "srcset", "href", "action"):
            value = attrs.get(name, "")
            if value and not (value.startswith("#") or value in ("terminal.pdf", "README.md")):
                self.external.append(value)


# This runs the real script including event listeners, without loading or sending a page.
MOCK = r"""
const check=require("node:assert/strict");
const testdata=JSON.parse(require("node:fs").readFileSync(0,"utf8"));
function stub(){
  const e={style:{setProperty(k,v){this[k]=v}},dataset:{},value:"",
    setAttribute(k,v){this[k]=v},addEventListener(k,f){this[k]=f},
    closest(){return null},scrollIntoView(){}};
  return e;
}
const elements=Object.fromEntries(testdata.ids.map(id=>[id,stub()]));
elements.m.value="13";elements.n.value="12";elements.q.value="1";
const sets={
  "[data-mn]":testdata.mn.map(mn=>({...stub(),dataset:{mn}})),
  "[data-q]":testdata.q.map(q=>({...stub(),dataset:{q}})),
  ".capacity":[stub(),stub()]
};
const document={
  getElementById(id){check.ok(elements[id],id);return elements[id]},
  querySelectorAll(s){check.ok(sets[s],s);return sets[s]}
};
"""

JS_CHECK = r"""
check.match(el("B").textContent,/971724333577836/);
el("double").click();
check.equal(el("q").value,"2");
check.equal(el("gap").textContent,"0");
check.match(el("B").textContent,/971724349937073/);
for(const c of sets["[data-mn]"]){
  c.click();
  check.equal(c.dataset.mn,el("m").value+","+el("n").value);
  check.ok(!el("readout").hidden && !el("error").textContent);
}
for(const c of sets["[data-q]"]){
  c.click();el("use").click();
  check.equal(el("m").value,String(13*Number(c.dataset.q)));
  check.equal(el("n").value,String(12*Number(c.dataset.q)));
}
for(const bad of ["","0","-1","1.2","1e3","1000001","<b>"]){
  el("m").value=bad;el("m").input();
  check.ok(el("readout").hidden&&el("double").disabled);
  el("q").value=bad;el("q").input();
  check.ok(el("parityout").hidden&&el("use").disabled);
}
setExample(1n,1000000n);
check.ok(el("double").disabled&&!el("readout").hidden);
el("q").value="76923";el("q").input();el("use").click();
check.equal(el("m").value,"999999");
check.equal(el("n").value,"923076");
check.ok(el("double").disabled&&!el("parityout").hidden);
check.match(el("gap").textContent,/0000000000000000018/);
for(const q of [1n,2n,3n,4n,5n,101n,999n,76923n]){
  const p=parity(q);
  if(q%2n===0n){
    check.deepEqual(p.B,pair2);check.equal(p.gap[1],0n);
  }else{
    check.ok(p.gap[0]>0n&&p.gap[1]>p.gap[0]);
    if(q>1n){
      check.equal(p.gap[0],11n*W/(1000000000n*q*q));
      check.equal(p.gap[1],up(22n*W,1000000000n*q*q));
    }
  }
}
const result=[];
for(const [a,b] of testdata.cases){
  const x=solve(BigInt(a),BigInt(b));
  check.ok(x.save[0]>0n&&x.B[0]<=x.B[1]&&x.save[0]<=x.save[1]);
  check.ok(x.B[0]<=x.U[1]&&x.C[0]<=x.B[1]);
  if(x.thresholds){
    const {eta,xi}=x.thresholds;
    check.ok(eta[1]<xi[0]);
    if(x.mode==="strict")check.ok(x.f[1]<eta[0]);
    if(x.mode==="finite")check.ok(x.f[0]>eta[1]&&x.f[1]<xi[0]&&x.steps>=2);
    if(x.mode==="one")check.ok(x.f[0]>xi[1]);
  }
  result.push([x.mode,x.steps,...[...x.B,...x.save,...x.C,...x.U].map(v=>v.toString())]);
}
process.stdout.write(JSON.stringify(result));
"""


def check():
    from verify_terminal_one import mode, upper_steps, bracket
    from verify_terminal_narrow import gain
    from verify_terminal_pair import certify_pairs, U as pair_scale

    page = TARGET.read_text(encoding="utf-8")
    assert page == PAGE
    scan = Scan()
    scan.feed(page)
    assert not scan.external and len(scan.ids) == len(set(scan.ids))
    assert set(scan.labels) <= set(scan.ids)
    assert not any(t in page.lower() for t in ("https:", "http:", "fetch(", "@import", "xmlhttprequest"))
    script = page.split("<script>", 1)[1].split("</script>", 1)[0]
    assert shutil.which("node"), "Node 18+ is needed only for cross-checks"
    # Exact classification, including both sides of the two breakpoints.
    cases = {(m, n) for n in range(1, 41) for m in range(1, n+1)}
    cases.update((n*L+r, n) for L in (1, 2, 3, 10, 100)
                 for n in range(2, 30) for r in range(1, n))
    for L in (1, 2, 7, 30, 1000):
        d = 5 if L < 8 else (4 if L < 100 else 2)
        for root in bracket(L, d):
            n = 10**d
            cases.update((L*n+int(root)+step, n) for step in (0, 1))
    cases.update((13*q, 12*q) for q in (1, 2, 3, 4, 5, 7, 1000, 76923))
    cases.update(((1, 1000000), (2, 1000000), (999999, 1000000), (1000000, 1),
                  (999999, 2), (99, 70), (577, 408), (3363, 2378), (19601, 13860)))
    cases = sorted(cases)
    d = dict(ids=scan.ids, q=scan.q, mn=scan.mn, cases=cases)
    # Feed the script through stdin to avoid platform limits on command-line size.
    source = MOCK.replace('require("node:fs").readFileSync(0,"utf8")',
                          json.dumps(json.dumps(d))) + script + JS_CHECK
    output = subprocess.run(["node", "-"], input=source, text=True, encoding="utf-8",
                            stdout=subprocess.PIPE, check=True, timeout=60)
    result = json.loads(output.stdout)
    assert len(result) == len(cases)
    cert = certify_pairs()
    modes = {}
    with localcontext() as c:
        c.prec = 90
        scale = Decimal(10)**54
        for (m, n), row in zip(cases, result):
            key, steps = row[:2]
            modes[key] = modes.get(key, 0)+1
            assert key == mode(m, n), (m, n, key, mode(m, n))
            if key == "finite":
                assert 2 <= steps <= upper_steps(m, n)
            l, h, sl, sh, cl, ch, ul, uh = [Decimal(a)/scale for a in row[2:]]
            L, t = divmod(m, n)
            r = Decimal(m)/n
            S = Decimal(L)+(Decimal(t)/n)**2
            v = 2*r.sqrt()
            C = (S/r).sqrt()
            U = (1+4*r+4*S.sqrt()).sqrt()-v
            eps = Decimal("1e-81")
            assert cl-eps <= C <= ch+eps and ch-cl < Decimal("1e-40")
            assert ul-eps <= U <= uh+eps and uh-ul < Decimal("1e-40")
            assert sl-eps <= l/v <= h/v <= sh+eps
            if key in ("integer", "one"):
                assert h-l < Decimal("1e-38") and l-eps <= U <= h+eps
            elif m > n and m*12 != n*13:
                assert l == cl and h == uh
            if m < n:
                assert h-l < Decimal("1e-36")
                if n < 1000:
                    # Independent trigonometric screen, not a proof by doubles.
                    assert math.isclose(float(l), gain(n, m)[0], abs_tol=1e-11, rel_tol=0)
            if (m, n) in ((13, 12), (26, 24)):
                interval = cert[m//13-1]
                assert l < Decimal(interval.lo)/pair_scale <= Decimal(interval.hi)/pair_scale < h
    assert set(modes) == {"one", "integer", "strict", "finite", "above", "below"}
    assert "0.00000000785872" in page and "0.00000000785873" in page
    for i, txt in enumerate(("0.65470054", "0.70823096", "0.71639031", "0.72038484"), 1):
        assert format(gain(4*i, i)[0], ".8f") == txt and txt in page
    print("PASS", len(cases), "inputs", modes)
    print("PASS controls, invalid inputs, pair certificates, outward bounds, standalone HTML")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--write", action="store_true")
    action.add_argument("--build-only", action="store_true")
    args = parser.parse_args()
    if args.write or args.build_only:
        TARGET.write_bytes(PAGE.encode("utf-8"))
    if not args.build_only:
        if not __debug__:
            raise SystemExit("Keep assertions enabled.")
        check()
