"""Build a stand-alone Chinese viewer of the verified finite grid.

Run python make_explorer.py to build or python make_explorer.py --check to
verify the output byte for byte. Only grouping.csv and the stdlib are needed.
The generator checks the grid and presentation invariants. compare_group.py
is the independent step that computes the exact thresholds.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE / "grouping.csv"
OUTPUT = HERE / "explorer.html"
FIELDS = "K b n m target type parallel fixed_group".split()
BLOCKS = (3, 4, 5, 6, 7, 8, 11, 16, 32)
TARGETS = {"9/10": 90, "1": 100}
LENGTHS = range(2, 1025)


def read_grid():
    rows = {}
    with INPUT.open("r", encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)
        if reader.fieldnames != FIELDS:
            raise ValueError("Unexpected grouping.csv header")
        for row in reader:
            k, b, n, m, free, fixed = (
                int(row[col]) for col in ("K", "b", "n", "m", "parallel", "fixed_group")
            )
            target = TARGETS[row["target"]]
            key = k, target, b
            group = "development" if k in (3, 4, 8, 16) else "check"
            if (None in row or k not in BLOCKS or b not in LENGTHS or key in rows
                    or n != k * b or m != k or row["type"] != group
                    or free < 1 or fixed - free not in (0, 1)):
                raise ValueError("Invalid or duplicate row at line %d" % reader.line_num)
            rows[key] = free, fixed

    if len(rows) != len(BLOCKS) * len(TARGETS) * len(LENGTHS):
        raise ValueError("Incomplete grid")
    for k in BLOCKS:
        for b in LENGTHS:
            if any(x > y for x, y in zip(rows[k, 90, b], rows[k, 100, b])):
                raise ValueError("Inconsistent targets for K=%d, b=%d" % (k, b))
    cases = sorted((k, b, p, u, v) for (k, p, b), (u, v) in rows.items() if u < v)
    if len(cases) != 7:
        raise ValueError("Expected the seven one-round differences from the study")
    data = {k: {p: [rows[k, p, b] for b in LENGTHS] for p in TARGETS.values()}
            for k in BLOCKS}
    return data, cases, len(rows)


def render():
    data, cases, count = read_grid()
    options = "".join("<option>%d</option>" % k for k in BLOCKS)
    buttons = []
    for k, b, p, u, v in cases:
        buttons.append(
            f'<button class="case" data-k="{k}" data-b="{b}" data-p="{p}" '
            f'aria-label="{k} 块，有效块长 {b}，目标 {p}%，跨块 {u} 轮，固定分组 {v} 轮">'
            f'<span>{k}</span><span>{b}</span><span>{p}%</span>'
            f'<strong>{u}</strong><strong>{v}</strong></button>'
        )
    html = (PAGE.replace("@@ROWS@@", "\n".join(buttons))
            .replace("@@OPTIONS@@", options)
            .replace("@@COUNT@@", format(count, ","))
            .replace("@@TIES@@", format(count - len(cases), ","))
            .replace("@@DATA@@", json.dumps(data, separators=(",", ":"))))
    return html.encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare without writing")
    args = parser.parse_args()
    payload = render()
    if args.check:
        if not OUTPUT.is_file() or OUTPUT.read_bytes() != payload:
            raise SystemExit("Missing or outdated explorer.html. Run python make_explorer.py")
    else:
        OUTPUT.write_bytes(payload)
    print("Verified" if args.check else "Wrote", OUTPUT.name,
          len(payload), "bytes, SHA256", hashlib.sha256(payload).hexdigest())


PAGE = r"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>量子分块搜索 · 最少并行查询轮数</title>
<style>
:root {
  --ink:#172b36; --muted:#506470; --light:#e0e7e6; --line:#c6d3d3;
  --teal:#006a60; --mint:#e1f3ec; --ochre:#a34911; --gold:#c65b18;
  --mono:Consolas,"SFMono-Regular","Liberation Mono",monospace;
}
* {box-sizing:border-box}
body {margin:0; background:#f3f6f5; color:var(--ink);
  font:15px/1.55 system-ui,"PingFang SC","Microsoft YaHei",sans-serif;
  font-variant-numeric:tabular-nums}
main {width:min(1152px,93%); margin:auto; padding:26px 0}
h1,h2,p,fieldset {margin:0}
h1 {font-size:clamp(26px,3.1vw,40px); line-height:1.26; margin:22px 0 10px; letter-spacing:.015em}
h2 {font-size:19px; font-weight:650}
small {font-size:13px; color:var(--muted)}
.top,.row {display:flex; align-items:center; justify-content:space-between; gap:12px}
.top {border-bottom:1px solid var(--line); padding-bottom:14px; font-size:13px}
.brand {display:flex; align-items:center; font-weight:650; letter-spacing:.08em; gap:10px}
.mark {width:21px; height:21px; display:grid; grid-template-columns:repeat(3,1fr); gap:3px}
.mark i {background:var(--teal); border-radius:1px}
.mark i:nth-child(3n+2) {background:#8ebeb5}
.mark i:nth-child(6) {background:var(--gold)}
.lead {color:var(--muted); font-size:16px}
.lead b {color:var(--teal); white-space:nowrap}
.layout {margin:24px 0 18px; display:grid; grid-template-columns:1.84fr 1fr; gap:18px; align-items:start}
.panel {border:1px solid var(--light); background:white; border-radius:12px; padding:24px; min-width:0}
button,select,input {color:inherit; font:inherit; font-variant-numeric:tabular-nums}
button,select,input[type=range],.tabs label {cursor:pointer}
button {border:none; background:none; padding:0}
:focus-visible {outline:3px solid #106bbf; outline-offset:2px; position:relative; z-index:2}
.controls {display:grid; grid-template-columns:1fr 1.4fr 1.15fr; gap:20px; align-items:end}
.control,fieldset {padding:0; min-width:0; border:none}
legend,.control>label {display:block; font-weight:600; font-size:14px; padding:0; margin-bottom:7px}
select,.step,.tabs {border:1px solid var(--line); border-radius:7px; height:43px; width:100%; background:white}
select {padding:0 10px; font-size:17px; font-weight:600}
.step,.tabs {display:flex; align-items:stretch; text-align:center}
.step button {flex:0 0 38px; font-size:21px; color:var(--teal); border-radius:6px}
.step button:hover:not(:disabled),.case:hover,.column:hover,.tabs label:hover {background:#eff5f4}
.step button:disabled {opacity:.3; cursor:default}
#b {border:none; padding:0; min-width:0; width:100%; text-align:center;
  font-size:17px; font-weight:600; appearance:textfield; -moz-appearance:textfield}
#b::-webkit-inner-spin-button,#b::-webkit-outer-spin-button {appearance:none; margin:0}
#b:invalid {outline-color:#a73c21; color:#a73c21}
.tabs {padding:3px; gap:2px}
.tabs label {flex:1; position:relative; border-radius:4px; font-size:15px; font-weight:600}
.tabs input {position:absolute; opacity:0; width:1px; height:1px}
.tabs span {display:grid; height:100%; place-items:center; border-radius:4px}
.tabs input:checked+span {background:var(--teal); color:white}
.tabs input:focus-visible+span {outline:3px solid #106bbf; outline-offset:3px}
.range {display:flex; align-items:center; gap:10px; margin:10px 0; color:var(--muted); font:13px var(--mono)}
#range {margin:0; width:100%; height:24px; accent-color:var(--teal); min-width:0}
#error {font-size:14px; color:#963611; margin:6px 0}
.facts {display:flex; gap:5px 22px; flex-wrap:wrap; font-size:13px; color:var(--muted)}
.facts span {white-space:nowrap}
.facts b {font:600 15px var(--mono); color:var(--ink)}
#answers {border-block:1px solid var(--light); margin:20px 0; padding:18px 0 20px}
#summary {font-size:14px; color:var(--muted)}
#summary.saved {color:var(--teal); font-weight:650}
.values {display:grid; grid-template-columns:1fr 1fr; margin-top:15px}
.values>div {display:flex; flex-wrap:wrap; gap:8px 22px; align-items:center; justify-content:space-evenly}
.values>div+div {border-left:1px solid var(--light)}
.values label {display:flex; align-items:center; font-size:15px; gap:8px; font-weight:600}
.values p {display:flex; align-items:baseline; gap:6px; color:var(--muted); font-size:14px}
output {font:600 52px/1 var(--mono); letter-spacing:-.045em}
.free,.case strong:nth-child(4) {color:var(--teal)}
.fixed,.case strong:nth-child(5) {color:var(--ochre)}
.dot,.diamond {display:inline-block; width:10px; height:10px; background:var(--teal); border-radius:50%}
.diamond {width:9px; height:9px; background:var(--gold); border-radius:1px; transform:rotate(45deg)}
.chartHead {font-size:14px}
#plot {position:relative; margin:14px 0 0 32px; height:163px; display:flex}
.line {position:absolute; left:0; right:0; border-top:1px dashed var(--light); pointer-events:none}
.line span {position:absolute; right:calc(100% + 8px); transform:translateY(-50%); font:12px var(--mono); color:var(--muted)}
#axis {position:absolute; top:9px; bottom:36px; left:0; right:0}
.column {position:relative; flex:1; border-radius:5px; height:100%; min-width:0}
.column[aria-pressed=true] {background:rgba(2,143,115,.105)}
.track {position:absolute; inset:9px 0 36px}
.track i {position:absolute; left:50%; margin-top:-5px}
.track .dot {margin-left:-11px}
.track .diamond {margin-left:2px}
.tick {position:absolute; bottom:4px; left:0; right:0; font:13px var(--mono); color:var(--muted)}
.column[aria-pressed=true] .tick {font-weight:bold; color:var(--teal)}
#preview {display:block; min-height:20px; text-align:center; margin-top:10px; font-size:13px; color:var(--muted)}
aside p {margin-top:4px; color:var(--muted); font-size:14px}
.gridHead,.case {display:grid; grid-template-columns:.65fr .9fr 1fr .94fr 1.1fr;
  text-align:center; align-items:center; width:100%; border-bottom:1px solid var(--light)}
.gridHead {margin-top:14px; min-height:32px; font-size:13px; color:var(--muted)}
.case {font:16px/1.4 var(--mono); min-height:49px}
.case[aria-pressed=true] {background:var(--mint); box-shadow:inset 3px 0 var(--teal)}
aside .note {font-size:13px; margin-top:16px; line-height:1.75}
.about {display:grid; gap:18px; grid-template-columns:1fr 1fr 1fr; font-size:14px; color:var(--muted)}
.about b {display:block; font-size:14px; color:var(--ink); margin-bottom:4px}
footer {margin-top:20px; padding-top:14px; border-top:1px solid var(--line);
  color:var(--muted); display:flex; justify-content:space-between; flex-wrap:wrap; gap:6px; font-size:13px}
code {font-family:var(--mono)}
@media(max-width:1010px) {
  .layout {grid-template-columns:1.65fr 1fr; gap:13px}
  .panel {padding:19px}
  .controls {gap:12px}
  .step button {flex-basis:33px}
}
@media(max-width:860px) {
  main {width:min(93%,700px)}
  .layout,.about {grid-template-columns:1fr}
  #query {scroll-margin-top:8px}
  .case {min-height:44px}
  .about {gap:12px}
  .about b {display:inline; margin-right:.65em}
}
@media(max-width:540px) {
  main {padding-top:18px}
  .panel {padding:15px}
  .top,.top small {font-size:12px}
  .top {padding-bottom:10px}
  .brand {gap:6px}
  h1 {margin:16px 0 8px}
  .lead {font-size:14px}
  .layout {margin-top:17px}
  .controls {grid-template-columns:1fr 1.65fr; gap:11px 16px}
  .controls fieldset {grid-column:1/-1; display:flex; align-items:center; gap:12px}
  .controls legend {float:left; margin:0; line-height:40px}
  .tabs {flex:1}
  .step button {flex-basis:38px}
  .facts {gap:4px 14px; font-size:12px}
  #answers {margin:14px 0; padding:14px 0}
  h2 {font-size:17px}
  #summary,.chartHead small {font-size:12px}
  .values {margin-top:12px}
  .values>div {flex-direction:column; gap:6px}
  .values label {font-size:14px}
  output {font-size:42px}
  #plot {height:147px; margin-left:28px}
  .tick {font-size:12px}
  #preview {font-size:12px}
}
@media print {
  body {background:white; print-color-adjust:exact; -webkit-print-color-adjust:exact}
  main {width:100%; padding:0}
  .panel {padding:12px}
  .layout {grid-template-columns:1.65fr 1fr}
  .range,.step button,.chartHead small {display:none}
  .case {min-height:32px}
  .facts {margin-top:12px}
  .controls {gap:8px}
  .about {display:block}
}
</style>
</head>
<body>
<main>
<header>
  <div class="top">
    <span class="brand"><span class="mark" aria-hidden="true"><i></i><i></i><i></i><i></i><i></i><i></i><i></i><i></i><i></i></span>量子分块搜索</span>
    <small>本地研究稿 · 尚未同行评议</small>
  </div>
  <h1>跨块并行能省几轮查询？</h1>
  <p class="lead">在已枚举的 @@COUNT@@ 组参数中，与固定分组相比，跨块并行有 <b>7 组少用 1 轮</b>，其余 @@TIES@@ 组轮数相同。</p>
</header>
<noscript>请在浏览器中启用 JavaScript。数据已内嵌，可完全离线查询。</noscript>
<div class="layout">
  <section id="query" class="panel" aria-label="选择查询参数">
    <div class="controls">
      <div class="control"><label for="k">块数 K</label><select id="k">@@OPTIONS@@</select></div>
      <div class="control">
        <label for="b">有效块长 b</label>
        <div class="step">
          <button id="prev" aria-label="有效块长减一">−</button>
          <input id="b" type="number" inputmode="numeric" min="2" max="1024" step="1" required aria-describedby="error">
          <button id="next" aria-label="有效块长加一">+</button>
        </div>
      </div>
      <fieldset><legend>目标成功率</legend>
        <div class="tabs">
          <label><input type="radio" name="p" value="90"><span>90%</span></label>
          <label><input type="radio" name="p" value="100"><span>100%</span></label>
        </div>
      </fieldset>
    </div>
    <div class="range">
      <span>b</span><span>2</span><input type="range" id="range" min="2" max="1024" step="1" aria-label="拖动选择有效块长 b"><span>1024</span>
    </div>
    <p id="error" role="alert" hidden>请输入 2 至 1024 之间的整数。</p>
    <div id="results">
      <div class="facts">
        <span>每轮槽数 m = K = <b id="m"></b></span>
        <span>每块地址数 n = Kb = <b id="n"></b></span>
        <span>总地址数 N = Kn = <b id="N"></b></span>
      </div>
      <div id="answers" aria-live="polite" aria-atomic="true">
        <div class="row"><h2>达标所需最少轮数</h2><span id="summary"></span></div>
        <div class="values">
          <div><label for="free"><i class="dot"></i>跨块并行</label><p><output id="free" class="free"></output>轮</p></div>
          <div><label for="fixed"><i class="diamond"></i>固定分组</label><p><output id="fixed" class="fixed"></output>轮</p></div>
        </div>
      </div>
      <div class="row chartHead">
        <strong>邻近块长的轮数</strong><small>点选图中任一列切换 b</small>
      </div>
      <div id="plot" role="group" aria-label="按有效块长比较最少轮数，圆点为跨块并行，菱形为固定分组"></div>
      <div id="preview"></div>
    </div>
  </section>
  <aside class="panel">
    <h2>少用一轮的 7 个案例</h2>
    <p>选择一行查看该组参数和附近的结果。</p>
    <div class="gridHead" aria-hidden="true">
      <span>K</span><span>b</span><span>目标</span><span>跨块</span><span>固定</span>
    </div>
    <div id="cases">
@@ROWS@@
    </div>
    <p class="note">仅枚举 K 为 3、4、5、6、7、8、11、16、32，b 为 2 至 1024 的整数，目标为 90% 或 100% 的情形。案例占比不能用来估计其他参数下省一轮的概率。</p>
  </aside>
</div>
<section class="about" aria-label="模型与数据范围">
  <p><b>搜索任务</b>在 K 个等长块中，只有一个地址被标记。算法要找出它所在的块，对每个可能的标记位置都要达到目标成功率。</p>
  <p><b><i class="dot"></i> 跨块并行</b>每轮可对标记位同时作至多 m 次量子查询，查询地址可以分布在多个块中。这里固定 m = K。</p>
  <p><b><i class="diamond"></i> 固定分组</b>每块预先分成 b 组，每组 m 个地址。每轮可作一次量子查询，判断某组是否含有标记，允许对组作叠加查询。</p>
</section>
<footer><span>数据来自 <code>grouping.csv</code> · @@COUNT@@ 条记录已内嵌</span><span>轮数按精确不等式判定 · 仅限已枚举范围</span></footer>
</main>
<script id="data" type="application/json">@@DATA@@</script>
<script>
"use strict";
const el = id => document.getElementById(id);
const grid = JSON.parse(el("data").textContent);
const cases = Array.from(document.querySelectorAll(".case"));
const radios = Array.from(document.querySelectorAll("input[name=p]"));
const lengthField = el("b");
const plot = el("plot");
const min = Number(lengthField.min), max = Number(lengthField.max);
const fmt = value => value.toLocaleString("en-US");
const clamp = (x, lo, hi) => Math.max(lo, Math.min(hi, x));
const read = () => ({
  k: Number(el("k").value), b: lengthField.valueAsNumber,
  p: Number(radios.find(input => input.checked).value)
});
const pair = (state, b = state.b) => grid[state.k][state.p][b - min];

function describe(state, b) {
  const [u,v] = pair(state,b);
  return "b = " + b + "　跨块 " + u + " 轮　固定 " + v + " 轮";
}

function chart(state) {
  const width = plot.clientWidth;
  const count = width >= 500 ? 11 : width >= 305 ? 7 : 5;
  const start = clamp(state.b - Math.floor(count/2), min, max-count+1);
  const points = Array.from({length:count}, (_,i) => start+i);
  const rounds = points.flatMap(b => pair(state,b));
  const lo = Math.max(0, Math.min(...rounds)-1);
  const hi = Math.max(...rounds)+1;
  const step = Math.ceil((hi-lo)/5);
  const top = lo + step*Math.ceil((hi-lo)/step);
  const y = round => 100*(top-round)/(top-lo) + "%";
  const axis = document.createElement("div");
  axis.id = "axis";
  axis.setAttribute("aria-hidden","true");
  for (let r=lo; r<=top; r+=step) {
    const line = document.createElement("div");
    line.className = "line";
    line.style.top = y(r);
    const label = document.createElement("span");
    label.textContent = r;
    line.append(label);
    axis.append(line);
  }
  const columns = points.map(b => {
    const [u,v] = pair(state,b);
    const button = document.createElement("button");
    button.className = "column";
    button.dataset.b = b;
    button.setAttribute("aria-label", describe(state,b));
    button.setAttribute("aria-pressed", b === state.b);
    button.innerHTML = '<span class="track"><i class="dot"></i><i class="diamond"></i></span><span class="tick"></span>';
    button.querySelector(".dot").style.top = y(u);
    button.querySelector(".diamond").style.top = y(v);
    button.querySelector(".tick").textContent = b;
    const preview = () => { el("preview").textContent = (b === state.b ? "" : "预览　") + describe(state,b); };
    const reset = () => { el("preview").textContent = describe(state,state.b); };
    button.addEventListener("pointermove", preview);
    button.addEventListener("pointerleave", reset);
    button.addEventListener("focus", preview);
    button.addEventListener("blur", reset);
    button.addEventListener("click", event => {
      const keyboard = event.detail === 0;
      setLength(b);
      if (keyboard) plot.querySelector('[aria-pressed="true"]').focus({preventScroll:true});
    });
    return button;
  });
  plot.replaceChildren(axis,...columns);
  el("preview").textContent = describe(state,state.b);
}

function render() {
  const state = read();
  const {k,b,p} = state;
  const ok = lengthField.validity.valid && Number.isInteger(b) && b>=min && b<=max;
  el("error").hidden = ok;
  el("results").hidden = !ok;
  lengthField.setAttribute("aria-invalid", !ok);
  el("prev").disabled = !ok || b === min;
  el("next").disabled = !ok || b === max;
  for (const row of cases) {
    const match = ok && Number(row.dataset.k) === k && Number(row.dataset.b) === b && Number(row.dataset.p) === p;
    row.setAttribute("aria-pressed", match);
  }
  if (!ok) return;
  el("range").value = b;
  const [u,v] = pair(state);
  el("m").textContent = k;
  el("n").textContent = fmt(k*b);
  el("N").textContent = fmt(k*k*b);
  el("free").value = u;
  el("fixed").value = v;
  el("summary").textContent = u<v ? "跨块少用 1 轮" : "轮数相同";
  el("summary").classList.toggle("saved", u<v);
  chart(state);
}

function setLength(b) {
  lengthField.value = clamp(b,min,max);
  render();
}

function selectCase({k,b,p}) {
  el("k").value = k;
  for (const radio of radios) radio.checked = radio.value === String(p);
  setLength(Number(b));
}

for (const row of cases) row.addEventListener("click", event => {
  selectCase(row.dataset);
  if (window.matchMedia("(max-width:860px)").matches) {
    if (event.detail === 0) el("k").focus({preventScroll:true});
    el("query").scrollIntoView({block:"start"});
  }
});
el("k").addEventListener("change",render);
radios.forEach(input => input.addEventListener("change",render));
lengthField.addEventListener("input",render);
lengthField.addEventListener("keydown",event => {
  if (event.key === "Escape") setLength(Number(el("range").value));
});
el("range").addEventListener("input",event => setLength(Number(event.target.value)));
el("prev").addEventListener("click",() => setLength(lengthField.valueAsNumber-1));
el("next").addEventListener("click",() => setLength(lengthField.valueAsNumber+1));
window.addEventListener("resize",() => {
  if (!el("results").hidden) chart(read());
});
selectCase({k:7,b:27,p:100});
</script>
</body>
</html>
"""


if __name__ == "__main__":
    main()
