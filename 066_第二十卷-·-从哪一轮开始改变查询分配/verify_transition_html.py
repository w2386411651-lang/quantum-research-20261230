"""Offline source and interaction checks for transition.html.
Run python -B verify_transition_html.py [--require-node].
Python 3.10+ standard library. Node.js 18+ runs the actual inline script
against a small DOM substitute. No browser, network or generated files.
"""
from pathlib import Path
from html.parser import HTMLParser
import argparse
import ast
import json
import re
import shutil
import subprocess

FOLDER = Path(__file__).resolve().parent


def from_manuscript():
    src = (FOLDER / "capacity-transition-large.md").read_text(encoding="utf-8")
    blocks = re.findall(r"### (50|100) 轮\s+~~~text\n(.*?)\n~~~", src, re.S)
    assert [r for r, _ in blocks] == ["50", "100"]
    cases = {}
    for r, block in blocks:
        info = dict(re.findall(r"^([a-zA-Z]+) = (\d+)$", block, re.M))
        rows = re.findall(
            r"L = 10\^(\d+)\nK_min = (\d+)\nK_max = (\d+)\nW\s+= (\d+)", block)
        assert len(rows) == 3
        windows = []
        for exponent, lo, hi, count in rows:
            assert 0 < int(lo) <= int(hi) < int(info["B"])
            assert int(hi)-int(lo)+1 == int(count)
            windows.append([str(10**int(exponent)), lo, hi])
        end = str(int(info["B"])-1)
        windows.append([info["Lmax"], end, end])
        for prev, after in zip(windows, windows[1:]):
            assert int(prev[0]) < int(after[0]) and int(prev[2]) < int(after[1])
        assert int(info["a"]) % 2 and int(info["a"]) > int(info["b"])
        cases[r] = {k: info[k] for k in ("a", "b", "B")}
        cases[r]["windows"] = windows
    return cases


def cross_check_certificate(expected):
    """Read only the literal constants, without importing research packages."""
    src = (FOLDER / "verify_transition_large.py").read_text(encoding="utf-8")
    obj, = [n.value for n in ast.parse(src).body if isinstance(n, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id == "CASES" for t in n.targets)]
    assert isinstance(obj, ast.Dict) and len(obj.keys) == 2
    for key, call in zip(obj.keys, obj.values):
        row = expected[str(ast.literal_eval(key))]
        assert isinstance(call, ast.Call) and call.func.id == "dict"
        info = {kv.arg: ast.literal_eval(kv.value) for kv in call.keywords}
        assert all(int(row[k]) == info[k] for k in ("a", "b", "B"))
        assert len(info["windows"]) == 3
        for i, (power, low, width) in enumerate(info["windows"]):
            assert list(map(int, row["windows"][i])) == [10**power, low, low+width-1]
        assert list(map(int, row["windows"][3])) == [info["last"], info["B"]-1, info["B"]-1]


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.elements = {}
        self.stack = []
        self.viewport = self.csp = False
        self.scripts = []

    def handle_starttag(self, name, pairs):
        attrs = dict(pairs)
        assert len(pairs) == len(attrs)
        assert not set(attrs).intersection(("src", "srcset", "href", "action", "poster"))
        assert not any(k.startswith("on") for k in attrs)
        if name == "meta":
            if attrs.get("name") == "viewport":
                self.viewport = "width=device-width" in attrs["content"]
            if attrs.get("http-equiv") == "Content-Security-Policy":
                self.csp = "default-src 'none'" in attrs["content"]
        key = attrs.get("id")
        if name == "script":
            self.scripts.append(key)
        if name in ("button", "textarea"):
            assert key
        if key:
            assert key not in self.elements, key
            self.elements[key] = [name, attrs, ""]
        if name not in ("meta", "br", "hr"):
            self.stack.append((name, key))

    def handle_endtag(self, tag):
        name, _ = self.stack.pop()
        assert name == tag

    def handle_data(self, text):
        if self.stack:
            _, key = self.stack[-1]
            if key:
                self.elements[key][2] += text

    def finish(self):
        self.close()
        assert not self.stack and self.viewport and self.csp
        assert self.scripts == ["cases", "app"]
        for _, attrs, _ in self.elements.values():
            for key in ("aria-describedby", "aria-labelledby", "for"):
                for ref in attrs.get(key, "").split():
                    assert ref in self.elements
        assert self.elements["cases"][1]["type"] == "application/json"
        return self.elements


NODE = r""""use strict";
const assert = require("node:assert/strict");
const cases = fixture.expected;
const elements = Object.create(null);
for (const [id, info] of Object.entries(fixture.elements)) {
  const [name, attrs, text] = info;
  elements[id] = {
    name, attrs, textContent: text, hidden: "hidden" in attrs, disabled: "disabled" in attrs,
    value: name === "textarea" ? text : "",
    setAttribute(k, v) { this.attrs[k] = String(v); },
    click() {
      assert.equal(this.name, "button");
      assert.equal(this.disabled || this.hidden, false);
      this.onclick();
    }
  };
}
const get = id => {
  assert(Object.hasOwn(elements, id), "Unknown element " + id);
  return elements[id];
};
const document = {getElementById: get};
const text = id => get(id).textContent;
const attr = (id, key) => get(id).attrs[key];
const click = id => get(id).click();
const set = value => { get("q").value = String(value); get("q").oninput(); };
const selected = id => attr(id,"aria-pressed") === "true";
const checkText = (id, expected) => assert.equal(text(id), String(expected), id);
function checks() {
  checkText("length", "1000000");
  assert(selected("r100") && selected("p0") && selected("firstK"));
  let endpoints = 0, queries = 0;
  for (const r of ["50", "100"]) {
    click("r"+r);
    const item = cases[r];
    for (const key of ["a","b","B"]) checkText(key, item[key]);
    for (let i = 0; i < 4; ++i) {
      click("p"+i);
      const [L, lo, hi] = item.windows[i].map(BigInt);
      const s = 2n*L-1n;
      assert(selected("r"+r) && selected("p"+i));
      checkText("length", L);
      checkText("width", hi-lo+1n);
      checkText("low", lo);
      checkText("high", hi);
      checkText("cut", s);
      checkText("escape", s+2n);
      checkText("threshold", s+2n);
      checkText("p2", r === "100" ? "10³⁶ 项" : "10¹⁶ 项");
      assert(text("tiny").includes(r === "100" ? "10⁻⁷²⁸" : "10⁻³⁵¹"));
      function check(q) {
        assert.equal(BigInt(get("q").value), q);
        const odd = q%2n !== 0n;
        const position = odd ? (q+1n)/2n : q/2n;
        const expected = !odd ? "top" : position <= L ? "flat" : "rise";
        assert.equal(attr("chart", "data-rank"), expected);
        checkText("verdict", {
          flat:"仍与集中方案持平", top:"达到连续模型的上限", rise:"严格高于集中方案"
        }[expected]);
        checkText("order","第 "+position+(odd ? " 个奇数倍" : " 个偶数倍"));
        assert(get("error").hidden && !get("inc").disabled);
        assert.equal(get("dec").disabled, q === 1n);
        checkText("m", q*BigInt(item.a));
        checkText("n", q*BigInt(item.b));
        queries++;
      }
      if (lo === hi) {
        assert(get("lastK").hidden && get("firstK").disabled);
        assert.equal(hi, BigInt(item.B)-1n);
      }
      for (const [key, k] of lo === hi ? [["firstK", lo]] : [["firstK",lo],["lastK",hi]]) {
        if (lo !== hi) click(key);
        assert(selected(key));
        assert.equal(text("prefix")+text("suffix"), String(k));
        assert.equal(text("suffix").length === 0, lo === hi);
        endpoints++;
        for (const q of [1n, 2n, 3n, s-2n, s-1n, s, s+1n, s+2n, s+3n, s+4n,
                         2n**53n+1n, 10n**1000n, 10n**1000n+1n]) {
          set(q);
          check(q);
        }
        for (const [shortcut, q] of [["lastFlat",s],["even",s+1n],["firstRise",s+2n]]) {
          click(shortcut);
          check(q);
          assert(selected(shortcut));
        }
        click("dec"); check(s+1n);
        click("dec"); check(s);
        click("inc"); check(s+1n);
        click("inc"); check(s+2n);
      }
    }
  }
  click("lastFlat");
  click("p2");
  assert.equal(get("q").value, String(2n*10n**36n-1n));
  click("r50");
  assert.equal(get("q").value, String(2n*10n**16n-1n));
  set(1234567890123456789n);
  click("p0");
  assert.equal(get("q").value, "1234567890123456789");
  assert.equal(attr("chart","data-rank"),"rise");
  for (const bad of ["", "  ", "0", "０", "000", "-1", "+2", "3e2", "2.5",
                     "1,000", "2 2", "1\n3", "<bad>"]) {
    set(bad);
    assert(!get("error").hidden && get("inc").disabled && get("dec").disabled);
    checkText("n","—");
    checkText("m","—");
    assert.equal(attr("chart","data-rank"),"none");
  }
  set("  ００２  ");
  assert.equal(attr("chart","data-rank"),"top");
  click("dec");
  assert.equal(get("q").value, "1");
  assert(get("dec").disabled);
  console.log("PASS: "+endpoints+" distinct endpoints checked, "+queries+" positive input checks, invalid input and navigation");
}
"""


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true")
    opts = parser.parse_args()
    expected = from_manuscript()
    cross_check_certificate(expected)
    src = (FOLDER / "transition.html").read_text(encoding="utf-8")
    page = Page()
    page.feed(src)
    els = page.finish()
    assert expected == json.loads(els["cases"][2])
    assert "未经硬件实测" in src and "未按实际倍数或概率大小绘制" in src
    assert "@media(max-width:475px)" in src and "@media(max-width:810px)" in src
    assert not re.search(r"(?i)https?://|@import|url\s*\(|\bfetch\s*\(|XMLHttpRequest|WebSocket", src)
    app = els["app"][2]
    assert "BigInt" in app and not re.search(r"\b(?:Number|parseFloat|parseInt|eval)\s*\(|innerHTML", app)
    print("PASS: 8 windows, exact ratios and endpoints match manuscript and certificate inputs", flush=True)
    node = shutil.which("node")
    if node is None:
        if opts.require_node:
            raise SystemExit("Node.js 18+ required for interactive tests")
        print("SKIP: Node.js missing, interactive tests not run")
        return
    fixture = json.dumps(dict(elements=els, expected=expected))
    code = '"use strict";\nconst fixture = ' + fixture + ';\n' + NODE
    code += "\n(() => {\n" + app + "\n})();\nchecks();"
    subprocess.run([node, "-"], input=code.encode("utf-8"), check=True, timeout=30)


if __name__ == "__main__":
    main()
