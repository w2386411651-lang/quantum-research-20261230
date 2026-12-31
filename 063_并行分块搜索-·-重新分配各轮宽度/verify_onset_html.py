"""Check onset.html against exact certificate output and exercise its JavaScript.

Default: Python 3.11+ with python-flint 0.9.0 and sibling proof scripts.
--skip-proof: Python standard library only for the data and markup checks.
Node.js 18+ is optional for the interactive tests. No network or browser.
"""
import argparse
from decimal import Decimal, localcontext
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

FOLDER = Path(__file__).resolve().parent


def proof_output(gains):
    """Execute the unmodified verifier without importing it in this process."""
    print("Running verify_onset_example.py ...", flush=True)
    script = FOLDER / "verify_onset_example.py"
    deps = FOLDER.parents[1] / ".research-deps"
    boot = ("import runpy, sys\n"
            "sys.path.insert(0, sys.argv[1])\n"
            "runpy.run_path(sys.argv[2], run_name='__main__')\n")
    out = subprocess.check_output([sys.executable, "-B", "-X", "utf8", "-c", boot,
                                   str(deps), str(script)], cwd=FOLDER, encoding="utf-8")
    assert "PASS: all 40 minima" in out
    result = {k: {str(j): [None, None] for j in range(7,17)} for k in ("small","large")}
    current = None
    count = 0
    for line in out.splitlines():
        line = line.strip()
        if line in ("K = 65536", "K >= 10^14"):
            current = "small" if line == "K = 65536" else "large"
            continue
        match = re.fullmatch(r"R (\d+) step ([12]) n (\d+) m \[([\d, ]+)\]", line)
        if match:
            r, ell, n, ms = match.groups()
            entry = result[current][r]
            idx = int(ell)-1
            assert entry[idx] is None
            entry[idx] = [n] + [x.strip() for x in ms.split(",")]
            count += 1
    assert count == 40
    found = set()
    with localcontext() as ctx:
        ctx.prec = 90
        for j,n,m,mid,err in re.findall(
                r"J (\d+) n (\d+) m (\d+) gain \[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]", out):
            key = f"{j}/{n}/{m}"
            sig, power = gains[key].split(" × ")
            exponent = int(power[2:].translate(str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹","-0123456789")))
            step = Decimal(10)**exponent
            assert abs(Decimal(mid)-Decimal(sig)*step)+Decimal(err) < step/200
            found.add(key)
    assert found == set(gains) and len(found) == 5
    return result


def check_values(data):
    assert set(data) == {"small","large"}
    nrows = 0
    for group in data.values():
        assert set(group) == {str(i) for i in range(7,17)}
        for r, entries in group.items():
            assert len(entries) == 2
            assert int(entries[0][0]) <= int(entries[1][0])
            for parity, entry in enumerate(entries):
                assert all(re.fullmatch(r"[1-9]\d*", x) for x in entry)
                n, *ms = map(int, entry)
                assert len(ms) == int(r)-6 and n >= 65
                assert all(x < y for x,y in zip(ms,ms[1:]))
                assert all(109230*n <= m*100000 <= 109242*n for m in ms)
                if parity:
                    assert all(m%2 for m in ms)
                nrows += len(ms)
    assert nrows == 220
    assert data["small"]["8"] == [["14377","15704","15705"],["28689","31337","31339"]]
    doc = (FOLDER / "capacity-onset-example.md").read_text(encoding="utf-8")
    rows = [list(map(int, line.strip("|").split("|"))) for line in doc.splitlines()
            if re.fullmatch(r"\|(?:\s*\d+\s*\|){5}", line)]
    assert len(rows) >= 20
    for i in range(10):
        r = str(i+7)
        assert rows[i] == [i+7] + [int(row[0]) for key in ("small","large") for row in data[key][r]]
        assert rows[i+10] == [i+7] + [int(row[i+1]) for key in ("small","large") for row in data[key]["16"]]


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
const gainsByKey = fixture.gains;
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
  function example() {
    assert(selected("small") && selected("any") && selected("r8"));
    checkText("minimum",14377);
    checkText("base7",15704);
    checkText("base8",15705);
    checkText("diff8","+1");
    assert(text("deltaNote").includes("只差 1 个名额"));
  }
  example();
  let scenarios = 0, budgets = 0, tables = 0;
  for (const mode of ["large","small"]) {
    click(mode);
    assert(selected(mode));
    for (const [index, key] of [[1,"odd"],[0,"any"]]) {
      click(key);
      assert(selected(key));
      for (let r=7;r<=16;r++) {
        click("r"+r);
        scenarios++;
        const [n,...ms] = cases[mode][r][index].map(BigInt);
        assert(selected("r"+r) && selected("j"+r));
        checkText("minimum",n);
        assert(text("minimumNote").includes(String(n-1n)));
        assert(text("case").includes(mode === "large" ? "10¹⁴" : "65536"));
        for (let j=7;j<=16;j++) {
          assert.equal(get("row"+j).hidden, j>r);
          checkText("base"+j,j<=r ? ms[j-7] : "");
          if (j>r) continue;
          click("j"+j);
          budgets++;
          assert(selected("j"+j));
          assert(text("reading").includes("到第 "+j+" 轮"));
          assert(text("selected").includes(String(ms[j-7])));
          for (let k=1;k<=16;k++) {
            assert.equal(get("l"+k).hidden,k>j);
            assert.equal(attr("l"+k,"data-first"),k===j?"yes":"no");
          }
        }
        for (const q of [1n,2n,53n,2n**53n+1n,10n**999n,10n**1000n+7n]) {
          set(q);
          tables++;
          assert(get("error").hidden && !get("plus").disabled);
          assert.equal(get("minus").disabled,q===1n);
          checkText("scaled",n*q);
          const ident = r+"/"+n+"/"+ms[ms.length-1];
          const g = mode==="small" && q===1n ? gainsByKey[ident] : null;
          assert.equal(get("gain").hidden,!g);
          if (g) assert(text("gain").includes(g));
          if (index && q%2n===0n) assert(text("scaleNote").includes("预算全为偶数"));
          for (let j=7;j<=r;j++) {
            const i = j-7;
            checkText("real"+j,ms[i]*q);
            checkText("diff"+j,i===0 ? "—" : "+"+(ms[i]*q-ms[i-1]*q));
          }
        }
        click("plus"); checkText("scaled",n*(10n**1000n+8n));
        click("minus"); checkText("scaled",n*(10n**1000n+7n));
      }
    }
  }
  for (const invalid of ["", " ", "0", "００", "000", "1.5", "-8", "+7",
                         "1,000", "1e6", "1 2", "3\n4", "<test>"]) {
    set(invalid);
    assert(!get("error").hidden && get("plus").disabled && get("minus").disabled);
    checkText("scaled","—");
    checkText("real16","—");
    checkText("diff16","—");
  }
  set(" ０００３ ");
  checkText("scaled",3n*450793273n);
  click("reset"); example();
  assert(text("gain").includes("1.56 × 10⁻¹⁸"));
  click("j7");
  assert(text("gain").includes("6.80 × 10⁻¹⁴"));
  assert(selected("j7") && !selected("j8"));
  click("r7");
  assert(get("row8").hidden && !get("l7").hidden && get("l8").hidden);
  console.log("PASS: "+scenarios+" scenarios, "+budgets+" selected rows, "+tables+" scaled tables, resets and invalid inputs");
}
"""


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node", action="store_true")
    parser.add_argument("--skip-proof", action="store_true")
    opts = parser.parse_args()
    src = (FOLDER / "onset.html").read_text(encoding="utf-8")
    page = Page()
    page.feed(src)
    els = page.finish()
    actual = json.loads(els["cases"][2])
    check_values(actual)
    assert "未经真机实测" in src and "1.09230" in src and "1.09242" in src
    assert "@media(max-width:560px)" in src and "@media(max-width:810px)" in src
    assert not re.search(r"(?i)https?://|@import|url\s*\(|\bfetch\s*\(|XMLHttpRequest|WebSocket", src)
    app = els["app"][2]
    gains = json.loads(re.search(r"const gains = (\{.*?\});", app, re.S).group(1))
    assert "BigInt" in app and not re.search(r"\b(?:Number|parseFloat|parseInt|eval)\s*\(|innerHTML", app)
    print("PASS: markup, resource ratios, odd budgets and both manuscript tables", flush=True)
    if opts.skip_proof:
        expected = actual
        print("SKIP: fresh proof output disabled by --skip-proof", flush=True)
    else:
        expected = proof_output(gains)
        assert actual == expected, "HTML data do not match current certificate output"
        print("PASS: 40 minima, 220 budgets and 5 rounded gains match fresh certificate output", flush=True)
    node = shutil.which("node")
    if node is None:
        if opts.require_node:
            raise SystemExit("Node.js 18+ required for interactive tests")
        print("SKIP: Node.js missing, interactive tests not run")
        return
    fixture = json.dumps(dict(elements=els, expected=expected, gains=gains))
    code = '"use strict";\nconst fixture = ' + fixture + ';\n' + NODE
    code += "\n(() => {\n" + app + "\n})();\nchecks();"
    subprocess.run([node, "-"], input=code.encode("utf-8"), check=True, timeout=30)


if __name__ == "__main__":
    main()
