"""Cross-check capacity.html against capacity_lookup.py and capacity-census.json.

Run python -B test_capacity_html.py in the manuscript directory. Python 3.9+
uses the standard library only. If Node.js is installed, the actual JavaScript
engine and clipboard callbacks also run, without npm or a real clipboard.
The mathematical certificate is separate: verify_capacity_census.py.
"""
import json
from pathlib import Path
import random
import re
import shutil
import subprocess

from capacity_lookup import LIMIT, DEN, EXCEPTIONS, minimum_slots

BASE = Path(__file__).resolve().parent
HTML = (BASE / "capacity.html").read_text(encoding="utf-8")
DATA = json.loads(HTML.split('<script id="census" type="application/json">')[1].split("</script>")[0])
TABLE = json.loads((BASE / "capacity-census.json").read_text(encoding="utf-8"))
NODE = r"""
const fs=require('node:fs');
const assert=require('node:assert/strict');
const h=fs.readFileSync('capacity.html','utf8');
const source=id=>h.split('<script id="'+id+'"')[1].split('</script>')[0].split('>').slice(1).join('>');
const factory=Function(source("engine")+'\nreturn capacity;')();
const data=JSON.parse(source("census"));
const api=factory(data);
const cases=JSON.parse(fs.readFileSync(0,'utf8'));
for(const s of ["0","-1","0.5",""," ","1e9","10^","10^1001","10^-1","2^7",
                "q","1,000","3 5","0x10","1\n2","9".repeat(1001),String(api.limit+1n)]){
    assert.throws(()=>api.parse(s),RangeError);
}
for(const a of [1,0n,api.limit+1n])assert.throws(()=>api.query(a),RangeError);
for(const d of [{e:data.e.slice(1),rows:data.rows},{e:data.e,rows:data.rows.slice(0,51)}])
    assert.throws(()=>factory(d));
const results=cases.map(s=>{
    const x=api.query(api.parse(s));
    return [String(x.n),String(x.slots),x.extra];
});
// Exercise the application with a local clipboard stub, never the user's clipboard.
class Element{
    constructor(){
        this.children=[];this.options=[];this.style={};this.dataset={};
        this.classList={toggle(){}};
    }
    append(e){this.children.push(e);}
    add(e){this.options.push(e);}
    setAttribute(){}
    removeAttribute(){}
    focus(){}
    select(){}
    scrollIntoView(){}
}
const pool={},id=k=>pool[k]??(pool[k]=new Element());
id("census").textContent=source("census");
const copy=["slots","base","n"].map(which=>{
    const el=new Element();el.dataset.copy=which;return el;
});
let saved;
const document={getElementById:id,createElement:()=>new Element(),querySelectorAll:()=>copy};
const navigator={clipboard:{async writeText(v){saved=v;}}};
const start=Function("document","navigator","window","Option","capacity",source("app"));
start(document,navigator,{addEventListener(){}},class Option{},factory);
(async()=>{
    assert.equal(id("choose").options.length,25);
    assert.equal(id("chartSelect").options.length,53);
    const check=async n=>{
        const o=api.query(n);
        for(const btn of copy){
            await btn.onclick();
            assert.equal(saved,o[btn.dataset.copy].toString());
        }
    };
    await check(api.exceptions[0].n);
    id("max").onclick();await check(api.limit);
    id("show").onclick();assert.equal(id("all-slots").textContent,id("slots").textContent);
    id("last").onclick();await check(api.exceptions[23].n);
    for(const row of api.rows){
        id("chartSelect").onchange({target:{value:String(row.index)}});
        await check(row.n);
    }
    navigator.clipboard.writeText=async()=>{throw Error("clipboard unavailable");};
    await copy[0].onclick();
    assert.equal(id("fallback").hidden,false);
    assert.equal(id("manual").value,id("all-slots").textContent);
    console.log(JSON.stringify(results));
})().catch(e=>{console.error(e);process.exitCode=1;});
"""


def main():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    assert "default-src 'none'" in HTML
    assert not re.search(r"\b(?:https?://|fetch\(|XMLHttpRequest|src\s*=)", HTML, re.I)
    assert set(re.findall(r'href="([^"]+)"', HTML)) == {"capacity.pdf", "capacity-census.md"}
    assert DATA["e"] == TABLE["epsilon_floor_2080"] and len(DATA["e"]) == 2080
    assert DATA["rows"] == [[r[key] for key in ("n", "extra", "convergent", "multiple")]
                            for r in TABLE["candidates"]]
    assert {int(s) for s, extra, *_ in DATA["rows"] if extra} == EXCEPTIONS
    assert len(DATA["rows"]) == 52 and len(EXCEPTIONS) == 24
    a = int(DATA["e"])
    tests = {str(n): n for n in range(1, 1025)}
    tests.update({f"10^{k}": 10**k for k in range(1001)})
    tests.update({"00000001": 1, "  213  ": 213, str(LIMIT): LIMIT, str(LIMIT-1): LIMIT-1})
    for row in TABLE["candidates"]:
        n = int(row["n"])
        assert int(row["slots"]) == minimum_slots(n)
        for j in range(n-1, n+2):
            tests[str(j)] = j
    rng = random.Random(20261229)
    for _ in range(48):
        n = rng.randrange(10**999, LIMIT)
        tests[str(n)] = n
    expected = []
    for n in tests.values():
        assert n*a//DEN == n*(a+1)//DEN
        ans = minimum_slots(n)
        assert ans == n+n*a//DEN+1+int(n in EXCEPTIONS)
        expected.append([str(n), str(ans), int(n in EXCEPTIONS)])
    print(f"PASS: embedded digits, 52 rows, 24 exceptions, {len(tests)} reference cases")
    node = shutil.which("node")
    if not node:
        print("SKIP: Node.js not installed; JS and clipboard callbacks not tested.")
        return
    out = subprocess.run([node, "-e", NODE], cwd=BASE, text=True, stdout=subprocess.PIPE,
                         check=True, input=json.dumps(list(tests)))
    assert json.loads(out.stdout) == expected
    print(f"PASS: {len(tests)} JS results, malformed inputs, full-copy and fallback callbacks")


if __name__ == "__main__":
    main()
