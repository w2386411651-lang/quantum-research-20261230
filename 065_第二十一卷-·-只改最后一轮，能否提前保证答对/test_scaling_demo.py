"""Offline checks for scaling_demo.html. Run python -B test_scaling_demo.py.

Uses only the standard library and sibling proof scripts. If Node.js is on
PATH, also executes the HTML's actual BigInt engine, with no npm modules.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
import json
from pathlib import Path
import re
import shutil
import subprocess

from verify_wide import C, I, RAD, U
from verify_wide_hessian import details
from verify_wide_large import TARGETS, narrow
from verify_wide_scale import CENTERS, certify

ROOT = Path(__file__).resolve().parent
HTML = (ROOT / "scaling_demo.html").read_text(encoding="utf8")
DATA = json.loads(HTML.split('<script id="samples" type="application/json">')[1]
                  .split("</script>")[0])
NODE = r"""
const fs = require('node:fs');
const html = fs.readFileSync('scaling_demo.html','utf8');
const src = html.split('<script id="engine">')[1].split('</script>')[0];
const api = Function(src+'\nreturn Scaling;')();
const data = JSON.parse(html.split('<script id="samples" type="application/json">')[1].split('</script>')[0]);
const tests = JSON.parse(fs.readFileSync(0,'utf8'));
const result=data.map((f,i)=>{
    const g=api.prepare(f);
    return tests[i].map(q=>{
        const a=g.pair(api.parse(String(q)));
        return [a.t,a.model,a.guess,a.estimate,a.gap,a.loss,a.change,
                a.row?api.scaled(a.loss):null,a.row?api.scaled(a.model):null];
    });
});
for (const invalid of [-1,'1e3','+',0,'1.5','',1000000001,'0xff']){
    let fail=false;
    try {api.parse(invalid);} catch {fail=true;}
    if(!fail)throw Error('invalid q accepted');
}
console.log(JSON.stringify([api.S,result],(_,n)=>typeof n==='bigint'?String(n):n));
"""


def scaled(f):
    v = int(f*10**15)
    return f"{v//10**6}.{v%10**6:06d}"


def prediction(f, q):
    # Alternate formula for the middle piece, in exact fractions.
    a, b = Q(f["a"]), Q(f["b2"])
    t = Q(f["x"])*q % 1
    d = min(t, 1-t)
    if d <= a/(2*(a+b)):
        psi = (a+b)*d*d / 2
    else:
        psi = (a*t*(1-t) - a*a/b*(t-Q(1, 2))**2)/2
    return psi*Q(f["k"]-1, f["k"])


def verify(f, family):
    k, b, i, j, turn = [(12, 10, 5, 12, 143), (11, 13, 11, 14, 51)][family]
    assert (f["k"], f["b"], f["turn"]) == (k, b, turn)
    ans = certify(i)
    a, B, tau = details(i)
    c = CENTERS[i][-1]*(U//C)
    x = I(c-RAD, c+RAD)
    scale = Q(k-1, k)
    assert f["x"] == x.digits(40) and f["v"] == ans.digits(40)
    assert f["a"] == a.digits(36) and f["b2"] == B.digits(36)
    assert f["cut"] == tau.digits(34)
    assert f["top"] == (scale*a/8).digits(30)
    assert f["mean"] == (scale*a*(a+2*B)/(24*(a+B))).digits(30)
    exact = {q: (certify(i+q-6), 0, 2) for q in range(1, 6)}
    exact[turn] = (certify(j), 0, 2)
    exact[turn+1] = (certify(j+1), 1, 2)
    for idx, (K, n, q, shift) in enumerate(TARGETS):
        if K == k:
            assert n == b
            exact[q] = narrow(idx), shift, (2 if idx < 8 else 1)
    assert len(exact) == len(f["rows"]) == 12
    assert [r[0] for r in f["rows"]] == sorted(exact)
    expected = {}
    for q, text, shift, count in f["rows"]:
        P, j0, types = exact[q]
        assert (text, shift, count) == (P.digits(40), j0, types)
        assert 0 <= 2*shift <= q*(b-1)
        gap = (ans-P)*q*q
        assert gap.lo > 0
        t = (x*q)-((x*q).lo//U)
        assert 0 < t.lo <= t.hi < U and not (t.lo*2 <= U <= t.hi*2)
        d = t if 2*t.hi < U else 1-t
        if count == 1:
            assert d.hi < tau.lo
            model = scale*(a+B)*d*d/2
        else:
            assert d.lo > tau.hi
            model = scale*(a/8-a*(a+B)*(Q(1, 2)-d)*(Q(1, 2)-d)/(2*B))
        shown = scaled(q*q*(Q(f["v"])-Q(text))), scaled(prediction(f, q))
        assert shown[0] == scaled(Q(gap.lo, U)) == scaled(Q(gap.hi, U))
        assert shown[1] == scaled(Q(model.lo, U)) == scaled(Q(model.hi, U))
        if q in (1000, 10000, 100000, 1000000):
            assert q*(gap-model).absmax() < U*215//10**9
        if q+1 in exact:
            change = exact[q+1][0]-P
            assert change.hi < 0 if q == turn else change.lo > 0
        expected[k, q] = (*shown, count)
    return expected


def engine_checks(node):
    tests = [sorted(set(range(1, 401)) | {q for q, *_ in f["rows"]} |
                    {1285, 1291, 741231, 999999999, 10**9}) for f in DATA]
    out = subprocess.run([node, "-e", NODE], cwd=ROOT, input=json.dumps(tests),
                         check=True, text=True, stdout=subprocess.PIPE)
    s, rows = json.loads(out.stdout)
    s = int(s)
    assert len(rows) == 2
    for f, test, results in zip(DATA, tests, rows):
        probs = {q: Q(p) for q, p, *_ in f["rows"]}
        assert len(test) == len(results)
        for q, row in zip(test, results):
            t = int((q*Q(f["x"]) % 1)*s)
            model = int(prediction(f, q)*s)
            guess = model//(q*q)
            diff = guess-int(prediction(f, q+1)*s)//((q+1)**2)
            assert list(map(int, row[:4])) == [t, model, guess, diff]
            if q in probs:
                gap = Q(f["v"])-probs[q]
                assert int(row[4]) == gap*s and int(row[5]) == gap*q*q*s
                assert row[7:] == [scaled(gap*q*q), scaled(prediction(f, q))]
            else:
                assert row[4:6] == row[7:] == [None, None]
            if q in probs and q+1 in probs:
                assert int(row[6]) == (probs[q+1]-probs[q])*s
            else:
                assert row[6] is None
    return sum(map(len, tests))


def main():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    assert len(DATA) == 2 and "default-src 'none'" in HTML
    assert not re.search(r'\b(?:https?://|fetch\(|XMLHttpRequest|src\s*=)', HTML, re.I)
    expected = {}
    with redirect_stdout(StringIO()):
        for i, f in enumerate(DATA):
            expected.update(verify(f, i))
    print("PASS: 24 finite optima, 2 limits, 2 curvature pairs, 10 adjacent changes")
    ms = ROOT / "wide-oscillation.md"
    if ms.exists():
        table = re.findall(r'^\| (1[12]) \| (\d+) \| (\d+\.\d{6}) \| (\d+\.\d{6}) \| ([12]) \|',
                           ms.read_text(encoding="utf8"), re.M)
        published = {(int(k), int(q)): (v, p, int(n)) for k, q, v, p, n in table}
        assert published == {key: row for key, row in expected.items() if key[1] > 5}
        print("PASS: 14 manuscript table entries")
    node = shutil.which("node")
    if node:
        print("PASS:", engine_checks(node), "JS cases checked against exact fractions")
    else:
        print("SKIP: Node.js not installed. Embedded data and certificates passed.")


if __name__ == "__main__":
    main()
