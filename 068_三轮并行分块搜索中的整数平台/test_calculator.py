"""Compare full_calculator.html against full_curve.py. Python 3 + Node.js, offline.

Run python -B test_calculator.py beside the HTML file. No browser or npm needed.
"""
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import shutil
import subprocess

from full_curve import Curve, NINE

BASE = Path(__file__).resolve().parent
NODE = r"""
const fs = require('node:fs');
const html = fs.readFileSync('full_calculator.html', 'utf8');
const src = html.split('<script id="engine">')[1].split('</script>')[0];
const api = Function(src+'\nreturn BlockSearch;')();
const badGoals = ['-1','1.1','1/0','10/3','101%','1/2/3','','1e-3','0'.repeat(81)];
for (const s of badGoals) {
  let ok=false;
  try {api.probability(s);} catch {ok=true;}
  if (!ok) throw Error('accepted invalid target '+s);
}
for (const bad of [[1,1,1],[2,5,6],[3,5,0],[2,2.3,1],[3,33334,1],[4,250001,20]]) {
  let ok=false;
  try {api.engine(...bad);} catch {ok=true;}
  if (!ok) throw Error('accepted invalid parameters '+bad);
}
const rows=JSON.parse(fs.readFileSync(0,'utf8')).map(([K,n,m,goals])=>{
  const curve=api.engine(K,n,m), bud=new Set([0]);
  const targets=goals.map(api.probability);
  const depths=targets.map(g=>{
    const t=curve.first(g);
    bud.add(t);
    if(t) bud.add(t-1);
    return t;
  });
  const results=[...bud].map(t=>{
    const a=curve.at(t),val=a.value();
    return [t,a.branch,targets.map(g=>a.meets(g)),val.perfect,val.success,val.error];
  });
  return [depths,results];
});
console.log(JSON.stringify({rows,examples:api.examples}));
"""


def cases():
    for K in (2, 3, 4, 5, 6, 7, 8, 10, 11, 16, 32, 64):
        for n in (1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 17, 23):
            for m in range(1, n+1):
                yield K, n, m, ["0", f"1/{K}", "2/3", "90%", ".99", "1"]
    for K, n, m, _ in NINE:
        yield K, n, m, ["1", "0.9", "99.9999998%", "0.999999999999999999999999999999"]
    for j in range(1, 25):
        # Exact equality and its neighbors, separated by 10^-32.
        p = Q(529, 1215)
        yield 15, 19*j, 5*j, [str(p+Q(i, 10**32)) for i in (-1, 0, 1)]
    for K, n, m in ((3, 2110, 1), (3, 33333, 1), (4, 3272, 4), (5, 1980, 5),
                    (6, 15, 4), (10, 18, 5), (16, 14, 3), (17, 35, 1),
                    (100000, 10, 10), (127, 97, 3), (67, 71, 4)):
        yield K, n, m, ["1", "9/10", "3/8"]


def goal(s):
    return Q(s[:-1])/100 if s.endswith("%") else Q(s)


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    node = shutil.which("node")
    if not node:
        raise SystemExit("Node.js is required for this cross-check only.")
    inputs = list(cases())
    output = subprocess.run([node, "-e", NODE], input=json.dumps(inputs), text=True,
                            cwd=BASE, check=True, stdout=subprocess.PIPE)
    answers = json.loads(output.stdout)
    assert answers["examples"] == [list(row[:3]) for row in NINE]
    assert len(inputs) == len(answers["rows"])
    counts = Counter()
    for (K, n, m, targets), (depths, results) in zip(inputs, answers["rows"]):
        args = K, n, m
        curve = Curve(*args)
        goals = list(map(goal, targets))
        expected = [curve.first(g) for g in goals]
        assert depths == expected, (args, targets, depths, expected)
        counts["cases"] += 1
        counts["first"] += len(goals)
        for t, branch, tests, perfect, success, error in results:
            answer = curve.at(t)
            key = args, t, branch
            assert tests == [answer.meets(g) for g in goals], key
            assert perfect == answer.meets(1), key
            # Decimal displays only. The decisions above have no tolerance.
            assert abs(success-float(answer.value())) < 3e-15, key
            assert abs(1-success-error) < 3e-15, key
            counts["meets"] += len(goals)
            counts[branch] += 1
    assert all(counts[b] for b in ("two", "whole", "single", "complete", "partial", "envelope"))
    print("PASS", dict(counts))


if __name__ == "__main__":
    main()
