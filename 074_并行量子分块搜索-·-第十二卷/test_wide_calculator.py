"""Offline cross-check for wide_calculator.html.

Run python -B test_wide_calculator.py. Uses Python 3.9+, Node.js, and the
three sibling verification scripts. No browser, network, npm or data files.
"""
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import json
import shutil
import subprocess

from verify_wide_relax import (DEVELOPMENT, CROSS_CHECK, thresholds,
                               verify_saturated_pair)
from verify_wide_gap import CASES, check
from verify_wide import certify

BASE = Path(__file__).resolve().parent
NODE = r"""
const fs=require('node:fs');
const html=fs.readFileSync('wide_calculator.html','utf8');
const src=html.split('<script id="engine">')[1].split('</script>')[0];
const api=Function(src+'\nreturn WideSearch;')();
const rows=JSON.parse(fs.readFileSync(0,'utf8')).map(key=>{
  const x=api.solve(...key);
  return [x.relaxed,x.fast,x.fits,x.critical,x.exact,x.reason,
          x.evidence?[x.evidence.lower.toString(),x.evidence.upper.toString()]:null];
});
for(const t of [[1,13,13],[5,0,2],[3,2,1],[100001,3,3],[2,2,0],['3.1',2,2],[4,'',7]]){
  let denied=false;
  try {api.solve(...t);} catch {denied=true;}
  if(!denied) throw Error('accepted invalid input '+t);
}
if(api.radical(6n,-3n,4n)!==0||api.radical(-6n,3n,5n)!==1||
   api.radical(6n,-3n,5n)!==-1||api.radical(0n,1n,0n)!==0)
  throw Error('radical sign failed');
console.log(JSON.stringify({
  rows,gaps:api.gaps,roots:api.roots,mass:api.mass,unit:api.UNIT.toString(),
  dev:api.grid([5,8,12,16]),cross:api.grid([3,4,7,11,19,32,64])
}));
"""


def standard_grid():
    for K in DEVELOPMENT+CROSS_CHECK:
        for n in range(2, 13):
            for m in range(n+1, K*n//2+1):
                yield K, n, m


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    node = shutil.which("node")
    if not node:
        raise SystemExit("Node.js is required for the cross-check only.")
    keys = list(standard_grid())
    assert len(keys) == 6109
    scale = (1, 2, 17, 10**8)
    for _, K, n, m, _, _ in CASES:
        keys.extend((K, n*j, m*j) for j in scale)
    keys.extend((12, 9*j, 11*j) for j in scale)
    # Three preserved intervals plus a certified ratio outside the table.
    extra = [(11, 25, 27), (12, 23, 28), (21, 19, 20), (11, 1301, 1401)]
    keys.extend(extra)
    # Boundary m=n, whole blocks, n=1, complement truncation and maximum K.
    boundary = [(2, 1, 1, 1), (2, 1000, 9000, 1), (3, 9, 9, 1),
                (3, 5, 100, 1), (4, 17, 17, 1), (5, 13, 13, 2),
                (11, 1, 1, 3), (16, 3, 6, 2), (32, 7, 700, 1),
                (100000, 999999999999, 999999999999, 248)]
    keys.extend(row[:3] for row in boundary)
    result = subprocess.run([node, "-e", NODE], cwd=BASE, input=json.dumps(keys),
                            text=True, check=True, stdout=subprocess.PIPE)
    output = json.loads(result.stdout)
    assert output["gaps"] == [list(row) for row in CASES]
    assert output["dev"] == dict(total=1268, one=494, different=2, strict=0, match=1268)
    assert output["cross"] == dict(total=4841, one=1051, different=3, strict=166, match=4841)
    assert len(output["rows"]) == len(keys)
    unit = int(output["unit"])
    counts = Counter()
    for index, (key, answer) in enumerate(zip(keys, output["rows"])):
        K, n, m = key
        relaxed, fast, fits, critical, exact, reason, evidence = answer
        if index >= len(keys)-len(boundary):
            assert exact == boundary[index-len(keys)][3], (key, answer)
            counts["boundaries"] += 1
            continue
        ref = thresholds(K, n, m)
        assert (relaxed, fast, fits, critical) == (
            ref.relaxed, ref.fast, ref.ratio_fits, ref.critical), (key, answer, ref)
        if index < 6109:
            expected = ref.guaranteed()
            if expected is None:
                assert key == (12, 9, 11)
                expected = verify_saturated_pair()
            assert exact == expected == relaxed, (key, answer)
            counts["grid"] += 1
            counts["one_round"] += exact == 1
            counts["different_bounds"] += relaxed != fast
            if not fits:
                counts["strict_budgets"] += max(0, relaxed-3)
        elif K == 12 and 9*m == 11*n:
            assert exact == 2 and reason == "rotate", (key, answer)
            counts["scaled_rotation"] += 1
        elif key in extra:
            assert relaxed+1 == fast and ref.guaranteed() is None, (key, answer)
            if exact is None:
                assert reason == "open"
                counts["open"] += 1
            else:
                assert reason == "gap" and exact == fast
                assert int(evidence[0]) > int(evidence[1])
                counts["extra_gap"] += 1
        else:
            row, = [row for row in CASES if K == row[1] and n*row[3] == m*row[2]]
            T, _, _, _, lo, hi = row
            assert reason == "gap" and relaxed == T and exact == fast == T+1, (key, answer)
            L, U = map(int, evidence)
            assert L > lo*unit//10000 > hi*unit//10000 > U, (key, evidence)
            counts["scaled_gap"] += 1
    assert counts["open"] == 3 and counts["scaled_gap"] == 32 and counts["extra_gap"] == 1
    with redirect_stdout(StringIO()):
        for row in CASES:
            check(*row)
        check(2, 11, 1301, 1401, 1601, 1406)
    for case, original in enumerate(((32,4,5,3), (32,4,5,3), (12,10,11,2), (11,13,14,2))):
        assert tuple(output["roots"][case][:4]) == original
        log = StringIO()
        with redirect_stdout(log):
            success = certify(case)
        assert success.digits(42) == output["roots"][case][-1]
        if case >= 2:
            assert output["mass"][case-2]+"..." in log.getvalue()
        counts["isolated_values"] += 1
    print("PASS", dict(counts))


if __name__ == "__main__":
    main()
