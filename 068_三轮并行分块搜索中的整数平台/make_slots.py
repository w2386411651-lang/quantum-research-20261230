"""Self-check slots.html and (optionally) refresh its embedded certificate.

Default check: python -B make_slots.py
Refresh after a data update: python -B make_slots.py --embed
No network access. Python 3.9+, standard library. Node 18+ enables additional
cross-checks against the unmodified two_slots.py, including the worker.
"""
import argparse
import json
import random
import re
import shutil
import subprocess
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parent
HTML=ROOT/"slots.html"
POWER=1000
LIMIT=10**POWER
PREFIX=2*POWER+60
ROWS={11:1,19:2,27:3,42:5,57:7}


def neighbors(x):
    """Farey neighbors of x (0<x<1) at order LIMIT, via convergents."""
    a,b=x.numerator,x.denominator
    assert 0<a<b and b>LIMIT
    p0,q0,p1,q1=0,1,1,0
    while b:
        k,r=divmod(a,b)
        q=q0+k*q1
        if q>LIMIT:
            break
        a,b=b,r
        p0,q0,p1,q1=p1,q1,p0+k*p1,q
    t=(LIMIT-q0)//q1
    lo,hi=sorted([Fraction(p1,q1),Fraction(p0+t*p1,q0+t*q1)])
    assert lo<x<hi
    assert 0<lo.denominator<=LIMIT and 0<hi.denominator<=LIMIT
    assert hi.numerator*lo.denominator-lo.numerator*hi.denominator==1
    assert lo.denominator+hi.denominator>LIMIT
    return lo,hi


def source_bounds(k,table):
    """Bracket d/N with small integers. Even the 327812-digit case needs
    only the first 2060 digits of the numerator and denominator."""
    if k==11:
        x=table["epsilon_floor_2080"]
        assert len(x)==2080 and x.isascii() and x.isdigit()
        return Fraction(int(x),10**len(x)),Fraction(int(x),10**len(x))
    lines=(ROOT/f"threshold-{k}.txt").read_text(encoding="ascii").splitlines()
    assert len(lines)==7 and lines[0]==str(k)
    n,d=lines[2:4]
    assert n.isdigit() and d.isdigit() and n[0]!='0' and d[0]!='0'
    assert len(n)>len(d)>PREFIX
    n0,d0=int(n[:PREFIX]),int(d[:PREFIX])
    scale=10**(len(n)-len(d))
    return Fraction(d0,(n0+1)*scale),Fraction(d0+1,n0*scale)


def data():
    table=json.loads((ROOT/"capacity-census.json").read_text(encoding="utf-8"))
    assert (table["blocks"],table["rounds"],int(table["limit"]))==(11,2,LIMIT)
    extras=[r["n"] for r in table["candidates"] if r["extra"]==1]
    assert len(extras)==len(set(extras))==24
    rows=[]
    for k,L in ROWS.items():
        lower,upper=source_bounds(k,table)
        left,right=neighbors((lower+upper)/2)
        assert left<lower<=upper<right
        # No fraction with denominator <= LIMIT lies strictly between
        # left and right, so ceil(n*x)=ceil(n*right)=floor(n*x)+1.
        rows.append([k,L,str(right.numerator),str(right.denominator)])
    return {"power":POWER,"rows":rows,"extras":extras}


def packed(table):
    return json.dumps(table,ensure_ascii=True,separators=(",",":"))


def examples(table,stress):
    cases=set()
    for k in range(2,171):
        for n in (1,9,31):
            cases.add((k,n))
    for k in (2,3,7,10,11,12,19,27,42,57,58,64,79,108,144,169,170,
              4096,4097,999999937,10**9):
        for n in (2,10**20-33,10**100,10**1000):
            cases.add((k,n))
    for v in table["extras"]:
        for add in (-1,0,1):
            cases.add((11,int(v)+add))
    for k,_,p,q in table["rows"]:
        # Test the endpoints and an integer multiple of the upper denominator.
        p,q=int(p),int(q)
        for n in (q-1,q,q+1,LIMIT//q*q,pow(p,-1,q)):
            if 1<=n<=LIMIT:
                cases.add((k,n))
    rand=random.Random(5702042)
    for _ in range(400 if stress else 45):
        digits=rand.randint(1,200 if stress else 65)
        cases.add((rand.randint(2,10**9),rand.randint(1,10**digits)))
    return sorted(cases)


NODE=r"""
const fs=require('node:fs'),assert=require('node:assert/strict');
const html=fs.readFileSync("slots.html","utf8");
const code=id=>html.split('id="'+id+'">')[1].split('</script>')[0];
const factory=Function(code("engine")+"\nreturn slotsEngine;")();
const data=JSON.parse(code("cert"));
const api=factory(data);
const refs=JSON.parse(fs.readFileSync(0,"utf8"));
assert.equal(api.parse("10^1000","n"),api.MAXN);
assert.equal(api.parse("10^9","K"),api.MAXK);
for(const raw of ["","0","-2","1.5","1e3","10^-1","01 23","10^1001","1\n2","0x123","1"+"0".repeat(999)+"1"])
  assert.throws(()=>api.parse(raw,"n"),RangeError);
for(const raw of ["0","1","1000000001","10^10"])assert.throws(()=>api.parse(raw,"K"),RangeError);
const l=[0n,1n],r=[1n,1n];
for(const [p,expected] of [
  [[0n],true],[[1n,0n],false],[[0n,2n],true],[[1n,-1n],true],
  [[2n,2n],false],[[1n,-4n,4n],true],[[2n,-4n,4n],false],
  [[1n,-8n,24n,-32n,16n],true],[[2n,-8n,24n,-32n,16n],false]
]) assert.equal(api.hasRoot(p,l,r),expected);
assert.equal(api.hasRoot([1n,-4n,4n],[1n,2n],[1n,2n]),true);
assert.equal(api.hasRoot([1n,-4n,4n],[1n,3n],[2n,5n]),false);
const job={};
Function("self",code("engine")+"\n"+code("job"))(job);
let elapsed=0,hits=0;
for(const [k,n,want] of refs){
  const K=BigInt(k),N=BigInt(n),value=BigInt(want);
  const start=performance.now();
  const r=api.query(K,N);
  elapsed=Math.max(elapsed,performance.now()-start);
  assert.equal(r.m,value);
  assert.equal(r.extra,Number(k)===11&&data.extras.includes(n));
  if(r.extra)hits++;
  assert.equal(r.base,BigInt(want)-(r.extra?1n:0n));
  assert.equal(api.feasible(K,N,value+1n),true);
  if(N===api.MAXN&&[11,58,1000000000].includes(Number(k))){
    job.postMessage=({value})=>assert.deepEqual(value,r);
    job.onmessage({data:{cert:data,K,n:N}});
  }
}
assert.equal(hits,24);
console.log("PASS: "+refs.length+" JS/Python comparisons; all 24 exceptions, worker and root tests. Slowest query "+elapsed.toFixed(0)+" ms");
"""


def main():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--embed",action="store_true",help="refresh the slots.html certificate")
    parser.add_argument("--stress",action="store_true",help="add 400 random cases")
    args=parser.parse_args()
    t=data()
    text=HTML.read_text(encoding="utf-8")
    tag='<script type="application/json" id="cert">'
    assert text.count(tag)==1
    before,tail=text.split(tag)
    blob,after=tail.split("</script>",1)
    if args.embed:
        blob=packed(t)
        text=before+tag+blob+"</script>"+after
        HTML.write_text(text,encoding="utf-8")
    assert json.loads(blob)==t
    assert "default-src 'none'" in text
    assert not re.search(r"https?:|<iframe|<script\s+src|fetch\(|XMLHttpRequest",text,re.I)
    ids=re.findall(r' id="([^"]+)"',text)
    assert len(ids)==len(set(ids))
    assert set(re.findall(r'el\("([^"]+)"\)',text))<=set(ids)
    print("PASS: five Farey enclosures for every n through 10^1000, plus 24 corrections",flush=True)
    node=shutil.which("node")
    if not node:
        print("Node unavailable. JavaScript comparison tests skipped.")
        return
    import two_slots
    cases=examples(t,args.stress)
    refs=[]
    for k,n in cases:
        m=two_slots.minimum_slots(k,n)
        assert two_slots.feasible(k,n,m) and not two_slots.feasible(k,n,m-1)
        refs.append([k,str(n),str(m)])
    subprocess.run([node,"-e",NODE],cwd=ROOT,input=packed(refs).encode("ascii"),check=True)


if __name__=="__main__":
    main()
