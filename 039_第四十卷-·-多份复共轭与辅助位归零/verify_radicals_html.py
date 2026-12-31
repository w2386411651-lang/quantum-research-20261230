"""Check the offline one-query mean refusal page.

Python 3.11+, standard library only. With Node.js installed:
python -B verify_radicals_html.py --require-node
Keep radicals.html in the same directory. No browser or network is used.
The modular certificates are checked directly. The general quantitative
specialization theorem and the query-model reduction are proved in the text.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from html.parser import HTMLParser
from math import comb,factorial,isqrt,prod
from pathlib import Path
import json
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
XUNIT,PROB = 10**20,10**16


class LocalPage(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = {}
        self.refs = set()
        self.stack = []
        self.scripts = {}
        self.style = ""
        self.policy = ""

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        assert tag not in {"link", "img", "form", "object", "iframe", "base", "embed"}
        assert not {"src", "srcset", "action", "data", "poster"} & attrs.keys()
        assert not any(a.startswith("on") for a in attrs)
        if "id" in attrs:
            key = attrs["id"]
            assert key not in self.ids
            self.ids[key] = attrs
        if "href" in attrs:
            assert attrs["href"].startswith("#")
            self.refs.add(attrs["href"][1:])
        for k in ("for", "aria-describedby", "aria-labelledby"):
            self.refs.update(attrs.get(k, "").split())
        if tag == "meta" and attrs.get("http-equiv") == "Content-Security-Policy":
            self.policy = attrs["content"]
        if tag == "script":
            self.key = attrs.get("type", "main")
            assert self.key not in self.scripts
            self.scripts[self.key] = ""
        if tag not in ("meta", "input", "br"):
            self.stack.append(tag)

    def handle_endtag(self, tag):
        assert self.stack.pop() == tag

    def handle_data(self, data):
        if self.stack and self.stack[-1] == "textarea":
            self.ids["tail"]["value"] = data
        if self.stack and self.stack[-1] == "script":
            self.scripts[self.key] += data
        if self.stack and self.stack[-1] == "style":
            self.style += data


def read_page():
    source = (ROOT / "radicals.html").read_text(encoding="utf-8")
    page = LocalPage()
    page.feed(source)
    page.close()
    assert not page.stack and page.refs <= page.ids.keys()
    assert "default-src 'none'" in page.policy and "base-uri 'none'" in page.policy
    assert "form-action 'none'" in page.policy
    assert not re.search(r"@import|url\s*\(", page.style, re.I)
    assert set(page.scripts) == {"main","application/json"}
    code = page.scripts["main"]
    assert not re.search(r"fetch|XMLHttpRequest|WebSocket|innerHTML|eval\(|https?://", code)
    for name in re.findall(r'(?:\$|show|attr|click)\("(\w+)"(?:,|\))', code):
        assert name in page.ids, name
 for word in ("一次查询","平均拒答","外包","伽罗瓦群","
                 "代数次数","不判定当前","O(√B log B)","消元","上界"):
        assert word in source, word
    assert "BigInt(" in code and "sqrtInt(" in code and "Math.sqrt" not in code
    return page


def trim(xs):
    while len(xs)>1 and xs[-1]==0:
        xs.pop()
    return xs


def times(f,g):
    a = [0]*(len(f)+len(g)-1)
    for i,u in enumerate(f):
        for j,v in enumerate(g):
            a[i+j] += u*v
    return trim(a)


def minus(f,g):
    h = f+[0]*max(0,len(g)-len(f))
    for i,x in enumerate(g):
        h[i] -= x
    return trim(h)


def sign_product(A,tail,X):
    """Evaluate the product over signs at a fixed integer X, never using floats."""
    S = sum(tail)
    roots = [m*m*(j*j*X+j*A) for j,m in Counter(tail).items()]
    roots.append((S-2)**2*(X+1))
    # The polynomial f is in an auxiliary Y. Add sqrt(v) via
    # f(Y+sqrt(v)) f(Y-sqrt(v)) = even(Y)^2 - v*odd(Y)^2.
    f = [0,1]
    for v in roots:
        even,odd = [0]*len(f),[0]*len(f)
        for j,y in enumerate(f):
            for k in range(j+1):
                out = odd if k%2 else even
                out[j-k] += y*comb(j,k)*v**(k//2)
        f = minus(times(even,even),[v*z for z in times(odd,odd)])
    return sum(a*(A+S-2)**j for j,a in enumerate(f))


def polynomial(A,tail):
    d = 2**len(set(tail))
    diffs = [sign_product(A,tail,x) for x in range(d+1)]
    f,falling = [0],[1]
    for k in range(d+1):
        q,rem = divmod(diffs[0],factorial(k))
        assert rem==0
        f = minus(f,[-q*z for z in falling])
        diffs = [b-a for a,b in zip(diffs,diffs[1:])]
        falling = times(falling,[-k,1])
    assert sum(a*(-1)**i for i,a in enumerate(f))==sign_product(A,tail,-1)
    return f


def remainder(f,g,p):
    h = trim([z%p for z in f])
    inverse = pow(g[-1],-1,p)
    while h!=[0] and len(h)>=len(g):
        c = h[-1]*inverse%p
        for j,z in enumerate(g):
            h[j-len(g)] = (h[j-len(g)]-c*z)%p
        trim(h)
    return h


def common_degree(f,g,p):
    while g!=[0]:
        f,g = g,remainder(f,g,p)
    return len(f)-1


def cycle_type(poly,p):
    """Check squarefree reduction and count factor degrees using X^(p^i)-X."""
    assert p>=2 and all(p%k for k in range(2,isqrt(p)+1))
    f = [x%p for x in poly]
    deriv = trim([i*a%p for i,a in enumerate(f)][1:])
    assert f[-1] and common_degree(f,deriv,p)==0
    u = [0,1]
    cycles = []
    for i in range(1,len(f)):
        w,n = [1],p
        while n:
            if n%2:
                w = remainder(times(w,u),f,p)
            u = remainder(times(u,u),f,p)
            n //= 2
        u = w
        count = common_degree(f,minus(u,[0,1]),p)
        count -= sum(j for j in cycles if i%j==0)
        assert count>=0 and count%i==0
        cycles.extend([i]*(count//i))
        if sum(cycles)==len(f)-1:
            return cycles
    raise AssertionError("incomplete cycle type")


def gate(tail):
    """Compute floor((sum sqrt(j))^2) by cross terms, including repeated ones."""
    if not tail:
        return None
    scale = 10**90
    groups = sorted(tail.items())
    lower = sum(m*m*j for j,m in groups)*scale
    upper = lower
    for i,(a,n) in enumerate(groups):
        for b,m in groups[:i]:
            target = a*b*scale**2
            x = isqrt(target)
            lower += 2*m*n*x
            upper += 2*m*n*(x+(x*x != target))
    assert lower//scale==upper//scale
    return lower//scale


def certificates(refs):
    actual = [(e["A"],tuple(e["tail"]),e["d"]) for e in refs]
    assert actual==[(18,(3,2,1),7), (27,(3,2,1,1),8),
                    (27,(4,3,2),8), (38,(4,3,2,1),15)]
    assert [A+sum(t) for A,t,_ in actual]==[24,34,36,48]
    for e,(A,t,d) in zip(refs,actual):
        assert gate(Counter(t))==A-1
        poly = polynomial(A,t)
        assert len(poly)-1==d
        # A full cycle, one fixed point and a (d-1)-cycle, and an element
        # with one 2-cycle and all other cycles odd imply the full S_d.
        assert len(e["pr"])==3
        (pa,first),(pb,second),(pc,third) = e["pr"]
        assert len({pa,pb,pc})==3
        assert first==[d] and second==[1,d-1]
        assert [a for a in third if a%2==0]==[2]
        period = prod(p for p,_ in e["pr"])
        follow = polynomial(A+period,t)
        for prime,expected in e["pr"]:
            assert cycle_type(poly,prime)==expected
            assert cycle_type(follow,prime)==expected
        print("PASS: N =",A+sum(t),"degree",d,"modular profiles",first,second,third)


def partitions(n,limit=None):
    if n==0:
        yield ()
        return
    for j in range(1,min(n,limit or n)+1):
        for t in partitions(n-j,j):
            yield (j,)+t


def root_sign(A,tail,x):
    """Sign of the unsquared equation at an exactly rational X."""
    S = sum(n*m for n,m in tail.items())
    D = 10**145
    lower = upper = 0
    def interval(t):
        p,d = t.as_integer_ratio()
        u = isqrt((p*D*D)//d)
        return u,u+(u*u*d!=p*D*D)
    # Use the form v_i sqrt(X+A/j_i) from the growth theorem.
    for j,m in tail.items():
        a,b = interval(x+Q(A,j))
        lower += m*j*a
        upper += m*j*b
    a,b = interval(x+1)
    lower += (S-2)*a
    upper += (S-2)*b
    C = (A+S-2)*D
    assert upper<C or lower>C or upper==lower==C
    return (lower>C)-(upper<C)


def test_inputs(refs):
    items = [(p[0],Counter(p[1:])) for n in range(1,25) for p in partitions(n)]
    assert len(items)==7337
    for e in refs:
        a,t = e["A"],Counter(e["tail"])
        period = prod(p for p,_ in e["pr"])
        for v in (a-1,a,a+1,a+period,a+2*period,10**15):
            items.append((v,t))
    for t in ({2:1,8:1}, {2:3}, {4:1,9:1,1:1}, {1:1}, {1:2},
              {1:1000000}, {2:1,1:999998}, {999999:1,1:1},
              {i:1 for i in range(1,33)}, {i:2 for i in range(1,33)},
              {2:600,8:500,18:1000,32:1}):
        h = gate(t)
        for a in (max(t),max(h-1,max(t)),h,h+1,h+2,10**15):
            items.append((a,Counter(t)))
    payload = []
    for A,t in items:
        S = sum(n*m for n,m in t.items())
        N = A+S
        f = gate(t)
        first = max(f+1,5-S) if t else None
        raw = "+".join(str(n) if m==1 else f"{n}×{m}" for n,m in sorted(t.items()))
        if not t:
            branch = "single"
        elif N<=4:
            branch = "tiny"
        elif A<=f:
            branch = "uniform"
        elif t=={1:1} or t=={2:1}:
            branch = "perfect"
        elif len(t)==1 and 1 in t:
            branch = "units"
        else:
            branch = "root"
        degree = 1 if branch!="root" else None
        for e in refs:
            if t==Counter(e["tail"]) and A>=e["A"]:
                period = prod(p for p,_ in e["pr"])
                if (A-e["A"])%period==0:
                    degree=e["d"]
        upper = 2**len(t)-int(t.get(1)==1 and len(t)>=2)
        payload.append([str(A),raw,f,first,branch,degree,upper])
    return items,payload


def check_numeric(A,t,answer):
    S = sum(n*m for n,m in t.items())
    N = A+S
    f = gate(t)
    (l,u),root = answer
    lo,hi = Q(int(l),PROB),Q(int(u),PROB)
    assert 0<=lo<=hi<=1 and (hi-lo)*PROB<=2
    if not S or N<=4 or S==1:
        assert lo==hi==0
    elif A<=f:
        assert lo<=1-Q(4,N)<=hi
    else:
        # Including the cases where the page uses a direct rational formula.
        def X(R):
            return (1-R)*A*N/4-A
        assert root_sign(A,t,X(lo))>=0
        assert X(hi)<0 or root_sign(A,t,X(hi))<=0
        if root is not None:
            left,right = map(int,root)
            assert 0<=left<=right<=left+1
            assert root_sign(A,t,Q(left,XUNIT))<=0<=root_sign(A,t,Q(right,XUNIT))


DOM = r"""
class Element {
  constructor(attrs={}){
    this.attrs=attrs;
    this.value=attrs.value||"";
    this.textContent="";
    this.hidden="hidden" in attrs;
    this.disabled=false;
    this.events={};
    this.style={};
    this.children=[];
  }
  setAttribute(k,v){this.attrs[k]=String(v);}
  addEventListener(k,f){this.events[k]=f;}
  appendChild(e){this.children.push(e);return e;}
  replaceChildren(){this.children=[];}
  click(){if(!this.disabled)this.events.click();}
  focus(){this.focused=true;}
  scrollIntoView(){this.scrolled=true;}
}
const elements={};
for(const [id,attrs] of Object.entries(input.ids))elements[id]=new Element(attrs);

elements.examples.textContent=JSON.stringify(input.refs);
const document={
  getElementById(id){if(!elements[id])throw Error("unknown id "+id);return elements[id];},
  createElement(){return new Element();}
};
"""


TESTS = r"""
const check=(value,msg)=>{if(!value)throw Error(msg);};
const txt=id=>$(id).textContent;
const pressed=id=>$(id).attrs["aria-pressed"]==="true";
const pick=id=>$(id).click();
const fill=(id,val,event="input")=>{$(id).value=String(val);$(id).events[event]();};
const select=(id,val)=>fill(id,val,"change");
function assertValid(){
  check($("error").hidden&&!$("bar").hidden&&!$("fields").hidden&&!$("numeric").hidden,"expected valid input");
}
function preset(j){$("presets").children[j].click();assertValid();}
check($("presets").children.length===4&&$("compare").children.length===4,"samples");
assertValid();
check(current.N===24n&&current.degree===7n,"default degree");
for(const [i,e] of input.refs.entries()){
  preset(i);
  check($("presets").children[i].attrs["aria-pressed"]==="true","preset selection");
  check(current.cert&&Number(current.degree)===e.d,"certified degree");
  check($("primes").children.length===3&&txt("certText").includes("S"+e.d),"modular group");
  check(txt("degree")===e.d+" 次 · 已确定","degree label");
  pick("before");
  check(current.A===BigInt(e.A-1)&&current.branch==="uniform"&&current.degree===1n,"below threshold");
  pick("after");
  check(current.A===BigInt(e.A)&&current.branch==="root"&&current.cert,"above threshold");
  pick("jump");
  check(current.A===BigInt(e.A)*1n+BigInt(e.pr.reduce((p,z)=>p*z[0],1))&&current.cert,"next congruence");
  pick("minus");
  check(!current.cert&&current.degree===null&&txt("degree").startsWith("≤"),"no extrapolation");
  pick("plus");
  check(current.cert,"stepper");
  fill("slider",e.A);
  check(current.A===BigInt(e.A),"slider");
}
preset(0);pick("oneMore");
check(current.A===18n&&current.tail.singles===2n&&current.tail.r===3&&current.upper===8n,"singletons share a class");
pick("after");check(current.N===34n&&current.cert,"second record");
pick("join");check(current.tail.S===7n&&current.tail.r===1,"merge");
pick("unit");check(current.tail.singles===7n&&current.branch==="uniform","split");
pick("after");check(current.A===50n&&current.branch==="units","split threshold");
fill("largest",7);fill("tail","３、３ + 2*２");pick("join");
check(current.A===10n&&current.N===17n,"merge reorders blocks");
fill("tail","");check(current.branch==="single","single block");
fill("tail","1");check(current.branch==="perfect","two blocks");
fill("tail","8 + 2");
check(current.cut.floor===18n,"exact integer gate");
fill("largest",18);
check(current.branch==="uniform","equality");
pick("plus");check(current.branch==="root","strict crossing");
for(const raw of ["0","-2","1×0","2×−2","2.5",",2","1++3","1+","2e3","1×1000001",
                  Array.from({length:33},(_,i)=>i+1).join(" ")]){
  fill("tail",raw);
  check(!$("error").hidden&&$("bar").hidden&&$("fields").hidden&&$("numeric").hidden,"bad tail "+raw);
  check(txt("rate")==="—"&&txt("degree")==="—"&&current===null,"clear previous answer");
}
preset(0);
for(const raw of ["","0","1","-3","18.5","1e5","1,000","1000000000000001"]){
  fill("largest",raw);check(!$("error").hidden&&current===null,"bad A "+raw);
}
preset(0);
const results=[];
for(const [A,tail,f,first,branch,degree,upper] of input.rows){
  setShape(tail,A);assertValid();
  const q=current;
  check(q.branch===branch&&$("result").attrs["data-branch"]===branch,"branch "+A+" / "+tail);
  check(q.upper===BigInt(upper)&&q.degree===(degree===null?null:BigInt(degree)),"degree "+tail);
  check(f===null?q.cut===null:(q.cut.floor===BigInt(f)&&q.cut.first===BigInt(first)),"gate "+A+" / "+tail);
  check(txt("degree").startsWith(degree===null?"≤ ":String(degree)+" 次"),"unjustified degree label");
  check((branch==="root")===(q.root!==null),"root indicator");
  check(txt("interval").includes(interval(q.bounds[0],q.bounds[1],16)),"visible numerical bracket");
  check(!txt("rate").includes("NaN")&&txt("rate").includes("%"),"rate");
  results.push([q.bounds.map(String),q.root?q.root.map(String):null]);
}
JSON.stringify(results);
"""


def interactions(page,refs,require_node):
    node = shutil.which("node")
    if not node:
        if require_node:
            raise SystemExit("Node.js is required by --require-node.")
        print("SKIP: Node.js missing. Only Python and markup checks ran.")
        return
    items,rows = test_inputs(refs)
    payload = dict(ids=page.ids,refs=refs,rows=rows)
    code = DOM+"\n"+page.scripts["main"]+"\n"+TESTS
    runner = ("const input="+json.dumps(payload,allow_nan=False)+";\n"
              "const result=require('node:vm').runInNewContext("+json.dumps(code)
              +",{input},{timeout:50000,contextCodeGeneration:{strings:false,wasm:false}});\n"
              "process.stdout.write(result);")
    proc = subprocess.run([node,"-"],input=runner,encoding="utf-8",text=True,
                          capture_output=True,timeout=65)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2500:])
    answers = json.loads(proc.stdout)
    assert len(answers)==len(items)
    for i,((a,t),answer) in enumerate(zip(items,answers)):
        try:
            check_numeric(a,t,answer)
        except AssertionError:
            print("Numerical discrepancy",i,a,t,answer)
            raise
    print("PASS: Node.js controls, all 7337 partitions through N=24,",
          len(items)-7337,"additional boundary and family checks. Numerical intervals certified.")


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-node",action="store_true",help="Require JavaScript tests.")
    opts = parser.parse_args()
    page = read_page()
    refs = json.loads(page.scripts["application/json"])
    certificates(refs)
    interactions(page,refs,opts.require_node)


if __name__=="__main__":
    main()
