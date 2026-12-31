"""Offline interval solver for two families of two-round partial search."""
import argparse
from contextlib import redirect_stdout
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from io import StringIO
from verify_wide import I, U, C, RAD
from verify_wide_scale import CENTERS, certify, blockpair
from verify_wide_uniform import small
from verify_wide_plateau import single

LIMIT=10**12
FAMILIES={11:(13,11),12:(10,5)}

class Unresolved(Exception):
    """The certificate did not separate one of the required signs."""

@dataclass
class Result:
    K:int
    q:int
    j:int
    count:int
    P:I
    alpha:I
    plateau:object
    @property
    def n(self):
        return FAMILIES[self.K][0]*self.q
    @property
    def m(self):
        return self.n+self.q
    def allocation(self,r):
        return self.q+r,self.n-r

@lru_cache(None)
def continuous(K):
    n,c=FAMILIES[K]
    with redirect_stdout(StringIO()):
        v=certify(c)
    x=CENTERS[c][-1]*(U//C)
    return v,I(x-RAD,x+RAD)

def plateau(K,n,q,j,X,d):
    # q already has a certified single sector. Test both sides of the last
    # multiplier, reusing its potential instead of subtracting probabilities.
    if d.lo*d.hi<=0:return None
    step=1 if d.lo>0 else -1
    def sign(l):
        num=j*l+step
        assert 0<=2*num<=l*q*(n-1)
        v=blockpair(K,n,X+[0],Q(num,l*q),True)
        if v.lo>=0:return True
        if v.hi<0:return False
        raise Unresolved()
    try:
        lo,hi=1,2
        for _ in range(128):
            if not sign(hi):break
            lo,hi=hi,2*hi
        else:return None
        while hi>lo+1:
            mid=(lo+hi)//2
            if sign(mid):lo=mid
            else:hi=mid
        assert sign(lo) and not sign(hi)
        return lo
    except (Unresolved,ArithmeticError,AssertionError):
        return None

def solve(K,q):
    if not __debug__:raise SystemExit("请开启 Python 断言。")
    if type(q)!=int or K not in FAMILIES or not 1<=q<=LIMIT:
        raise ValueError("块数只能选 11 或 12，倍数需为 1 到 1000000000000 之间的整数。")
    n,c=FAMILIES[K]
    _,x=continuous(K)
    y=x*q
    j=(y.lo+U//2)//U
    d=y-j
    if q>=64 and j>=1 and d.lo<=U//50 and d.hi>=-U//50:
        try:
            P,X=single(K,n,c,q,j)
        except (ArithmeticError,AssertionError,StopIteration):
            pass
        else:
            return Result(K,q,j,1,P,I(0,0),plateau(K,n,q,j,X,d))
    try:
        P,m,j=small(K,n,c,q)
    except (ArithmeticError,AssertionError,StopIteration) as exc:
        raise Unresolved("未能在当前精度下核验最优解。没有将近似值当作精确结论。") from exc
    return Result(K,q,j,2,P,m,1)

def compare(a,b):
    # Compare b against a. A shared optimal single sector is transferable.
    if a.K==b.K:
        if a.q==b.q:return 0
        if a.count==b.count==1 and a.j*b.q==b.j*a.q:return 0
        if b.q%a.q==0 and a.plateau is not None:
            return int(b.q//a.q>a.plateau)
        if a.q%b.q==0 and b.plateau is not None:
            return -int(a.q//b.q>b.plateau)
    if b.P.lo>a.P.hi:return 1
    if b.P.hi<a.P.lo:return -1
    return None

def closed(Ival,digits):
    unit=U//10**digits
    def fmt(v):
        s=str(abs(v)).zfill(digits+1)
        return ('-' if v<0 else '')+s[:-digits]+'.'+s[-digits:]
    return '['+fmt(Ival.lo//unit)+', '+fmt(-(-Ival.hi//unit))+']'

def report(a):
    print(f"\n{a.K} 块，放大 {a.q} 倍，每块 {a.n} 个位置，每轮 {a.m} 个槽")
    print("两轮最优成功率的严格包围区间",closed(a.P,40))
    print("与连续极限之差 V - P",closed(continuous(a.K)[0]-a.P,44))
    print(f"首轮分配  {a.q} + {a.n}")
    for i in range(a.count):
        r,s=a.allocation(a.j+i)
        m=a.alpha if i else 1-a.alpha
        print(f"末轮分配  {r} + {s}    平均权重",closed(m,18) if a.count==2 else "1")
    if a.plateau is None:
        print("最大无增益倍数未能在当前精度下确定。")
    elif a.plateau==1:
        print("任何大于一的整数乘数都会严格提高成功率。")
    else:
        l=a.plateau
        print(f"再乘 1 到 {l} 的任意整数，成功率都相同。从乘 {l+1} 起均严格高于起始值。")

def main():
    parser=argparse.ArgumentParser(description="严格核验两轮分块搜索的最优成功率。请保留 Python 断言。")
    parser.add_argument("blocks",type=int,nargs="?",choices=(11,12),help="块数")
    parser.add_argument("q",type=int,nargs="?",help="放大倍数")
    parser.add_argument("other",type=int,nargs="?",help="可选的第二个倍数，用于比较")
    p=parser.parse_args()
    try:
        K=p.blocks if p.blocks is not None else int(input("块数（11 或 12）  "))
        q=p.q if p.q is not None else int(input("放大倍数  "))
        other=p.other
        if p.q is None:
            v=input("另一个要比较的倍数（可留空）  ").strip()
            other=int(v) if v else None
        a=solve(K,q)
        report(a)
        if other is not None:
            b=solve(K,other)
            report(b)
            mark={-1:"严格下降",0:"完全相同",1:"严格上升",None:"当前区间重叠，大小未判定"}
            print(f"\n{q} 倍到 {other} 倍，最优成功率{mark[compare(a,b)]}。")
    except (ValueError,Unresolved) as exc:
        parser.exit(2,str(exc)+"\n")

if __name__=='__main__':main()
