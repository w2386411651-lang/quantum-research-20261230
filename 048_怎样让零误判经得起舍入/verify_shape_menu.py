"""Exact finite menu checks using only rational arithmetic."""
from fractions import Fraction as F
from itertools import combinations
def B(e,k):return e if k>=2*e else k*(10*e-k)/(4*e+6*k)
def cover(pairs):
    total=old=F(0)
    for a,b in sorted(pairs):
        total+=max(0,b-max(old,a))
        old=max(old,b)
    return total
def main():
    if not __debug__: raise SystemExit("keep assertions enabled")
    cases=0
    for e in [F(1,10),F(1,4),F(1,2),F(3,4),F(9,10)]:
        for m in [F(1,20),F(1,5),F(2,5),F(9,10),F(7,5),F(2)]:
            def g(t):
                if 2*t<=m:return e*t
                k=(10*m-4*t)/(m+6*t)
                assert m<=k<=2 and m*B(1,k)/k==t
                return m*B(e,k)/k
            end=min(e,B(1,m))
            for r in range(1,5):
                grid=[end*i/16 for i in range(1,17)]
                vals=[(g(t),t) for t in grid]
                lower=0
                for t in grid:
                    nxt=t
                    plan=[]
                    for _ in range(r):
                        x=g(nxt)
                        plan.append((x,nxt))
                        nxt=x
                    assert cover(plan)==t-nxt
                    lower=max(lower,t-nxt)
                # Check concavity along the grid.
                def objective(t):
                    y=t
                    for _ in range(r): y=g(y)
                    return t-y
                scores=list(map(objective,[F(0)]+grid))
                slopes=[y-x for x,y in zip(scores,scores[1:])]
                assert all(x>=y for x,y in zip(slopes,slopes[1:]))
                # On a finite grid of top endpoints the optimal contiguous
                # construction is allowed to use real lower endpoints.
                for items in combinations(vals,r):
                    assert cover(items)<=lower
                    cases+=1
                if m>=2*e:assert lower==e*(1-e**r)
    print(cases,"rational grid menus compared with contiguous constructions")
if __name__=="__main__":main()
