"""Compare exact thresholds to the fixed grouping baseline. Uses exact.py from volume I."""
import csv
from fractions import Fraction as Q
from parallel_curve import Curve
from exact import solve

def scan():
    if not __debug__:raise SystemExit('keep assertions enabled')
    with open('grouping.csv','w',newline='',encoding='utf-8') as fh:
        w=csv.writer(fh)
        w.writerow('K b n m target type parallel fixed_group'.split())
        for K in [3,4,8,16,5,6,7,11,32]:
            for b in range(2,1025):
                c=Curve(K,K*b,K)
                assert c.valid
                for target in [Q(1),Q(9,10)]:
                    t=c.first(target)
                    assert c.at(t).admits(target) and not c.at(t-1).admits(target)
                    assert not solve(K,b,t-1).meets(target)
                    j=t
                    while not solve(K,b,j).meets(target):j+=1
                    split='development' if K in (3,4,8,16) else 'check'
                    w.writerow([K,b,K*b,K,target,split,t,j])

if __name__=='__main__':scan()
