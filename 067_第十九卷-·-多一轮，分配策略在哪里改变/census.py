"""Exact zero-error depth census for the original 27,750 cases. Outputs a new CSV."""
from full_curve import Curve, NINE
from single_rational import Curve as Single
from parallel_curve import Curve as Bound
from collections import Counter
import csv
def main():
    if not __debug__:raise SystemExit('keep assertions on')
    answers={(K,n,m):t for K,n,m,t in NINE}
    stats=Counter()
    with open('census.csv','w',encoding='utf-8',newline='') as data:
        w=csv.writer(data)
        w.writerow(['K','n','m','envelope','general','one_block','initially_undecided','transition'])
        for K in [3,4,8,16,5,6,7,11,32,10]:
            for n in range(2,76):
                for m in range(1,n):
                    s=Single(K,n,m)
                    c=Curve(K,n,m)
                    b=Bound(K,n,m)
                    general=c.first()
                    one=s.first()
                    lo=b.first(1)
                    key=K,n,m
                    assert lo<=general<=one<=lo+1,key
                    assert c.at(general).meets(1) and not c.at(general-1).meets(1)
                    assert s.at(one).meets(1) and not s.at(one-1).meets(1)
                    transition='single' if m==1 else 'envelope'
                    if m>1 and c.l+1<c.G:
                        transition=c.at(c.l+1).branch
                    stats[transition]+=1
                    known=key in answers
                    stats['cases']+=1
                    stats['savings']+=one-general
                    stats['rejected_envelope']+=general-lo
                    if known:
                        stats['prior_undecided']+=1
                        assert general==answers[key]
                    w.writerow([K,n,m,lo,general,one,int(known),transition])
    assert stats['prior_undecided']==9 and stats['cases']==27750
    print('PASS',dict(stats))
if __name__=='__main__':main()
