"""Recreate or compare the 6,109-case exact-round table. Default never writes."""
import argparse,csv
from pathlib import Path
from verify_wide_relax import DEVELOPMENT, CROSS_CHECK, thresholds,verify_saturated_pair

def table():
    yield ['group','K','n','m','relaxed','full_speed','exact','fits','strict_budgets','proof']
    for group,sizes in [('dev',DEVELOPMENT),('check',CROSS_CHECK)]:
        for K in sizes:
            for n in range(2,13):
                for m in range(n+1,K*n//2+1):
                    x=thresholds(K,n,m)
                    exact=x.guaranteed()
                    if exact is None:
                        assert (K,n,m)==(12,9,11)
                        exact=verify_saturated_pair()
                        proof='explicit'
                    elif x.relaxed==x.fast:proof='coincide'
                    else:
                        assert x.ratio_fits
                        proof='prefix'
                    strict=max(0,x.relaxed-3) if not x.ratio_fits else 0
                    assert exact==x.relaxed
                    yield [group,*map(str,(K,n,m,x.relaxed,x.fast,exact,int(x.ratio_fits),strict)),proof]

def main():
    if not __debug__:raise SystemExit("Keep assertions enabled.")
    p=argparse.ArgumentParser()
    p.add_argument('--create',action='store_true',help='Create new wide.csv in current directory')
    a=p.parse_args()
    rows=list(table())
    assert len(rows)==6110
    assert sum(1 for row in rows[1:] if row[-1]!='coincide')==5
    assert sum(int(row[-2]) for row in rows[1:])==166
    if a.create:
        with open('wide.csv','x',encoding='utf8',newline='') as f:csv.writer(f).writerows(rows)
    else:
        with Path(__file__).with_name('wide.csv').open(encoding='utf8',newline='') as f:
            assert rows==list(csv.reader(f))
    print('PASS: 6109 rows / 5 gaps / 166 strict budget witnesses')

if __name__=='__main__':main()
