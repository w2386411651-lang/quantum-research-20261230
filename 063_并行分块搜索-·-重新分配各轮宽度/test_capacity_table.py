"""Cross-check the phase criterion and the offline slot calculator."""
import json
from fractions import Fraction as Q
from capacity_lookup import LIMIT, TABLE, EXCEPTIONS, minimum_slots, _parse
from verify_capacity_grid import U, I, calc, certify, psi

def outward(text):
    x,y=text.split('.')
    assert len(y)==15
    v=int(x+y)*(U//10**15)
    return I(v,v+U//10**15)

def main():
    if not __debug__: raise SystemExit('Keep assertions enabled')
    data=json.loads(TABLE.read_text(encoding='utf-8'))
    A,B,L=calc(certify())
    lo=U
    eps=Q(int(data['epsilon_floor_2080']),10**2080)
    cases=set(range(1,512)) | {10**i for i in range(1001)}
    for row in data['candidates']:
        t=outward(row['phase'])
        r=outward(row['gap'])
        n=int(row['n'])
        assert 10**40<=n<=LIMIT and r.lo>0 and r.hi<3*U//100
        diff=psi(A,B,t)-L*r+I(-U//10**18,U//10**18)
        assert diff.lo*diff.hi>0
        lo=min(lo,abs(diff.lo),abs(diff.hi))
        assert (diff.lo>0)==row['extra']==int(n in EXCEPTIONS)
        assert int(row['slots'])==minimum_slots(n)
        cases.update([n-1,n,n+1])
    for i in range(1001):
        assert _parse('10^'+str(i))==10**i
    for n in cases:
        raw=n*eps
        assert raw.numerator % raw.denominator
        assert minimum_slots(_parse(str(n)))==n-(-raw.numerator//raw.denominator)+int(n in EXCEPTIONS)
    for bad in (0,-1,True,2.,LIMIT+1,'213'):
        try: minimum_slots(bad)
        except ValueError: pass
        else: raise AssertionError(bad)
    assert len(data['candidates'])==52 and len(EXCEPTIONS)==24
    assert [sum(n<=10**i for n in EXCEPTIONS) for i in (40,41,100,300,500,700,900,1000)]==[0,1,2,6,10,16,21,24]
    print('PASS: all 52 signs, 24 exceptions,', len(cases), 'lookup tests, min separation >=', lo//(U//10**10),'x 1e-10')

if __name__=='__main__': main()
