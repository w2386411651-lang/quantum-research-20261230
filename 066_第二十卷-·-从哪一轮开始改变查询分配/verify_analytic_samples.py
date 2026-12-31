"""Check reported values of P(3)-P(2) with explicit error bounds."""
from verify_analytic_short import A,Q,verify

def checks():
    for J,K,b,e in [(3,68,103356,-16),(4,68,157635,-16),
                    (3,69,-325532,-17),(4,69,-560521,-17),
                    (3,273,-712078,-19),(4,273,-781564,-16),
                    (3,274,0,0),(4,274,-779203,-16)]:
        t=Q(1,K)
        p=[]
        for q in (2,3):
            z=Q(1,576*q*q) if q%2 else Q(0)
            if K==68:z=(Q(11,24)-Q(1,12*q))**2
            if J==3 and K>=274:z=None
            n,x=verify(J,t,t,z,z,K==68)
            assert n==1 and x>0
            p.append(x*x/K)
        d=p[1]-p[0]
        if b:assert abs(d*10**(-e)-b)<1
        else:assert z is None and d.contains(0)
        print(J,K,'P(3)-P(2)',d if b else '0 (common optimizer)')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions on')
    checks()
