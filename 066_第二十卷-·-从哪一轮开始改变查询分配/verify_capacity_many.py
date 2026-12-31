"""Exact two-sided bounds from capacity-many.md; no floating point, Python 3.9+.

python verify_capacity_many.py 10000 3 10000 9/10
python verify_capacity_many.py 11 2 13 --slots 14
python verify_capacity_many.py --selftest
"""
from dataclasses import dataclass
from fractions import Fraction as Q
import argparse


def nonpositive(x,y,r):
    """Compare x + y sqrt(r) with zero.  r >= 0."""
    if not y or not r:
        return x<=0
    if y>0:
        return x<0 and x*x>=y*y*r
    return x<=0 or x*x<=y*y*r


@dataclass(frozen=True)
class Gap:
    # sqrt((K-1)/K) times (a + b sqrt(r))/(c + d sqrt(r)).
    # The denominator is positive in every use below.
    K: int
    a: Q
    b: Q
    r: Q
    c: Q = Q(1)
    d: Q = Q(0)

    def meets(self,A):
        """Whether 1 - max(0, gap)^2 >= A, including equality."""
        a,b,r,c,d = self.a,self.b,self.r,self.c,self.d
        if nonpositive(a,b,r):
            return True
        z = Q(self.K,self.K-1)*(1-A)
        x = a*a+b*b*r-z*(c*c+d*d*r)
        y = 2*(a*b-z*c*d)
        return nonpositive(x,y,r)


def angle(c,T):
    """Return cos(T beta), sin(T beta)/sin(beta), or None at saturation."""
    u,v = Q(1),Q(0)
    s = 1-c*c
    for bit in bin(T)[2:]:
        u,v = 2*u*u-1,2*u*v
        if u<=0:
            return None
        if bit=='1':
            u,v = c*u-s*v,c*v+u
            if u<=0:
                return None
    return u,v


def validate(K,T,n):
    if any(type(x) is not int for x in (K,T,n)) or K<2 or T<1 or n<1:
        raise ValueError("integers K>=2, T>=1 and n>=1 required")


def target(A):
    if isinstance(A,float):
        raise ValueError("enter target as a rational string, not a float")
    A=Q(A)
    if not 0<=A<=1:
        raise ValueError("target must belong to [0,1]")
    return A


def tests(K,T,n,m):
    """Return predicates for the lower and upper probability bounds, in order."""
    validate(K,T,n)
    if type(m) is not int or m<0:
        raise ValueError("slots must be a nonnegative integer")
    if m==0:
        base=lambda a: a*K<=1
        return base,base
    c = 1-Q(2*m,K*n)
    pair = angle(c,T) if c>0 else None
    if pair is None:
        return lambda a: True,lambda a: True
    C,S = pair
    s = 1-c*c
    k = K-1
    J = c*S-C
    frac = Q(m%n,n)
    R = 4*frac*(1-frac)/(K*s)
    assert C*C+s*S*S==1 and 0<=R<=1 and S>0 and J>=0
    # U bounds the signed gap from above and gives the lower probability.
    u = Gap(K,C,-S/k,k*s*(1-R))
    a = Gap(K,C+R*S*s/2,-S/k,k*s)
    b = Gap(K,C*J-S*S*s*(1-R/2),S*(C-J/k),k*s,J,S)
    return u.meets,lambda x: a.meets(x) or b.meets(x)


def bracket(K,T,n,A=1):
    """Certified inclusive bounds on the smallest sufficient per-round budget."""
    validate(K,T,n)
    A = target(A)
    if K*A<=1:
        return 0,0
    def locate(index):
        # Index 1 preserves a certified failure at lo.
        # Index 0 preserves a certified success at hi.
        # Neither surrogate needs to be monotone.
        lo,hi = 0,(K*n+1)//2
        while hi-lo>1:
            mid = (lo+hi)//2
            if tests(K,T,n,mid)[index](A):
                hi = mid
            else:
                lo = mid
        return hi
    left,right = locate(1),locate(0)
    assert left<=right
    return left,right


def lower_int(meets,scale):
    """Greatest j such that the bound passes j/scale."""
    lo,hi = 0,scale+1
    while hi-lo>1:
        mid = (lo+hi)//2
        if meets(Q(mid,scale)):
            lo = mid
        else:
            hi = mid
    return lo


def probability(K,T,n,m,digits=12):
    """Outer probability bounds, as integers in units of 10**(-digits)."""
    if type(digits) is not int or digits<1:
        raise ValueError("positive number of decimal places required")
    low,high=tests(K,T,n,m)
    den=10**digits
    a,b=lower_int(low,den),lower_int(high,den)
    assert a<=b
    return a,min(b+1,den)


def exact_narrow():
    from full_curve import Curve, NINE
    cases = list(NINE)+[(K,n,m,T-1) for K,n,m,T in NINE]
    cases += [(7,3,1,3),(6,15,4,3),(9,4,1,4),(10,18,5,4),
              (6,20,3,2),(2,9,1,2)]
    for K,n,m,T in cases:
        ans = Curve(K,n,m).at(T)
        low,high = tests(K,T,n,m)
        if ans.meets(1):
            assert high(Q(1))
        else:
            den = 10**15
            a = lower_int(ans.meets,den)
            assert not low(Q(a,den)) and high(Q(a+1,den))
    print("PASS:",len(cases),"full-curve examples")


def exact_wide():
    from contextlib import redirect_stdout
    from io import StringIO
    from verify_wide import U,certify
    from verify_wide_scale import certify as scale
    from verify_wide_large import narrow,TARGETS
    from verify_capacity_eleven import N_BLOCK,EXTRA
    with redirect_stdout(StringIO()):
        cases=[(32,4,5,3,certify(0))]
        for a in (*range(5),*range(6,11),12,13,14,15):
            if a<12:
                K,b = ((12,10),(11,13))[a//6]
                q = a%6+1
            else:
                K,b,q = ((12,10,143),(12,10,144),(11,13,51),(11,13,52))[a-12]
            cases.append((K,b*q,(b+1)*q,2,scale(a)))
        for a,(K,b,q,_) in enumerate(TARGETS):
            cases.append((K,b*q,(b+1)*q,2,narrow(a)))
    for K,n,m,T,a in cases:
        low,high = tests(K,T,n,m)
        assert not low(Q(a.lo,U)) and high(Q(a.hi,U))
    print("PASS:",len(cases),"wide optima inside bounds")
    a,b = bracket(11,2,N_BLOCK)
    assert a<=N_BLOCK+EXTRA+1<=b
    print("41-digit exception: width",b-a)


def threshold_checks():
    from full_curve import Curve
    from verify_capacity_narrow import one
    count = tight = 0
    for K in range(2,66):
        for n in (1,3,10,1000):
            q = n*one(K)
            exact = -(-q.numerator//q.denominator)
            a,b = bracket(K,1,n)
            assert a<=exact<=b
            count += 1
            tight += a==b
    print("PASS:",count,"one-round capacities; exact matches",tight)
    count = tight = includes = 0
    for K in (2,3,4,7,10,11,32,64):
        for n in (1,2,4,7,13,17):
            curves = [Curve(K,n,m) for m in range(1,n+1)]
            for T in (1,2,3,6,10):
                rows = [(c.at(T),*tests(K,T,n,m)) for m,c in enumerate(curves,1)]
                for A in (Q(1,2),Q(9,10),Q(99,100),Q(1)):
                    answer = 0 if K*A<=1 else n+1
                    for m,(ans,low,high) in enumerate(rows,1):
                        ok = ans.meets(A)
                        assert low(A)<=ok<=high(A), (K,T,n,m,A)
                        if ok:
                            answer = min(answer,m)
                        count += 1
                    a,b = bracket(K,T,n,A)
                    if answer<=n:
                        assert a<=answer<=b
                        includes += 1
                        tight += a==b
                    else:
                        assert b>n
    print("PASS:",count,"rational comparisons;",includes,
          "known capacities; exact matches",tight)


def angular(K,T,n,A):
    """ceil(n*a) from the global-angle necessary condition in (13)."""
    lo,hi = 0,(K*n+1)//2
    while hi-lo>1:
        m = (lo+hi)//2
        c = 1-Q(2*m,K*n)
        pair = angle(c,T)
        ok = True
        if pair:
            C,S = pair
            ok = Gap(K,C,-S/(K-1),(K-1)*(1-c*c)).meets(A)
        if ok:
            hi = m
        else:
            lo = m
    return hi


def large():
    from math import isqrt
    for K in (100,1000,10000,100000,10**6,10**8):
        for T,A in ((2,Q(1)),(3,Q(9,10)),(5,Q(1))):
            n = 10**6
            a,b = bracket(K,T,n,A)
            base = angular(K,T,n,A)
            delta = Q(n*n)/(4*min(K*A,K-1))
            root = isqrt(delta.numerator//delta.denominator)
            coarse = root+int(root*root<delta)
            assert base<=a<=b<=base+coarse
            print("large",K,T,A,n,a,b,b-a,"above angle",a-base,b-base,
                  "coarse width",coarse)


def selftest():
    exact_narrow()
    exact_wide()
    threshold_checks()
    large()


def fixed(value, digits):
    base = 10**digits
    return f"{value//base}.{value%base:0{digits}d}"


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("K", nargs="?", type=int, help="number of blocks")
    parser.add_argument("T", nargs="?", type=int, help="number of rounds")
    parser.add_argument("n", nargs="?", type=int, help="addresses per block")
    parser.add_argument("A", nargs="?", default="1", help="rational target, e.g. 9/10")
    parser.add_argument("--slots", type=int, help="also bound success at this budget")
    parser.add_argument("--digits", type=int, default=12, help="outward decimal places")
    parser.add_argument("--selftest", action="store_true", help="reproduce local checks")
    args = parser.parse_args()
    if args.selftest:
        if not __debug__:
            parser.error("run checks without -O")
        selftest()
        return
    if None in (args.K,args.T,args.n):
        parser.error("supply K T n [A] or --selftest")
    try:
        K,T,n = args.K,args.T,args.n
        A = target(args.A)
        if args.digits<1:
            raise ValueError("digits must be positive")
        a,b = bracket(K,T,n,A)
        print("K =",K,"T =",T,"n =",n,"A =",A)
        print("minimum slots:",a if a==b else f"[{a}, {b}]","width =",b-a)
        m = args.slots
        if m is not None:
            x,y = probability(K,T,n,m,args.digits)
            print(f"optimal success at m={m}: [{fixed(x,args.digits)}, "
                  f"{fixed(y,args.digits)}]")
            low,high = tests(K,T,n,m)
            result = ("guaranteed" if m>=b or low(A)
                      else "impossible" if m<a or not high(A)
                      else "undecided")
            print("target at given budget:",result)
    except (ValueError,ZeroDivisionError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
