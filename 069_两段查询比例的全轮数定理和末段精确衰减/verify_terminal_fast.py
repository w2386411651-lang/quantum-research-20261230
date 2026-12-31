"""Exact finite one-step linkage tests for wide partial search.

Run python -B verify_terminal_fast.py with assertions enabled.
The optional overshoot fallback in all_rounds uses two_slots.feasible.
The cutoff and all other computations need only the standard library.
"""
from fractions import Fraction as Q
from typing import NamedTuple


class Params(NamedTuple):
    rho: Q
    f: Q
    t: Q
    p: Q
    W: Q
    H: Q
    B: Q
    G2: Q
    E: Q


def _data(K, rho):
    """K=None means the limiting parameter t=0."""
    if type(rho) not in (Q, int) or rho < 1:
        raise ValueError('rho must be an integer or Fraction >= 1')
    rho = Q(rho)
    if K is not None and (type(K) is not int or K <= 2*rho):
        raise ValueError('need integer K > 2 rho')
    t = Q(0) if K is None else Q(1,K)
    f = rho % 1
    W = f*(1-f)
    H = rho*(1-rho*t)
    B = H-W
    p = 1-2*rho*t
    E = H*(2*f-1)+W*p
    return Params(rho,f,t,p,W,H,B,(1-t)*B,E)


def _sign(a, b, d):
    """Exact sign of a+b*sqrt(d) for d>0."""
    assert d>0
    if not b:
        return (a>0)-(a<0)
    if b<0:
        return -_sign(-a,-b,d)
    if a>=0:
        return 1
    return (b*b*d>a*a)-(b*b*d<a*a)


def _link(d):
    _,f,_,p,W,H,B,G2,E = d
    if not f:
        return 1
    return _sign(E*(E+2*p*B)-B*W,4*E*H,G2)


def link_sign(K,rho):
    """Sign of the linkage test. Integers return +1 by convention."""
    return _link(_data(K,rho))


def cutoff(rho):
    """First integer K>2*rho passing the test, or None if none pass.

    This is the algebraic cutoff even where one or two rounds already saturate.
    """
    d = _data(None,rho)
    if _link(d)<=0:
        return None
    lo = int(2*d.rho)
    hi = lo+1
    while link_sign(hi,rho)<0:
        lo,hi = hi,hi*2
    while hi-lo>1:
        mid = (lo+hi)//2
        if link_sign(mid,rho)>=0:
            hi = mid
        else:
            lo = mid
    return hi


def _one(d):
    return (1-d.t)*d.p*d.p<=4*d.t*d.t*d.B


def _overshoot(d):
    """Compare P1 with cos(beta)^2, using the clipped value for P1."""
    if _one(d):
        return 1
    return _sign(d.t*(d.p*d.p+4*d.G2+4*d.W)-d.p*d.p,
                 4*d.t*d.p,d.G2)


def _easy_two(K,d):
    """Two simple sufficient tests for two-round exact recovery."""
    z = 2*d.p*d.p-1
    return z<=0 or K*z*z+16*d.p*d.p*d.W/K<=1


def all_rounds(K,n,m):
    """Whether the one-step angle formula is exact for EVERY T>=1.

    For f>=2/5 and for integer ratios, no exceptional-size lookup is needed.
    Outside this range, two_slots may raise ValueError on an unsupported n.
    """
    if any(type(x) is not int for x in (K,n,m)) or K<2 or n<1 or m<n:
        raise ValueError('need integers K>=2, m>=n>=1')
    if 2*m>=K*n:
        return True
    d = _data(K,Q(m,n))
    if _one(d) or _link(d)>=0:
        return True
    if _overshoot(d)<=0:
        return False
    if _easy_two(K,d):
        return True
    from two_slots import feasible
    return feasible(K,n,m)


def _check(K,n,m):
    """Independent coefficient comparisons without approximating a radical."""
    rho = Q(m,n)
    d = _data(K,rho)
    _,f,t,p,W,H,B,G2,E = d
    mu = rho*t
    y = f-mu
    L = int(rho)
    assert G2>Q(1,4) and B>Q(7,16)
    assert H==B+W and B==L+f*f-rho*rho*t
    assert E==2*H*y-p*B
    # Direct expanded comparison of R1 and its lower and upper endpoints.
    # P1/t = C+4pG before clipping. R1=4W(G+y)^2/(B*(C+4pG)).
    C = p*p+4*G2+4*W
    u = 4*H*(G2+y*y)-B*C
    v = 8*H*y-4*B*p
    assert H*u==E*(E+2*p*B)-B*W and H*v==4*H*E
    if f:
        assert _sign(u,v,G2)==_link(d)
        assert _sign(8*W*(G2+y*y)-B*C,16*W*y-4*B*p,G2)<0
        rem = m%K
        upper = 1-Q(rem*(K-rem),m*(K*n-m))
        assert upper>=Q(1,2)>W/H
    # B - (pG - 2tB)^2 equals Bt*(C+4pG).
    assert B-p*p*G2-4*t*t*B*B==B*t*C
    assert _one(d)==(p*p*G2<=4*t*t*B*B)
    # Recompute the norm of sqrt(B)*(a e - h v_1) and its overlap
    # with D e, using the K actual block means h*(G+x_i-mu).
    if K<=24:
        xs = [Q(1)]*L+[f]+[Q(0)]*(K-L-1)
        assert t*sum(G2+(x-mu)**2 for x in xs)==B
        assert sum(x-mu for x in xs)==0
        assert t*sum((x-mu)*(1-2*x) for x in xs)==-2*t*B
        assert t*sum(1-2*x for x in xs)==p
        assert sum(x*(1-x)*(G2+(x-mu)**2) for x in xs)==W*(G2+y*y)
        assert sum(x*(1-x)*(x-mu) for x in xs)==W*y
    # Compare against the independent limiting polynomial g_L.
    S = L+f*f
    if f:
        assert _sign(4*rho*f*f-S,4*(2*rho*f-S),S)==link_sign(None,rho)
    if f>=Q(1,2) and mu<=Q(1,4):
        assert _link(d)>0


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    examples = [(Q(10,7),65),(Q(17,12),None),(Q(7,5),None),
                (Q(3,2),4),(Q(5,2),7),(Q('1.427'),168),
                (Q('1.4261'),2921),(Q('1.426046'),1670112),
                (Q('1.426045905467'),242677918788)]
    for rho,expected in examples:
        k = cutoff(rho)
        assert k==expected
        if k is not None:
            assert link_sign(k,rho)>=0
            if k-1>2*rho:
                assert link_sign(k-1,rho)<0
        print('rho',rho,'linkage cutoff',k)
    for rho,_ in examples[:3]:
        assert _one(_data(4,rho)) and not _one(_data(5,rho))
        assert _overshoot(_data(13,rho))>0>_overshoot(_data(14,rho))
        for K in range(5,14):
            assert _easy_two(K,_data(K,rho))
        for K in range(3,90):
            for q in (1,2,10**50):
                ok = K<=13 or (rho==Q(10,7) and K>=65)
                assert all_rounds(K,q*rho.denominator,q*rho.numerator)==ok
    for K,L in ((11,1),(19,2),(27,3),(42,5),(57,7)):
        z0 = 2*(1-Q(2*L,K))**2-1
        assert z0>0 and K*z0*z0>1
        p0 = 1-2*(L+Q(2,5))/K
        z1 = 2*p0*p0-1
        assert z1>0 and K*z1*z1+4*p0*p0/K<1
    # Exercise both possible outcomes of the overshoot fallback.
    for K,n,m,ok in ((37,10**7,44106303,False),(60,10**7,74806928,True)):
        d = _data(K,Q(m,n))
        assert _link(d)<0 and _overshoot(d)>0 and not _easy_two(K,d)
        assert all_rounds(K,n,m)==ok
    count = 0
    for n in range(1,14):
        for m in range(n,5*n+1):
            rho = Q(m,n)
            k0 = cutoff(rho)
            for K in (int(2*rho)+1,int(2*rho)+2,12,17,24,59,101,1000,10**12):
                _check(K,n,m)
                assert (link_sign(K,rho)>=0)==(k0 is not None and K>=k0)
                count += 1
    print('PASS:',count,'coefficient checks and all example bounds')


if __name__=='__main__':
    main()

