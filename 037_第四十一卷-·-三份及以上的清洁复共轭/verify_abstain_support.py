"""Exact reflection replay and PSD checks. Python 3.11+, run with assertions."""
from collections import Counter
from fractions import Fraction as Q
from math import lcm
from abstain import route, bounds, minimize, zero_error
from exact import query_count

counts = Counter()
I = range(3)


class Z:
    """a + b sqrt(D), integral coefficients, one common D per replay."""
    __slots__ = ('a', 'b')
    D = 0

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, v):
        if isinstance(v, int):
            return Z(self.a+v, self.b)
        return Z(self.a+v.a, self.b+v.b)

    __radd__ = __add__

    def __neg__(self):
        return Z(-self.a, -self.b)

    def __sub__(self, v):
        return self + (-v)

    def __mul__(self, v):
        if isinstance(v, int):
            return Z(self.a*v, self.b*v)
        return Z(self.a*v.a + self.b*v.b*Z.D, self.b*v.a + self.a*v.b)

    __rmul__ = __mul__

    def sign(self):
        a, b = self.a, self.b
        if b < 0:
            return -(-self).sign()
        if not b or not Z.D:
            return (a > 0) - (a < 0)
        if a >= 0:
            return 1
        w = a*a - b*b*Z.D
        return (w < 0) - (w > 0)


def critical(K, b, T):
    """Rational zeros for the whole-step and bridge decisions, plus midpoints."""
    h, m, N = K-1, K*(b-1), K*b
    values = {Q(0), Q(1), Q(1, 100), Q(1, 3), Q(1, 2)}
    whole = [(Q(1), Q(0))]
    for _ in range(T):
        p, s = whole[-1]
        g = 2*(p+(N-1)*s)/N
        whole.append((p-g, g-s))
    x, y = Q(1), Q(0)
    for n in range(T-1):
        if 2*h*x <= K-2:
            break
        p, s = whole[T-n]
        a, z = whole[T-n-1]
        g = 2*(a+(m-h)*z)/N
        for P, S, U in [(p, s, s), (a-g, z+g, g-z)]:
            def test(lam):
                A = (h-lam+(1+lam)*x)/K
                C = (h-lam-h*(1+lam)*x)/K
                return h*S*(A+(1+lam)*(b-1)*y) - (P-m*U)*C
            v, w = test(0), test(1)
            if v != w and v*w <= 0:
                values.add(v/(v-w))
        x, y = ((b-2)*x-2*(b-1)*y)/b, (2*x+(b-2)*y)/b
    points = sorted(values)
    return sorted(values | {(a+b)/2 for a,b in zip(points,points[1:])})


def replay(K, b, T, lam):
    ans = route(K, b, T, lam)
    bridge = ans.kappa is not None
    h, m, N = K-1, K*(b-1), K*b
    w = (1, h, m)
    values = [ans.p, ans.s] + ([ans.kappa] if bridge else [])
    d = ans.kappa.d if bridge else Q(0)
    Z.D = d.numerator*d.denominator
    assert Z.D >= 0 and all(v.d == d or not v.b for v in values)
    B = lcm(*(v.a.denominator for v in values),
            *((v.b/d.denominator).denominator for v in values))
    p, s, *kap = [Z(int(v.a*B), int(v.b*B/d.denominator)) for v in values]
    assert (p-s).sign() > 0 and s.sign() > 0
    schedule = ['G']*ans.global_steps + ['B']*bridge + ['L']*ans.local_steps
    assert len(schedule) == T and schedule[0] == 'G'
    assert lam or schedule == ['G']*T
    counts['lambda=0'] += not lam
    counts['one step'] += T == 1
    counts['bridge'] += bridge
    if bridge:
        assert (kap[0]+B).sign() >= 0 and (-kap[0]+B).sign() > 0
        counts['kappa=-1'] += (kap[0]+B).sign() == 0
    elif lam*ans.p.a >= ans.s.a:
        # In an unbridged route both terminal lengths are rational.
        R = (1-lam*lam)*ans.p.a**2
        error = Q(h,K)*(lam*ans.p.a-ans.s.a)**2
        lo, hi = bounds(K,b,T,R,lam,110)
        assert lo == error <= hi and hi-lo <= Q(1,2**100)
        counts['rational tangency'] += 1

    def reflect(v):
        # N times the reflection in coordinates (p,s,r/sqrt(m)).
        g = 2*sum(w[i]*v[i] for i in I)
        assert g.sign() > 0
        return tuple(N*t-g for t in v)

    history = []
    a, den = (Z(1), Z(0), Z(0)), 1
    for flag in schedule:
        k, r = (kap[0], B) if flag == 'B' else (1 if flag == 'G' else -1, 1)
        f = (r*a[0], k*a[1], r*a[2])
        u, v, z = reflect(f)
        den *= N*r
        # Local suffix preserves p+s. Verify the recovered Y from both channels.
        Y = (p+s)*(den//B)-u if flag == 'B' else -v
        assert (Y*Y-v*v-a[1]*a[1]*(N*N)*(-(k*k)+r*r)).sign() == 0
        t = (u, Y, -z)
        assert min(q.sign() for q in t) > 0
        assert (sum(w[i]*t[i]*t[i] for i in I)-den*den).sign() == 0
        history.append((flag, a, t, f, v, r))
        a = t
    assert (a[0]*B-p*den).sign() == (a[1]*B-s*den).sign() == 0

    # g stores D_i times the true coordinates, up to a common positive factor.
    scale = Z(h*lam.denominator)
    g = (scale, Z(-lam.numerator), Z(0))
    for index in range(T-1, 0, -1):
        flag, a, t, f, v, r = history[index]
        Y = t[1] if flag == 'B' else Z(1)
        post = (Y*g[0], g[1]*v if flag == 'B' else -g[1], -Y*g[2])
        shift = 2*sum(w[i]*post[i] for i in I)
        u, l, z = (N*q-shift for q in post)
        old = (u, N*N*r*a[1]*g[1] if flag == 'B' else (l if flag == 'G' else -l), z)
        # Clear the common positive denominator from D and D'.
        aa, tt = a[0]*a[1]*a[2], t[0]*t[1]*t[2]
        D = [old[i]*tt*a[i-1]*a[i-2] for i in I]
        E = [N*N*r*Y*g[i]*aa*t[i-1]*t[i-2] for i in I]
        assert all((E[i]-D[i]).sign() >= 0 for i in I)
        if flag == 'B':
            assert (E[1]-D[1]).sign() == 0
        # Direct principal minors of N^2 diag(w)(R D' R - D).
        c = 4*sum(w[i]*E[i] for i in I)
        G = [[w[i]*w[j]*(c-2*N*(E[i]+E[j])) for j in I] for i in I]
        for i in I:
            G[i][i] += N*N*w[i]*(E[i]-D[i])
            assert G[i][i].sign() >= 0
            assert sum(G[i][j]*f[j] for j in I).sign() == 0
            for j in range(i):
                assert (G[i][i]*G[j][j]-G[i][j]*G[i][j]).sign() >= 0
        # det(G)=0 since f[0]>0 and G f=0.
        counts['active PSD'] += 1
        if flag == 'B':
            assert (t[0]*(E[0]-E[1])+m*t[2]*(E[1]-E[2])).sign() == 0
            assert (a[0]*(D[0]-D[1])-m*a[2]*(D[1]-D[2])).sign() == 0
            assert (E[0]-E[1]).sign() > 0 and (D[0]-D[1]).sign() > 0
        if index+1 == ans.global_steps and not bridge:
            wm = (t[0]*(E[0]-E[1])+m*t[2]*(E[1]-E[2])).sign()
            wp = (t[0]*(E[0]-E[1])-m*t[2]*(E[1]-E[2])).sign()
            assert wm >= 0 and wp >= 0
            counts['W-=0'] += wm == 0
        g = old
        scale = N*Y*scale
    t = history[0][2]
    # First query: the unused initial mass costs strictly more than the active one.
    value = sum(w[i]*t[i]*g[i] for i in I)
    assert (N*N*g[0]-t[0]*value).sign() > 0
    target = p*lam.denominator-s*lam.numerator
    assert (B*lam.denominator*value-N*scale*target).sign() == 0
    counts['routes'] += 1


def check_intervals():
    for K,b in [(3,2),(3,6),(3,10),(4,8),(8,7),(6,16),(12,27),(12,41)]:
        for T in sorted({1, query_count(K,b)-1}):
            zl, zh = zero_error(K,b,T,40)
            assert 0 <= zl <= zh <= 1 and zh-zl <= Q(1,2**40)
            counts['zero error'] += 1
            prev = Q(1)
            for R in sorted({Q(0), Q(1), zl, zh, zl/3, zl*Q(9,10), zl/2}):
                lo, hi, _, _ = minimize(K,b,T,R,37)
                assert 0 <= lo <= hi <= 1 and hi-lo <= Q(1,2**37) and prev >= lo
                for lam in [Q(0),Q(1,11),Q(2,3),Q(1)]:
                    x, y = bounds(K,b,T,R,lam,90)
                    assert max(x,lo) <= min(y,hi)
                prev = hi
                counts['fixed rejection'] += 1


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    for K in (3,4,5,8,16,37):
        for b in (2,3,4,6,9,15,21,36,100):
            depth = query_count(K,b)
            for T in sorted({1,depth-1,max(1,depth//2)}):
                if T >= depth:
                    continue
                counts['budgets'] += 1
                for lam in critical(K,b,T):
                    replay(K,b,T,lam)
    check_intervals()
    assert counts['routes'] == 1979 and counts['active PSD'] == 10645
    assert counts['kappa=-1'] == 141 and counts['W-=0'] == 196
    print(dict(counts))
    print('PASS')
