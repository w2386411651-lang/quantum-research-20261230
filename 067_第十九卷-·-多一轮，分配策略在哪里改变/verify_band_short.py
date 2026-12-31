"""Short-chain uniform certificate, |rho-13/12| <= 1/10000.

Only standard-library arithmetic and local modules. The initial floating point
knot proposals play no role in accepting any inequality.
"""
from fractions import Fraction as Q
from verify_wide import I, U, box, AD, dot, inverse
from verify_terminal_pair import total, seg
from verify_terminal_recurrence import _suggest
from verify_parity_open import (
    F, F0, FL, FH, EPS, RHO, CAP, TOP, data, equations,
    triangle, shape, direct_derivatives
)
from verify_parity_small import CENTERS


def knots(n, initial, side, central):
    proposal = [] if n == 1 else _suggest(float(initial), n, 0.)
    radius = Q('1e-8') if central else Q('.0002')
    chain = [initial]
    for i, p in enumerate(proposal):
        x = Q(round(p*10**14), 10**14)
        chain.append(x+side*radius*Q(3, 4)**i)
    chain.append(Q(0))
    assert len(chain) == n+1 and 0 < initial <= TOP
    for a, b in zip(chain, chain[1:]):
        assert 0 <= b <= CAP*a
    center = [data(x, y, True) for x, y in zip(chain, chain[1:])]
    tube = [data(x, y) for x, y in zip(chain, chain[1:])]
    for j in range(n-1):
        gap = center[j][0]-center[j+1][1]
        drift = tube[j][5]-tube[j+1][6]
        assert (side*gap).lo > (0 if central else EPS*drift.absmax()), (n, side, j)
    return chain


def prefix(n, initial, r):
    """P_n at (u0,f0), and f/u derivatives on the full u and f intervals."""
    lo, hi = (knots(n, initial, side, True) for side in (-1, 1))
    value = data(initial, seg(lo[1], hi[1]), True)[1]
    lo, hi = (knots(n, initial+r*side, side, False) for side in (-1, 1))
    chain = [seg(x, y) for x, y in zip(lo, hi)]
    coeff = [data(a, b) for a, b in zip(chain, chain[1:])]
    e, d = box(0), box(0)
    for i in range(n-2, -1, -1):
        B, P = coeff[i][2:4]
        J, _, M, _, g = coeff[i+1][2:]
        D = P+M-J*e
        assert D.lo > 0
        e, d = B/D, (g-coeff[i][5]+J*d)/D
    return value, coeff[0][6]+coeff[0][2]*d, -coeff[0][4]+coeff[0][2]*e


def derivatives(Y, s, df, du):
    z,u,v,t,x,y = [AD(a, [box(int(k == i)) for k in range(6)])
                   for i,a in enumerate([*Y,s,F])]
    prev = AD(box(0), [box(0), du, box(0), box(0), box(0), df])
    A = equations([z,u,v,t],x,prev,y)
    return [a.d[:4] for a in A], [a.d[4] for a in A], [a.d[5] for a in A]


def certificate(n, parts=16):
    center = [box(Q(k,10**8)) for k in CENTERS[min(n,8)-1]]
    mixed = n>=3
    radius = (44 if mixed else 130)*U//10**6
    Y = [x+I(-radius,radius) for x in center]
    if not mixed:
        center.append(box(0))
        Y.append(box(0))
        parts = 1
    value,df,du = prefix(n,center[1].midpoint(),Q(radius,U))
    contraction = correction = 0
    for i in range(parts):
        s = seg(Q(i,24*parts),Q(i+1,24*parts)) if mixed else box(0)
        h = box(s.midpoint())
        # The u column needs du. The f column is unused in this call.
        J,_,_ = derivatives(Y,s,box(0),du)
        residual = equations(center,h,value,F0)
        _,g,k = derivatives(center,s,df,du)
        if not mixed:
            J = [row[:3] for row in J[1:]]
            residual,g,k = residual[1:],g[1:],k[1:]
        M = inverse(J)
        contraction = max(contraction,max(sum((int(i==j)-dot(row,col)).absmax()
                          for j,col in enumerate(zip(*J))) for i,row in enumerate(M)))
        correction = max(correction,max((dot(row,residual)+dot(row,g)*(s-h)
                         +dot(row,k)*seg(-EPS,EPS)).absmax() for row in M))
    assert 20*contraction<U and 100*correction<85*radius
    Z,u,v,tau = Y
    assert Z.lo>U and Z.hi<106*U//100
    assert 0<u.lo<u.hi<TOP*U and U//2<v.lo<v.hi<52*U//100
    assert 0<=tau.lo<=tau.hi<2*U//1000
    a = Z+v-u
    d = (v-u)/Z
    w = 4*u*v/(Z*a)
    k = w/d
    assert 0<d.lo<d.hi<32*U//100 and 0<w.lo<w.hi<36*U//100
    assert k.hi<13*U//10 and (k*RHO*(1+d)).hi<182*U//100
    E = total([1,F],Z,u,v)
    if mixed:
        s = seg(0,Q(1,24))
        alt = total([RHO/2+s,RHO/2-s],Z,u,v)
        p = RHO*RHO/4 - seg(0,Q(1,576))
        ymin = min(x*(1-x) for x in [(1+FL)/2-Q(1,24),(1+FH)/2+Q(1,24)])
        D = I((1-w/4).lo,(1-ymin*w).hi)
        deriv = tau*w*(2*d-w*a*E[0])*(p-F)/(a*D*D*576)
        assert tau.lo>0 and (alt[2]-E[2]).lo>66*U//100
        assert 10*U<deriv.lo*10**9<=deriv.hi*10**9<17*U
        note = ('slope times 10^9', deriv.lo*10**9/U, deriv.hi*10**9/U)
    else:
        gap = E[0]-total([RHO/2,RHO/2],Z,u,v)[0]
        assert gap.lo>(270 if n==1 else 5)*U//10000
        note = ('E-vs-balanced gap lower bound',gap.lo/U)
    print('N',n,'norm',contraction/U,'shift / radius',correction/radius,*note)


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    shape()
    direct_derivatives()
    print('prefix leaves',triangle())
    C = 1+FH
    assert 1-Q('.36')*(1+Q('.32')) > 0
    assert 1-Q('1.30')*(4*C/3-1)-Q('.36')*(2*C/3)**2 > Q('.2')
    for n in range(1,12):
        certificate(n)
    print('PASS: |rho - 13/12| <= 1/10000, J=2..12, 146 terminal boxes')


if __name__=='__main__':
    main()
