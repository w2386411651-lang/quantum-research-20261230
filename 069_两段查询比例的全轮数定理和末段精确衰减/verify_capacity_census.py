"""Rigorous finite census for K=11, T=2. Standard library, Python 3.9+.

Normal invocation is read-only. --write-table creates the adjacent JSON file.
The interval arithmetic module uses one scale at a time. Run in one thread.
"""
import argparse
import json
from collections import Counter
from contextlib import contextmanager
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

import verify_wide as w
import verify_capacity_eleven as root
import verify_capacity_first as first


LIMIT = 10**1000
DEN = 10**2080
TABLE = Path(__file__).with_name('capacity-census.json')
K = 11


@contextmanager
def arithmetic(places):
    # w.I, w.AD, w.box and w.dot resolve the unit in verify_wide at runtime.
    # Do not invoke any routine with a fixed 110-place scale inside this block.
    old = w.U
    try:
        w.U = 10**places
        yield w.U
    finally:
        w.U = old


def mid(x):
    m = (x.lo+x.hi)//2
    return w.I(m, m)


def enclose(x, old, new):
    return w.I(x.lo*new//old, -((-x.hi*new)//old))


def refine():
    """Refine the original certificate. Only the final fixed-point tests matter."""
    old = w.U
    X = [w.box(Q(z, root.SCALE)) for z in root.CENTER]
    B = w.inverse(root.jacobian(X))
    # Generate a center and an approximate inverse, rounding after each step.
    for places in (250, 350, 550, 850, 1250, 1950, 2160, 2160):
        with arithmetic(places) as unit:
            X = [mid(enclose(x, old, unit)) for x in X]
            B = [[mid(enclose(x, old, unit)) for x in row] for row in B]
            J = root.jacobian(X)
            F = root.equations(X)
            corr = [w.dot(row, F) for row in B]
            R = [[int(i==j)-w.dot(row, col) for j, col in enumerate(zip(*J))]
                 for i, row in enumerate(B)]
            B = [[mid(u+w.dot(row, col)) for u, col in zip(prev, zip(*B))]
                 for prev, row in zip(B, R)]
            X = [mid(x-z) for x, z in zip(X, corr)]
            old = unit
    with arithmetic(2160) as unit:
        assert old == unit and all(x.lo == x.hi for row in B for x in row)
        r = unit//10**2110
        Y = [x+w.I(-r, r) for x in X]
        J = root.jacobian(Y)
        F = root.equations(X)
        assert max(w.dot(row, F).absmax() for row in B) < r//100
        assert max(sum((int(i==j)-w.dot(row, col)).absmax()
                       for j, col in enumerate(zip(*J)))
                   for i, row in enumerate(B)) < unit//100
        for y, z in zip(Y, root.CENTER):
            assert (y-Q(z, root.SCALE)).absmax() < unit//10**95
        a = Y[3].lo*DEN//unit
        assert a*unit < Y[3].lo*DEN <= Y[3].hi*DEN < (a+1)*unit
    print('PASS: root radius 10^-2110 inside the original box')
    return a, Y, unit


def candidates(a):
    """Integer arithmetic only. z=a/DEN, |epsilon-z|<1/DEN."""
    assert LIMIT*LIMIT*10**80 == DEN
    p0, q0, p, q = 1, 0, 0, 1
    num, den = DEN, a
    found = []
    count = near = 0
    closest = DEN
    while q <= LIMIT:
        assert 0 <= q0 < q and abs(p*q0-p0*q) == 1
        err = p*DEN-q*a
        assert err*(p0*DEN-q0*a) < 0
        gap = q*err
        closest = min(closest, abs(gap))
        # All n<=LIMIT have n dist(n*z,Z)>10^-6 by the adjacent-column proof.
        assert abs(gap)*10**6 > DEN
        t, rem = divmod(num, den)
        P, Qnext = t*p+p0, t*q+q0
        assert Qnext > q and abs(P*q-Qnext*p) == 1
        assert (P*DEN-Qnext*a)*err < 0
        if 0 < 1000*gap < 31*DEN:
            near += 1
            top = min(LIMIT//q, (Qnext-1)//q, isqrt(31*DEN//(1000*gap)))
            for l in range(1, top+1):
                n, d = l*q, l*p
                if n < 512:
                    continue
                g = n*(d*DEN-n*a)
                assert g == l*l*gap and 0 < 1000*g <= 31*DEN
                assert d == n*a//DEN+1
                # n*(ceil(n*epsilon)-n*epsilon) lies in ((g-n^2)/DEN,g/DEN).
                if 100*(g-n*n) >= 3*DEN:
                    continue
                assert 100*g <= 3*DEN
                found.append((n, d, count, l))
        p0, q0, p, q = p, q, P, Qnext
        num, den = den, rem
        count += 1
    assert all(x[0] < y[0] for x, y in zip(found, found[1:]))
    print('PASS: intervals', count, 'near upper columns', near, 'candidates', len(found))
    print('minimum absolute scaled column gap exceeds', closest*10**9//DEN, '* 10^-9')
    assert count == 1979 and near == 45 and len(found) == 52
    return found


def truncated(x, places=15):
    assert x.lo > 0 and x.hi < w.U
    a = x.lo*10**places//w.U
    assert a == x.hi*10**places//w.U
    return '0.'+str(a).zfill(places)


def classify(Y, unit, item):
    n, d, index, l = item
    with arithmetic(2*len(str(n))+100) as U:
        Z, mu, _, eps, x = [enclose(y, unit, U) for y in Y]
        v = eps*x
        j = (n*v).lo//U
        t = n*v-j
        gap = (d-n*eps)*n
        assert 0 < t.lo <= t.hi < U
        assert 0 < gap.lo <= gap.hi < 3*U//100
        assert 0 < d < d+1 < n and 0 < j and d+1+2*(j+1) < n
        assert (Z-Q(16,5)).lo>0 and (Q(17,5)-Z).lo>0
        assert (mu-Q(28,25)).lo>0 and (Q(117,100)-mu).lo>0
        vl, vr = w.box(Q(j,n)), w.box(Q(j+1,n))

        def upper(extra):
            # Correct the combined mass, as in capacity-first.md, equation (4).
            e = w.box(Q(d+extra,n))
            p = 1-2*(1+e)/K
            r = 4*e*(1-e)/K
            y = 1-p*p-r
            left = first.data(Z,mu,e,vl)
            right = first.data(Z,mu,e,vr)
            f,g,h = [(1-t)*a+t*b for a,b in zip(left,right)]
            assert min(y.lo,r.lo,(y+g).lo,(r+h).lo)>0
            return f+15*(g*g/y+h*h/r)

        corrected = n*n*upper(0)
        if corrected.hi < 0:
            assert (corrected+Q(23,100000)).hi<0
            extra = 0
        else:
            # A dual with a forbidden interval strictly between adjacent grid points.
            e = w.box(Q(d,n))
            p = 1-2*(1+e)/K
            r = 4*e*(1-e)/K
            Z1 = Z+Q(13106288526214,10**15)*(Q(1,2)-t)/n
            mu1 = mu+Q(324028388490441,10**15)*(Q(1,2)-t)/n
            nu = (Z1+1-mu1*r+Q(1,1000*n*n))/(p*p)
            assert (1+e-Q(14,13)).lo>0 and (Q(109,100)-1-e).lo>0
            assert (Z1-Q(16,5)).lo>0 and (Q(17,5)-Z1).lo>0
            assert (mu1-Q(28,25)).lo>0 and (Q(117,100)-mu1).lo>0
            assert nu.lo>0 and (nu*p-mu1).lo>0
            fl,fr,fm = [n*n*first.data(Z1,mu1,e,u)[0] for u in (vl,vr,v)]
            assert min(fl.lo,fr.lo) > 12*U//10000 and fm.hi < 0
            up1 = n*upper(1)
            assert -4*U < up1.lo <= up1.hi < -3*U
            extra = 1
        return dict(n=str(n), slots=str(n+d+extra), extra=extra,
                    convergent=index, multiple=l, gap=truncated(gap), phase=truncated(t))


def build_table():
    assert w.U == 10**110
    coarse = root.certify()
    first.d2(coarse)
    first.check_short(coarse)
    a, Y, unit = refine()
    rows = [classify(Y,unit,item) for item in candidates(a)]
    yes = [r for r in rows if r['extra']]
    assert len(yes)==24 and int(yes[0]['n'])==root.N_BLOCK
    assert int(yes[0]['slots'])==root.N_BLOCK+root.EXTRA+1
    print('all candidates by multiple',dict(sorted(Counter(r['multiple'] for r in rows).items())))
    print('exceptions by multiple',dict(sorted(Counter(r['multiple'] for r in yes).items())))
    print('exception indices and multiples', [(r['convergent'],r['multiple']) for r in yes])
    print('PASS: ceiling sufficient on',len(rows)-len(yes),'candidates; +1 needed on',len(yes))
    return dict(blocks=K, rounds=2, limit=str(LIMIT), epsilon_floor_2080=str(a).zfill(2080),
                candidates=rows)


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-table',action='store_true',help='regenerate the adjacent table')
    args = parser.parse_args()
    obj = build_table()
    if args.write_table:
        TABLE.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8')
    assert json.loads(TABLE.read_text(encoding='utf-8')) == obj
    print('PASS:', TABLE.name)


if __name__ == '__main__':
    main()
