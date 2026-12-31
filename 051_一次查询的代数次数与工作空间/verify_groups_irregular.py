"""Exact integer cutoff checks and a small independent Gram sanity test.

Python 3.10+ standard library. No files read or written. Only the last
sanity test uses floating point, not the threshold or count certificates.
"""
from math import sqrt, fsum


def tier(S):
    """First j with cos(j beta)<=0. Track S^j times the cosine."""
    assert S >= 7
    j = 1
    a, b = 1, S-2
    while b > 0:
        a, b = b, 2*(S-2)*b - S*S*a
        j += 1
    assert j >= 3 and a > 0 >= b
    return j


def parameters(S):
    T = tier(S)
    q = T-2
    # p=P/M, R=Y/M with M=S^q. Check c=sqrt(S)*(p-R).
    a, P = 1, S-2
    x, Y = 1, S-4
    for _ in range(q-1):
        a, P = P, 2*(S-2)*P - S*S*a
        x, Y = Y, 2*(S-2)*Y - S*S*x
    M = S**q
    assert M > P > Y > 0 and S*Y*Y > M*M
    assert P*P+(S-1)*(P-Y)**2 == M*M
    assert S*(P-Y)*(2*P-Y) >= 2*M*M  # 2 c d >= 1
    return T, P, Y, M


def certificate(S):
    T, P, Y, M = parameters(S)

    def passes(n):
        assert 2 <= n <= S
        return S*Y*Y*n*(n-1) <= M*M*(3*n-4)**2

    left, right = 1, S
    assert passes(right)
    while right-left > 1:
        mid = (left+right)//2
        if passes(mid):
            right = mid
        else:
            left = mid
    assert passes(right) and (right == 2 or not passes(right-1))
    return T, right


def count_cases():
    reference = {
        7:(3,2), 8:(3,2), 14:(3,8), 26:(4,20), 40:(5,16),
        58:(6,23), 79:(7,27), 104:(8,83), 131:(9,41), 233:(12,51),
        648:(20,90), 784:(22,84), 9863:(78,845),
    }
    maximal = []
    total = good = 0
    missed = []
    for S in range(7, 10001):
        T, limit = certificate(S)
        if S in reference:
            assert (T, limit) == reference[S]
            print(f"S={S:4}, T={T:2}, required minimum size={limit:3}, "
                  f"maximum number of groups covered={S//limit:2}")
        if tier(S+1) == T:
            continue
        maximal.append(S)
        top = (S-1)//2
        total += top
        good += max(0, top-limit+1)
        if top < limit:
            missed.append(S)
    assert (len(maximal), maximal[0], maximal[-1]) == (76, 14, 9863)
    assert 131 in maximal and 233 in maximal
    assert (total, good) == (130628, 92318)
    assert missed == [14,26,104,318,365,2860,7062,9364]
    print(f"PASS: 76 tier maxima, {good}/{total} strictly unequal two-group splits certified.")


def gram_check(parts):
    """Check full input families before the final change of basis."""
    S = sum(parts)
    assert min(parts) >= certificate(S)[1]
    _, P, Y, M = parameters(S)
    h = 1/sqrt(S)
    p = P/M
    c = sqrt(S)*(P-Y)/M
    v = sqrt(S)*Y/M
    d = (v+sqrt(v*v+16))/8
    F = p/h-2*d
    mu = (c*c+F*F-4*d*d)/(2*c*F)

    def sign_pair(x):
        assert abs(x) < 1+1e-12
        return x, sqrt(max(0,1-x*x))

    u, us = sign_pair(mu)
    empty = [h]*S+[0.0]*S
    before, desired = [empty], [empty]
    base = 0
    for n in parts:
        db = sqrt(1-1/n)
        r, rs = sign_pair(mu+(1-mu)*d*d/(db*db))
        k, ks = sign_pair(d/db)
        for x in range(base,base+n):
            avg = [1/n if base <= y < base+n else 0.0 for y in range(S)]
            q = [y-1/S for y in avg]
            w = [(y == x)-avg[y] for y in range(S)]
            # Penultimate input; flip the marked negative-phase amplitude.
            active = [p*h+c*(u*q[y]+r*w[y]) for y in range(S)]
            idle = [c*(us*q[y]+rs*w[y]) for y in range(S)]
            active[x] *= -1
            before.append(active+idle)
            # Inverse image of the desired final output, using a fresh basis.
            final = [-k*z/db for z in w]+[ks*z/db for z in w]
            final[x] *= -1
            desired.append(final)
        base += n

    def dot(a, b):
        return fsum(x*y for x, y in zip(a,b))

    error = max(abs(dot(a,b)-dot(x,y)) for i,(a,x) in enumerate(zip(before,desired))
                for b,y in zip(before[:i+1], desired[:i+1]))
    assert error < 1e-12
    print("Numerical Gram check:", parts, "max discrepancy", f"{error:.2g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    count_cases()
    for parts in ((2,2,3), (2,3,3), (16,24), (41,43,47), (51,55,61,66)):
        gram_check(parts)
