"""Finite integer checks for the one-round, zero-error distributions.

Python 3.9+. The proof of the limits is in capacity-distribution.md.
"""
from math import isqrt


def ceiling(K, n):
    # ceil(n*(K-sqrt(K))/2), including square K.
    return (n*K - isqrt(K*n*n) + 1)//2


def feasible(K, n, m):
    # K p^2 + r^2 <= 1, multiplied by K n^2.
    d = m % n
    assert n <= m <= K*n//2
    return (K*n-2*m)**2 + 4*d*(n-d) <= K*n*n


def extra(K, n):
    m = ceiling(K, n)
    if feasible(K, n, m):
        return 0
    assert feasible(K, n, m+1)
    return 1


def n_three(N):
    # d=3a+2 with t=1/3 or d=3a with t=2/3.
    ans = set()
    for a in range(isqrt(N)//3+4):
        for K in (9*a*a+8*a+2, 9*a*a-8*a+2):
            if 4<=K<=N:
                assert K not in ans
                ans.add(K)
    return ans


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    N = 6**8-1
    expected = n_three(N)
    hits = square = step = 0
    m = 1
    for K in range(4, N+1):
        if K == (m+1)**8:
            m += 1
        j = isqrt(K)
        assert extra(K, j)==0
        if K==j*j:
            square += 1
        a = extra(K, 3)
        assert a==int(K in expected), K
        hits += a
        step += extra(K, m**4)
    assert hits == len(expected) and square == isqrt(N)-1
    print('K = 4..', N)
    print('floor(sqrt(K)): no extra slots')
    print('n=3: exact agreement with the two quadratic progressions;',hits,'hits')
    print('floor(K^(1/8))^4:',step,'hits among',N-3,'values (finite count)')


if __name__=='__main__':
    main()
