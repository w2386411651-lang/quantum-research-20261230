from fractions import Fraction as Q

def bounds(J, K):
    p = 1 - Q(13, 6*K)
    C, S = Q(1), Q(0)
    for _ in range(J):
        C, S = p*C - (1-p*p)*S, C + p*S
        assert C > 0
    return K*C*C, K*C*C + Q(11, 36*K)*S*S

for J, L in enumerate((4, 11, 21, 35), 1):
    good = bounds(J, L)[1]
    bad = bounds(J, L+1)[0]
    assert good < 1 < bad
    print(J, L, good, bad)
