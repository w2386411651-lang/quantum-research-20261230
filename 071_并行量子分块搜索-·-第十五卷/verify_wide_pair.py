"""Exact endpoint arithmetic for wide-pair.md. No search or floating point."""
from fractions import Fraction as Q


def verify():
    z0, z1 = Q(16,5), Q(17,5)
    m0, m1 = Q(28,25), Q(117,100)
    k0, k1 = Q(49,5), Q(11)
    lo, hi, full = Q(2,5), Q(4,5), Q(16,25)

    # Uniform endpoint bounds for positive denominators.
    a0 = (z0-m1)*(z0+1)
    assert a0 == Q(4263,500) and a0 > 3*m1 and a0-m1 > 7
    assert z0+1-m1 > 0
    global_lo = (Q(4,5)-Q(3,50))/(1+z1/k0+(z1+1)*Q(3,50))
    global_hi = max(1/(1+z0/k1), 1/(z0+1))
    full_hi = max(Q(49,60)/(1+z0/k1), 1/(z0+1))
    assert global_lo > lo and global_hi < hi and full_hi < full
    for K, rho in ((12,Q(11,10)), (11,Q(14,13))):
        assert 1 < rho < Q(3,2)
        assert Q(4,5) <= 1-2*rho/K <= Q(49,60)
        assert m1*4*rho/(K*a0) < Q(3,50)
        assert 2*rho/3 <= Q(11,15) < 1

    # Q_gamma = z - mu - mu*(z+1)*gamma^2.
    lower = z0-m1-m1*(z1+1)*hi**2
    upper = z1-m0
    assert max(abs(lower), abs(upper)) < Q(23,10) < lo*(a0-m1)
    # At full budget the z coefficient stays positive. Keep z correlated.
    assert 1-m1*full**2 > 0
    positive = z0-m1-m1*(z0+1)*full**2
    assert positive > 0

    print("gamma lower bound:", global_lo)
    print("gamma upper bounds (all, full):", global_hi, full_hi)
    print("Q_gamma lower bound at full budget:", positive)
    print("PASS: exact rational endpoint inequalities for both parameter boxes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    verify()
