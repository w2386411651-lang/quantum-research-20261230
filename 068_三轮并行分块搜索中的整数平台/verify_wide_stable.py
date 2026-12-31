"""Uniform allocation inequalities for every scaling (32,4q,5q), q >= 1.

Run python verify_wide_stable.py next to verify_wide.py without -O.
The input boxes and both exact roots are certified by verify_wide.certify.
All subsequent tests use rational or outward-rounded integer intervals.
"""
from fractions import Fraction as Q
import verify_wide as roots

U = roots.U
K = 32
E = (1,4)
P_FAST = Q(1433,2048)**2  # Uniform mass after two fastest rounds.


def inspect_step(case, index, current, following):
    a,b,c = current
    A,B,C = following
    w = C-B
    assert w.lo > 0
    Z, mu, nu, kap = (B-b)/w, (c-b)/w, (a-b)/w, (A-B)/w
    assert Z.lo > mu.hi and min(mu.lo, nu.lo, kap.lo) > 0
    L = Z+1-mu
    alpha = (Z-mu)*(Z+1)
    assert L.lo > 0 and alpha.lo > 3*mu.hi

    # The three block types comprise 30 empty blocks, one quarter block,
    # and one full block. All fractions are unchanged by integer scaling.
    F = G = H = 0
    for count,x in ((30,Q(0)), (1,Q(1,4)), (1,Q(1))):
        t = 1-2*x
        d = 1-t*t
        det = alpha+mu*t*t
        freq = Q(count,K)
        F += freq*(L-d)/det
        G += freq*(L+mu*d)/det
        H += freq*t*L/det
    gamma = H/(G+1/kap)
    assert gamma.lo > 0
    # This is a consistency check. Exact vanishing follows from the root
    # equations proved by certify(), not from an interval containing zero.
    slack = 1-nu*(F-H*gamma)
    assert slack.lo <= 0 <= slack.hi

    coeff = Z-mu-mu*(Z+1)*gamma*gamma
    rise = gamma*(alpha-mu)-coeff
    ratio = 1+mu/alpha
    spread = coeff*(1-3*mu/alpha)/(ratio*ratio*ratio)-Q(3,2)*gamma*mu
    assert min(coeff.lo, rise.lo, spread.lo) > 0
    fill = 4*nu*L*rise/(K*(alpha+mu)*(alpha+mu))
    move = 4*nu*L*spread/(K*alpha*alpha)
    assert 8*fill.lo > U and 125*move.lo > U
    assert Q(1,8)-Q(2,125) >= Q(1,10)
    print("case",case,"transition",index+1,
          "fill >", str((fill.lo*10000-1)//U)+"/10000",
          "transfer >", str((move.lo*10000-1)//U)+"/10000")

    # The active kernel fixes the intermediate mass for any optimal algorithm.
    _, row = roots.sector(K,4,E,Z,mu,nu,kap,True)
    if case == 0 and index == 0:
        assert (row[3]-P_FAST).lo*10**6 > 97*U
        print("unrestricted mass after two rounds =",row[3].digits(20)+"...")


def inspect(case):
    probability = roots.certify(case)
    values = [roots.I(v*(U//roots.C)-roots.RAD, v*(U//roots.C)+roots.RAD)
              for v in roots.CENTERS[case]]
    count = 2 if case == 0 else 1
    assert len(values) == 3*count+1
    ell = values[-1]
    stages = [values[3*i:3*i+3] for i in range(count)]
    stages.append((1-ell, (1-1/ell)/(K-1), 0))

    a,b,c = stages[0]
    assert (c-b).lo > 0
    if case == 0:
        assert (a-b).lo > 0
        ratio = (c-b)/(a-b)
        assert 50*ratio.hi < U and Q(1,50) < Q(59,64)
    else:
        p,y,r = roots.first(K,4,E)
        assert p == Q(59,64)**2 and (2*p-1)**2 == P_FAST
        assert y/(1-p) == Q(173,205)
    for i in range(count):
        inspect_step(case,i,stages[i],stages[i+1])
    return probability


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    free = inspect(0)
    fast = inspect(1)
    diff = free-fast
    assert diff.lo*10**6 > 53*U
    print("success difference =",diff.digits(42)+"...")
    print("PASS: all three transitions obey the continuous allocation bounds")
