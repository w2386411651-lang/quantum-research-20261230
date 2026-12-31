"""Numerical diagnostics for para-phase.md. Run python -B verify_phase.py.

The sweep uses doubles, recomputing close decisions in parallel_curve.Curve.
Samples probe the scaled remainder for R_L in (2), including cutoff switches.
These are finite checks, not proofs of the error estimates.
"""
from dataclasses import dataclass, field
from math import acos, asin, ceil, cos, pi, sin, sqrt

from parallel_curve import Curve

GROUPS = {"development": (3, 4, 8, 16), "cross-check": (5, 6, 7, 11, 32)}
CHECKPOINTS = (1_000, 10_000, 100_000)
X = CHECKPOINTS[-1]
GUARD = 2e-9  # in cutoff steps or fractions of H_+


@dataclass
class Stats:
    families: int = 0
    cases: int = 0
    guarded: int = 0
    spots: int = 0
    corrected_l: int = 0
    corrected_test: int = 0
    corrections: list = field(default_factory=list)
    samples: int = 0
    near_left: int = 0
    near_right: int = 0
    switches: int = 0
    direct_error: float = 0.0
    density: dict = field(default_factory=dict)
    count_error: dict = field(default_factory=dict)
    residual: dict = field(default_factory=dict)


def record(table, key, value, location):
    if key not in table or value > table[key][0]:
        table[key] = value, location


def probe(K, m, n, L, beta, ell, phi_c, psi_c, a, r, z, stats):
    """Return L^(3/2) times the absolute remainder, independent of x."""
    theta = asin(1 / sqrt(L))
    A = (K - 2 + 2 * cos(2 * ell * beta)) / K
    chi = acos(a * A)
    # Evaluate (chi - psi_c)/2 via the cosine difference identity.
    half = asin(2 * a * sin(phi_c + beta*z) * sin(beta*z)
                / (K * sin((chi + psi_c) / 2)))
    diff = z - half / theta
    # Independent direct evaluation at P=1, before scaling.
    real = ell + (pi/2 - chi) / (2*theta)
    base = phi_c / (2*beta) + (pi/2 - psi_c) / (2*theta)
    discrepancy = abs(real - base - diff)
    if discrepancy > 1e-10:
        raise ArithmeticError((K, m, n, "R_L - G_L", discrepancy))
    stats.direct_error = max(stats.direct_error, discrepancy)
    remainder = diff + (K-1) * r * (1-r) * (1-2*r) / (3*L)
    return abs(remainder) * L * sqrt(L)


def sweep(K, m, stats):
    k = K - 1
    j = m % K
    limit = 1 - sqrt(j * (K-j) / k) / m
    a = sqrt(k / K)
    c = (K-2) / K
    cos_c = (K-2) / (2*k)
    phi_c = acos(cos_c)
    psi_c = acos(c/a)
    B_factor = 2 / sqrt(K)
    count = 0
    stats.families += 1
    stats.cases += X-m
    spots = {m+1, 2*m, *CHECKPOINTS}

    for n in range(m+1, X+1):
        N = K*n
        L = N/m
        beta = asin(sqrt(m/n))
        w = acos(cos_c * cos(beta)) / (2*beta) - 0.5
        ell = ceil(w)
        angle = 2*ell*beta
        B = B_factor * sin(angle)
        C = c - (1+c)*cos(angle)
        H_star = C*C / (k*B*B + C*C)
        H_low = j*(K-j) / (m*(N-m))
        H_high = k*m / (N-m)
        valid = H_low <= H_star
        guarded = (abs(w-round(w)) <= GUARD or
                   abs(H_low-H_star) <= GUARD*H_high)
        if guarded or n in spots:
            exact = Curve(K, n, m)
            if guarded:
                stats.guarded += 1
                stats.corrected_l += ell != exact.l
                stats.corrected_test += valid != exact.valid
                if (ell, valid) != (exact.l, exact.valid):
                    stats.corrections.append((K, m, n, ell, exact.l, valid, exact.valid))
                ell, valid = exact.l, exact.valid
            else:
                stats.spots += 1
                if (ell, valid) != (exact.l, exact.valid):
                    raise ArithmeticError((K, m, n, "unguarded mismatch"))
        count += valid
        if n in CHECKPOINTS:
            record(stats.density, n, abs(count/(n-m) - limit), (K, m))
            record(stats.count_error, n, abs(count - n*limit)/sqrt(n), (K, m))

        if n < 64*m:
            continue
        Y = phi_c / (2*beta)
        r = (Y - 0.5) % 1.0
        z = ell - Y
        near = min(r, 1-r) <= 1/sqrt(L)
        switch = abs(z - (0.5-r)) > 0.5
        if near or switch or n % 257 == 0 or n in CHECKPOINTS:
            stats.samples += 1
            stats.near_left += near and r > 0.5
            stats.near_right += near and r <= 0.5
            stats.switches += switch
            scaled = probe(K, m, n, L, beta, ell, phi_c, psi_c, a, r, z, stats)
            band = "n<=1000" if n <= 1000 else ("1000<n<=10000" if n <= 10000 else "n>10000")
            for bucket in ("all", "near" if near else "other", band):
                record(stats.residual, bucket, scaled, (K, m, n))
            if switch:
                record(stats.residual, "switch", scaled, (K, m, n))
    if j == 0 and count != X-m:
        raise ArithmeticError((K, m, "divisible family"))
    fraction = count/(X-m)
    print(f"{K:2d} {m:2d} {count:6d} {X-m:6d} {fraction:.9f} "
          f"{limit:.9f} {fraction-limit:+.9f}")


def report(stats):
    print(f"families={stats.families} block_lengths={stats.cases} "
          f"guarded={stats.guarded} extra_exact_spots={stats.spots} "
          f"cutoffs_corrected={stats.corrected_l} tests_corrected={stats.corrected_test}")
    for K, m, n, ell, exact_l, valid, exact_valid in stats.corrections:
        print(f"  corrected {(K, m, n)} ell={ell}->{exact_l}, test={valid}->{exact_valid}")
    for n in CHECKPOINTS:
        error, family = stats.density[n]
        scaled, where = stats.count_error[n]
        print(f"X={n:6d} max |fraction-limit|={error:.9f} at {family}, "
              f"max |count-X*limit|/sqrt(X)={scaled:.9f} at {where}")
    print(f"samples={stats.samples} near_left={stats.near_left} "
          f"near_right={stats.near_right} switches={stats.switches} "
          f"max direct discrepancy={stats.direct_error:.3g}")
    for bucket, (value, where) in sorted(stats.residual.items()):
        print(f"max scaled residual ({bucket})={value:.9f} at {where}")


def main():
    for name, blocks in GROUPS.items():
        print(f"\n{name}, m < n <= {X}")
        print(" K  m   hits  total fraction    limit       difference")
        stats = Stats()
        for K in blocks:
            for m in sorted({1, 2, 3, K, K+1}):
                sweep(K, m, stats)
        report(stats)


if __name__ == "__main__":
    main()
