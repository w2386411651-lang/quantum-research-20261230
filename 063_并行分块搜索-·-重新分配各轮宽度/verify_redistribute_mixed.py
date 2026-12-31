"""Second independent family of variable-width schedules, using coherent
splits on the penultimate queries. Only the standard library is needed.
"""
from verify_redistribute_replay import I, T
from pathlib import Path
from csv import DictReader


def replay(K, n, widths, pars):
    J = len(widths)
    assert K > 2 and all(n < z < 2*n for z in widths[:-1])
    assert 0 < widths[-1] < n and len(pars)==J-1
    t = I(1)/K
    h, s = t.sqrt(), (1-t).sqrt()
    r = I(pars[-1][0])/10**7
    assert pars[-1][1:] == [0,0,0] and 0 < r.lo < T
    output = (1-r**2).sqrt()
    p, b = h*output, s*output
    rho = I(widths[-1])/n
    W = 2*(rho*(1-rho)).sqrt()
    p, r = ((1-2*rho*t)*p+2*rho*h*s*b+h*W*r,
            abs(h*W*p+(2*rho-1)*r-s*W*b))
    for i in range(J-2, 0, -1):
        b = (1-p**2-r**2).sqrt()
        sn, e1, e2, e3 = [I(z)/10**7 for z in pars[i-1]]
        assert min(e1.lo,e2.lo,e3.lo) >= 0
        u, v, w = p*e1, r*e2, b*e3
        p, r, b = p*(1-e1**2).sqrt(),r*(1-e2**2).sqrt(),b*(1-e3**2).sqrt()
        rho = I(widths[i])/n
        f = rho-1
        A = 1-2*rho*t
        S = 2*(rho*t*(1-rho*t)).sqrt()
        d = (f*(1-f)/(rho*(1-rho*t))).sqrt()
        k = 1-d**2
        lam = (1-2*f-A*d**2)/k
        sigma = (k*(1-lam**2)).sqrt()
        co = (1-sn**2).sqrt()
        p, r = (A*p+S*(d*r+k.sqrt()*b*co),
                abs(S*d*p-(1-2*f)*r+d*(1-2*f-A)/k.sqrt()*b*co+sigma*b*sn))
        if any(pars[i-1][1:]):
            assert widths[i]%2 == 0
            a = (2*t).sqrt()
            b0 = (1-2*t).sqrt()
            W = (rho*(2-rho)).sqrt()
            pu = A*u+rho*a*b0*w+a*W*v
            ru = a*W*u+(rho-1)*v-b0*W*w
            p, r = (p**2+pu**2).sqrt(), (r**2+ru**2).sqrt()
    assert p.lo > 0 and r.lo > 0 and (1-p**2-r**2).lo > 0
    rem = widths[0]-n
    f = I(rem)/n
    P0 = (1-2*t)**2
    P1 = (1-2*(1+f)*t)**2
    R1 = 4*t*f*(1-f)
    jump = 8*t*(rem//2)*((rem+1)//2)/(n*n)
    mu = (P0-p**2)/(P0-P1)
    w = (r**2-mu*R1)/jump
    probs = [1-mu, mu-w, w]
    assert min(z.lo for z in probs)*1000000 > T
    assert max(z.hi for z in probs) < T
    return probs


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    root = Path(__file__).resolve().parent
    rows = {}
    with (root/"redistribute-mixed.csv").open(encoding="utf8", newline="") as f:
        for a in DictReader(f):
            key = tuple(int(a[x]) for x in ("K", "n", "m"))
            ws, ps = rows.setdefault(key, ([], []))
            assert int(a["i"]) == len(ws)+1
            if ws:
                ps.append([int(a[q]) for q in ("y","p","r","b")])
            else:
                assert all(not a[q] for q in ("y","p","r","b"))
            ws.append(int(a["width"]))
    expected = [(99,3434,3751,7,50),(99,3499,3822,7,51),
                (894,6332,6917,22,110),(1336,26843,29321,27,476),
                (1336,38033,41544,27,675)]
    assert len(rows) == len(expected)
    for K,n,m,J,saved in expected:
        w, pars = rows[K,n,m]
        assert len(w) == J and sum(w) == J*m-saved
        assert max(w) > m and min(w) < n
        pr = replay(K,n,w,pars)
        print("n", n, "sum", sum(w), "saved", saved, "first probabilities [truncated]")
        print(*(p.decimal() for p in pr))
    print("PASS: five exact constructions from integer parameters, all weights > 0.000001.")


if __name__ == "__main__":
    main()
