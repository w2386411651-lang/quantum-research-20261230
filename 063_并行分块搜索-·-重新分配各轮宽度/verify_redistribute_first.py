"""Sharp first-round savings in ideal block identification.

Python 3.11+, python-flint 0.9.0, assertions enabled. The last round uses
the parity-dependent nearest two-block split. Coordinate N (zero-based) is the deficit
delta in units of a single block, replacing the unused x_1 coordinate.
"""
from fractions import Fraction

from verify_spread_prefix import global_step
from verify_spread_threshold import farey
from verify_saving_example import Instance, B, Jet, Mat, CASES, sqrt, branch, ctx, sh


ctx.prec = 320
FIRST = [32, 33, 2642, 768, 1176]
ERROR = ["9.74e-17","3.71e-16","3.72e-25","1.18e-25","1.65e-25"]
SCALE = 10**38
LIMIT = 10**17
LOWER = [
    3189519482898443572527040360425761030,
    3052828779309709433472016110751482048,
    37852041329577176143547980950361184,
    130341888505278036836869000385939607,
    85045749038568150639221786797300661,
]


class First(Instance):
    def __init__(self, i):
        args = CASES[i][:4]
        super().__init__(*args)
        self.row = i
        self.active = i < 2
        self.N = self.j-1
        self.seed = Instance(*args).center(True)
        self.seed[self.N] = B(0)
        self.z = B(0)

    def system(self, U, both=True, full=False, z=None):
        sh.f, sh.rho, sh.H = self.f, self.rho, self.rho/2
        N = self.N
        t, rho = self.t, self.rho
        A, S, d, k, lam = self.A, self.S, self.d, self.k, self.lam
        delta, Z, u, v, tau = U[N], *U[-4:]
        E = branch(Z, u, v, t, 1/v)
        F = branch(Z, u, v, t, 1/v, self.z if z is None else z)
        avg = [a+tau*(b-a) for a,b in zip(E,F)]
        p = sqrt(t)*E[0]/2
        C = sqrt(1-p*p)
        eq = [1-avg[2], 1-avg[4]-avg[1]/(4*v*v), (F[0]-E[0])/4]
        trace = []
        for i in range(N, 1, -1):
            x, a = U[N+i-1], U[i-1]
            ap = U[i-2] if i > 2 or self.active else B(0)
            ell = S*p/C
            y = A*x-ell
            det = (1-A*d*a)*(1+A*d*ap)+d*d*a*ap
            L = ((1+A*d*ap)*y-d*ap*x)/det
            H = ((1-A*d*a)*x+d*a*y)/det
            mu, nu = L*a, H*ap
            T = k*(mu*mu+nu*nu-2*lam*mu*nu)
            R = d*x-k*(mu-lam*nu)
            eq.append(x*x+T-1)
            if i == N:
                eq.extend([a-u*C*R/sqrt(rho*(1-rho*t)), avg[3]-C*C*R*R])
            else:
                eq.append(W-R)
            trace.append((p, C, x, y, ell, L, H, mu, nu, R, T, det))
            D = sqrt(y*y+T)
            W = (d*y+k*(nu-lam*mu))/D
            p, C = A*p+S*C*x, C*D
        g = self.f-delta
        eq.extend([p-(A+2*t*delta), (C*W)*(C*W)-4*t*g*(1-g) if self.active else U[0]])
        assert len(eq) == len(U)
        return (trace,E,F) if full else eq

    def center(self, both=True):
        a = self.seed[:]
        for _ in range(12):
            R,H = self.derive(a,True)
            step = H.solve(R).entries()
            a = [(x-dx).mid() for x,dx in zip(a,step)]
            if all(abs(x)<B("1e-60") for x in step):
                return a
        raise AssertionError("No Newton proposal")

    def jet(self, a, z):
        size = len(a)+1
        u = [Jet(x,[B(int(i==j)) for j in range(size)])
             for i,x in enumerate(a+[z])]
        eq = self.system(u[:-1],z=u[-1])
        H = Mat([x.d[:-1] for x in eq])
        h = Mat([[x.d[-1]] for x in eq])
        return H,h

    def strip(self, center):
        height = B(1)/(4*self.n*self.n)
        z = height/2+B(0,(height/2).upper())
        assert z.contains(0) and z.contains(height)
        F,A = self.derive(center,True)
        C = Mat([[x.mid() for x in row] for row in A.inv().tolist()])
        assert not C.det().contains(0)
        _,h = self.jet(center,B(0))
        radii = [(2*height*abs(x)+B("1e-26")).upper() for x in (C*h).entries()]
        for step in range(8):
            Y = [a+B(0,r) for a,r in zip(center,radii)]
            M,h = self.jet(Y,z)
            R = (C*M).tolist()
            need = []
            for i,(x,y,row) in enumerate(zip((C*F).entries(),(C*h).entries(),R)):
                need.append(abs(x)+height*abs(y)+sum(
                    abs(w-int(i==j))*r for j,(w,r) in enumerate(zip(row,radii))))
            if all(x<B(".9")*r for x,r in zip(need,radii)):
                return Y,z,(-M.solve(h).entries()[self.N]*self.n)
            radii = [max(r,(2*x).upper()) for x,r in zip(need,radii)]
        raise AssertionError("no contraction")

    def check(self,Y,z):
        tr,E,F = self.system(Y,full=True,z=z)
        delta,Z,u,v,tau = Y[self.N], *Y[-4:]
        assert 0 < tau < 1 and Z > u > 0 and v > u
        assert E[0] > 0 and F[0] > 0 and E[1] > 0 and F[1] > 0
        t, rho, f = self.t, self.rho, self.f
        g = 1/v
        a = Z+v-u
        w = 4*u*v/(Z*a)
        assert w<B(".43") and (Z-u)*(1-t*v*g)>2*t*rho*a
        assert w*Z/(v-u)<2 and rho<B("1.1")
        P = 4*u*v
        V = E[0]
        G = 4*(u-v-t*g*v*(Z-u))-V*(4*t*u*(Z+v))
        D = g-V*(1+t*Z*g)
        C2 = D*P**2-2*P*G-16*t*a*P
        assert C2 > 0 and rho*rho/4-z>f
        assert 0 < delta < f and f < B(".1") and self.A > B(".9")
        s = self.K/V
        for i,row in zip(range(self.N,1,-1),tr):
            p,C,x,y,ell,L,H,mu,nu,R,T,det = row
            assert s > 0 and 0 < p < 1 and C > 0 and 0 < R < 1
            assert x > 0 and H > 0 and det > 0 and ell > 0
            assert L>0 and y>0 and mu>0
            Zi = ell*s/L
            vi = Zi*mu/R
            den = self.d*y+self.k*(nu-self.lam*mu)
            assert den>nu>=0
            ui = Zi*nu/den
            global_step(t,f,Zi,ui,vi,self.K/s)
            pp = self.A*p+self.S*C*x
            assert pp>0
            s = H*p*s/(L*pp)
        # s=s_1, ui=v_1. At the inactive endpoint xi_1=nu_2=0 exactly.
        assert 0 <= ui/s < min(B(".006").lower(), t.lower())
        g = f-delta
        if self.active:
            assert 0 < ui/s and Y[0] > 0
        else:
            assert ui == 0
            h = mu/y
            R1sq = (self.d-self.k*self.lam*h)**2/(1+self.k*h*h)
            excess = 4*t*((1+g)*(1-t*(1+g))*R1sq-g*(1-g))
            print("  excess",excess.str(12))
            assert 0 < excess < B("2e-10")
        # Adjacent rounded first widths in [1.09,1.10], and
        # the largest required r_1^2 below t.
        assert 4*t*g*(1-g)+B("2e-10")<t
        assert g-1/B(self.n)>B(".09") and g+1/B(self.n)<B(".1")
        assert self.n>3000 and self.K>3

        q = FIRST[self.row]-1
        left = B(1)/(q*self.n)
        gain = 4*t*(left-delta)*(self.A+t*(left+delta)-(ui/s)*(1-2*f+left+delta))

        assert delta<left<f and gain>0
        error = ((1+s*gain/v).sqrt()-1)**2/self.K
        assert error>B(ERROR[self.row])
        print("  q <=",q,"failure >",ERROR[self.row])

    def verify(self, q):
        print("K n m J =",int(self.K.unique_fmpz()),self.n,self.m,self.j,flush=True)
        root = self.enclose(True)
        center = [x.mid() for x in root]
        box,z,slope = self.strip(center)
        assert all(x.contains(y) for x,y in zip(box,root))
        assert B("-.04") < slope < 0
        S = box[self.N]*self.n
        first = FIRST[self.row]
        assert 0 < S and first-1 < 1/S < first
        self.check(box,z)
        S0 = root[self.N]*self.n
        a = LOWER[self.row]
        assert a < S0*SCALE < a+1
        print("  S(0)",S0.str(40),"S'(z)",slope.str(8))
        print("  first q",first,"1/S range", (1/S).str(10))
        # dS/dz<0, so the exact savings rate is largest at even m*q.
        # Compare to the same rational truncation for every q <= LIMIT.
        assert B(".04")/(4*self.n*self.n)<B("1e-9")
        low,high = Fraction(a,SCALE), Fraction(a+1,SCALE)
        denom = 1
        while denom <= LIMIT:
            margin = Fraction(1,10**9*denom*denom)
            _,_,_,b,_,_ = farey(low-margin,high)
            assert b > min(2*denom-1,LIMIT)
            denom *= 2
        if q <= LIMIT:
            print("  q",q,"maximum removable first slots",q*a//SCALE)
        else:
            zq = B((self.m*q)%2)/(4*self.n*self.n*q*q)
            saving = (q*(S0+slope*zq)).floor()
            lo = int(saving.lower().floor().unique_fmpz())
            hi = int(saving.upper().ceil().unique_fmpz())
            print("  q",q,"maximum removable first slots",lo if lo==hi else (lo,hi))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--scale",type=int,default=10**6)
    args = parser.parse_args()
    if args.scale<1:
        parser.error("Require a positive integer scale.")
    for i in range(5):
        First(i).verify(args.scale)
    print("PASS: five sharp first-round cutoffs and parity-independent floors up to",LIMIT)
