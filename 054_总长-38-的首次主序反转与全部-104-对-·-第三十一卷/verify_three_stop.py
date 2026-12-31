"""Exact finite checks of capacity-three-stop.md, standard Python 3.11+.

Rational Gram transforms, query reflections and outcome probabilities.
The only radicals in readout comparisons are squared with sign checks.
"""
from fractions import Fraction as F
from collections import Counter

stats = Counter()


def matrix(n, f):
    return [[f(i,j) for j in range(n)] for i in range(n)]


def add(*args):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*args)]


def gram(a,b=None):
    b = a if b is None else b
    return [[sum(x*y for x,y in zip(row,col)) for col in b] for row in a]


def psd(m):
    assert m == [list(row) for row in zip(*m)]
    a = m
    while a:
        pivot = a[0][0]
        assert pivot >= 0
        if pivot:
            a = [[x-r[0]*y/pivot for x,y in zip(r[1:],a[0][1:])] for r in a[1:]]
        else:
            assert not any(a[0])
            a = [r[1:] for r in a[1:]]
    stats["PSD"] += 1


def squares(w):
    """Entrywise squares of the real projection with diagonal w."""
    n = len(w)
    nonint = [i for i,x in enumerate(w) if x not in (0,1)]
    if not nonint:
        return matrix(n,lambda i,j: w[i] if i==j else F(0))
    i,j = nonint[:2]
    a,b = w[i],w[j]
    s = a+b
    u = list(w)
    if s<=1:
        u[i],u[j] = s,F(0)
        source,ratio,cross = i,a/s,a*b
        stats["low pair"] += 1
    else:
        u[i],u[j] = F(1),s-1
        source,ratio,cross = j,(1-a)/(2-s),(1-a)*(1-b)
        stats["high pair"] += 1
    p = squares(u)
    p[i][i],p[j][j] = a*a,b*b
    p[i][j] = p[j][i] = cross
    for z in range(n):
        if z in (i,j):
            continue
        x = p[source][z]
        p[i][z] = p[z][i] = x*ratio
        p[j][z] = p[z][j] = x*(1-ratio)
    assert all(sum(row)==w[i] for i,row in enumerate(p))
    return p


def indices(sizes):
    return [i for i,n in enumerate(sizes) for _ in range(n)]


class Region:
    def __init__(self,start,p,r,k):
        n = sum(p)
        assert sum(r)==n and max(p)*k<=n<=min(r)*k
        self.start,self.n,self.k,self.r = start,n,k,r
        self.addr = range(start,start+n)
        u,v = indices(p),indices(r)
        self.old,self.new = u,v
        w = [F(k*a,n) for a in p]
        q = squares(w)

        def hplus(i,j):
            if v[i]!=v[j]:
                return F(0)
            size = r[v[i]]
            return F(k,n) if i==j else F(n-k,n*(size-1))

        minus = matrix(n,lambda i,j: q[u[i]][u[j]]*F(n,k*p[u[i]]*p[u[j]]))
        plus = matrix(n,hplus)
        for h in (minus, plus):
            assert all(sum(row)==1 and row[i]==F(k,n) for i,row in enumerate(h))
        for i in range(n):
            for j in range(n):
                if u[i]==u[j]:
                    assert minus[i][j]==F(k,n)
                if v[i]!=v[j]:
                    assert plus[i][j]==0
        def layers(h):
            f = matrix(n,lambda i,j:h[i][j]-F(1,n))
            g = matrix(n,lambda i,j:F(i==j)-h[i][j])
            psd(f)
            psd(g)
            return f,g
        self.fm,self.gm = layers(minus)
        self.fp,self.gp = layers(plus)
        self.d2,self.c2 = F(k-1,n),F(n-k,n)

    def split(self,m):
        # Works for a cross Gram too, without a symmetry assumption.
        n = self.n
        b = q = z = F(0)
        for i,a in enumerate(self.addr):
            for j,h in enumerate(self.addr):
                v = m[a][h]
                b += v
                q += v*self.fm[i][j]
                z += v*self.gm[i][j]
        assert (self.d2 or q==0) and (self.c2 or z==0)
        return b/(n*n),q/n,z/n

    def readout(self,m,ok):
        # One stopping event with this reported region.  The actual
        # marked input is in this region as well.
        b,q,z = self.split(m)
        bo,qo,zo = self.split(ok)
        k,n = self.k,self.n
        assert min(b,q,z,bo,qo,zo)>=0 and qo==(k-1)*bo
        old = bo+qo+zo
        total = b+q+z
        assert 0<=old<=total
        if old<total:
            stats["old wrong block"] += 1
        rad = (k-1)*b*q
        # Exact sign of a + d sqrt(rad); avoid an unsigned squaring.
        def nonneg(a,d):
            if not rad or not d:
                return a>=0
            if d>0:
                return a>=0 or d*d*rad>=a*a
            return a>=0 and a*a>=d*d*rad
        line = (b+(k-1)*q)/k+z
        coef = F(2,k)
        assert nonneg(line-old,coef)
        # Entire answer subspace. Project onto the block-uniform
        # direction and its orthogonal complement using H_+.
        t = q/self.d2 if self.d2 else F(0)
        for label in self.new:
            sum0 = sum1 = F(0)
            for j,size in enumerate(self.r):
                hit = (label==j)
                factor = F(hit,size)-F(1,n)
                a = size*(b/n+factor*factor*t)
                d = 2*size*factor/(k-1) if k>1 else F(0)
                if hit:
                    a += (F(k,n)-F(1,size))*t+z
                    assert nonneg(a-line,d-coef)
                    if not nonneg(old-a,-d):
                        stats["strict success gain"] += 1
                assert nonneg(a,d) and nonneg(total-a,-d)
                sum0 += a
                sum1 += d
            assert sum0==total and sum1==0
            stats["readout"] += 1


class Test:
    def __init__(self,spec):
        self.g = []
        self.n = 0
        for p,r,k in spec:
            self.g.append(Region(self.n,p,r,k))
            self.n += sum(p)
        self.stopped = [F(0)]*self.n

    def phi(self,m):
        n = self.n
        out = matrix(n,lambda i,j:F(0))
        for g in self.g:
            for h in self.g:
                if g is h:
                    b,q,z = g.split(m)
                    q = q/g.d2 if g.d2 else F(0)
                    z = z/g.c2 if g.c2 else F(0)
                    for i,a in enumerate(g.addr):
                        for j,x in enumerate(g.addr):
                            out[a][x] = b+q*g.fp[i][j]+z*g.gp[i][j]
                else:
                    b = sum(m[i][j] for i in g.addr for j in h.addr)/(g.n*h.n)
                    for i in g.addr:
                        for j in h.addr:
                            out[i][j] = b
            assert all(out[i][i]==sum(m[x][x] for x in g.addr)/g.n for i in g.addr)
        return out

    def query(self,pre,cross,change,post):
        n = self.n
        before,c,d,after = map(self.phi,(pre,cross,change,post))
        assert all(change[i][j]==d[i][j]==0 for i in range(n) for j in range(n) if i!=j)
        # The new pre-query vectors coexist with mutually orthogonal
        # changes iff the following Schur residual is PSD.
        residual = [row[:] for row in before]
        coeff = []
        for y in range(n):
            val = d[y][y]
            if val==0:
                assert all(row[y]==0 for row in c)
                coeff.append(F(0))
                stats["idle columns"] += 1
                continue
            assert val>0
            coeff.append(-2*c[y][y]/val)
            assert coeff[-1]==1
            for i in range(n):
                for j in range(n):
                    residual[i][j] -= c[i][y]*c[j][y]/val
        psd(residual)
        result = matrix(n,lambda i,j:before[i][j]+c[i][j]*coeff[j]+c[j][i]*coeff[i]
                        +d[i][j]*coeff[i]*coeff[j])
        assert result==after
        stats["queries"] += 1

    def stopping(self,prev,continuation,branches):
        a = self.phi(prev)
        c = self.phi(continuation)
        out = [self.phi(u) for u,_ in branches]
        assert len(branches)==len(self.g)
        assert add(continuation,*[u for u,_ in branches])==prev
        assert add(c,*out)==a
        psd(c)
        for region,(u,ok),new in zip(self.g,branches,out):
            psd(new)
            region.readout(u,ok)
            for g in self.g:
                p = sum(u[i][i] for i in g.addr)/g.n
                if g is not region and p:
                    stats["old wrong region"] += 1
                for i in g.addr:
                    assert new[i][i]==p
                    self.stopped[i] += p
                    stats["event matches"] += 1


def reflect(v,w):
    c = 2*sum(a*b for a,b in zip(v,w))/sum(x*x for x in w)
    return [a-c*b for a,b in zip(v,w)]


def noisy():
    # Two nondivisible regions, an actual merger, and a virtual empty label.
    a = Test([((2,2,2,2),(5,3),3), ((1,1,1,2,2),(4,3),3),
              ((2,1),(3,),1), ((1,),(1,),1)])
    n = a.n
    v = reflect([F(i==0) for i in range(n)],[1+(i%4) for i in range(n)])
    state = [v[:] for _ in range(n)]
    for t in range(4):
        # At t=3 all surviving paths stop. Earlier stopping probabilities
        # depend on the workspace coordinate.
        scales = [(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(8,17),F(15,17))]
        alpha,beta = zip(*[(F(1),F(0)) if t==3 else scales[(i+t)%3] for i in range(n)])
        stop = matrix(n,lambda i,j:state[i][j]*alpha[j])
        cont = matrix(n,lambda i,j:state[i][j]*beta[j])
        branches = []
        for g in a.g:
            rows = [[row[j] for j in g.addr] for row in stop]
            ok = [[x if i in g.addr and g.old[i-g.start]==g.old[j] else F(0)
                   for j,x in enumerate(row)] for i,row in enumerate(rows)]
            branches.append((gram(rows),gram(ok)))
        if t>0:
            assert len({sum(x*x for x in row) for row in stop})>1
        a.stopping(gram(state),gram(cont),branches)
        if t==3:
            break
        pre = [reflect(row,[1+((j+3*t)%5) for j in range(n)]) for row in cont]
        assert gram(pre)==gram(cont)
        post = matrix(n,lambda i,j:-pre[i][j] if i==j and i!=n-1 else pre[i][j])
        diff = matrix(n,lambda i,j:post[i][j]-pre[i][j])
        a.query(gram(pre),gram(pre,diff),gram(diff),gram(post))
        state = [reflect(row,[1+((2*j+t)%7) for j in range(n)]) for row in post]
        assert gram(state)==gram(post)
    assert all(p==1 for p in a.stopped)


def exact():
    # Scan eight addresses exactly, stopping at the first 1, or reporting
    # empty after eight negative tests. One standard bit query per test.
    a = Test([((2,2,2,2),(5,3),3), ((1,),(1,),1)])
    n = a.n
    def mask(indices):
        return matrix(n,lambda i,j:F(i in indices and j in indices))
    for t in range(n-1):
        pre = mask(range(t,n))
        post = add(mask([t]),mask(range(t+1,n)))
        c = matrix(n,lambda i,j:-F(i>=t and j==t))
        d = matrix(n,lambda i,j:F(2*(i==j==t)))
        a.query(pre,c,d,post)
        final = t==n-2
        hit = mask([t])
        empty = mask([n-1]) if final else mask([])
        cont = mask([]) if final else mask(range(t+1,n))
        a.stopping(post,cont,[(hit,hit),(empty,empty)])
    assert all(p==1 for p in a.stopped)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    # Check additional projection endpoints, including a zero internal layer.
    Region(0,(5,5,5,5,4),(8,8,8),3)
    Region(0,(1,1,1),(1,1,1),3)
    noisy()
    exact()
    for key in ("strict success gain","low pair","high pair","old wrong region",
                "old wrong block","idle columns"):
        assert stats[key]>0
    print(dict(stats))
    print("PASS")
