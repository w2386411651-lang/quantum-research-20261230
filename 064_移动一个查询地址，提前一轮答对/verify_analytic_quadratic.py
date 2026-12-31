"""Rational verification for capacity-analytic-quadratic.md, Python standard library.
Run python -B verify_analytic_quadratic.py with assertions enabled.
"""
from fractions import Fraction as Q

rho, f = Q(13,12), Q(1,12)


def bounds():
    w = Q('.43')
    d = 1-w/4
    assert (1-w*rho**2/4)/10 > f
    v = Q('.36')
    assert v*(v-Q('.043')) > w*(1+Q('.043'))/4
    assert Q('.4')*v/(1-v) < Q('.23')
    assert Q('.4')*v/(1+Q('.77')-Q('.23')*v) < Q('.09')
    assert Q('.4')/(1+Q('.91')-Q('.09')*v) < Q('.22')
    assert Q('.22')*v < Q('.08') and Q('.22')/(2*rho) < Q('.102')
    assert 1+v/(6*(1+v)) < Q('1.045')
    assert Q('1.045')*2*Q('.102')*(1+v)/d < Q('.326')
    assert Q('.326')*w/4 < Q('.036')
    assert Q('.1')+Q('.326')*v/2 < Q('.16')
    assert Q('.92')-Q('.036')-Q('.16')*w > Q('.8')
    assert rho-2-Q('.4')-rho*w/5+rho*(2-w*Q('.60'))>0
    assert rho**2/4 < Q('.30')
    assert Q(1,4)*(2-3*Q(1,4)) > Q(7,48)
    assert Q(7,48)-w/16 > Q('.118')
    assert Q(1,4)*(2-w/4) > Q('.47')
    assert Q(7,64)/(1-w*Q(7,64)) < Q('.115')
    assert Q(1,8)/(1-w*Q(7,64)) < Q('.132')
    for b in [Q(1,2), Q(3,5)]:
        assert (3*rho-4*b)>0
        assert sum(x*(x-b)**2 for x in (Q(7,12),Q(1,2)))/d < Q('.006')
    for z in [Q(1,8),rho/3]:
        assert z*(Q(1,2)-z)**2 > Q('.006')
    assert Q(17,24)*(Q(17,24)-Q('.6'))**2 > Q('.006')


def partitions(m,n,K):
    if not m:
        yield ()
    elif K:
        for j in range(min(m,n),0,-1):
            for rest in partitions(m-j,j,K-1):
                yield (j,)+rest


def verify(K,Z,g,u,v,n):
    Z,g,u,v = map(Q,(Z,g,u,v))
    t = Q(1,K)
    A,a = 1+t*Z*g,Z+v-u
    w = 4*u*v/(Z*a)
    assert 0 <= u <= v and u<Z and v>0 and 0<=w<=Q('.43')
    assert (Z-u)*(1-t*v*g)>2*t*rho*a
    m = 13*n//12
    cp = (1-2*t*rho)/A
    nu = v/(Z+v)
    b = u-v-t*g*(v*(Z-u)+u*(Z+v)/A)
    def r(c):
        return v-u*c*c-u*v*(1-c)**2/Z
    def ell(c):
        return a*c-r(c)
    merge = r(cp)*(1-w*rho*rho/4)>w*ell(cp)*f
    terms = []
    for j in range(n+1):
        x = Q(j,n)
        D = Z*a-4*u*v*x*(1-x)
        terms.append((x/D,x*(1-x)/D))
    def ratio(p):
        D = (Z*a)**2-4*u*v*Z*a*(rho-rho*rho+2*p)+(4*u*v)**2*p*(1-rho+p)
        L = Z*a*(rho-rho*rho+2*p)-8*u*v*p*(1-rho+p)
        R = Z*a*rho-4*u*v*p*(2-rho)
        P = Z*a*rho**2-8*u*v*p*(rho-2*p)
        H = A*D+4*t*u*(Z+v)*L
        N = g*D+4*(a*R+(u-v)*L)-4*t*(g*v*(Z-u)*L+a*P)
        assert H>0 and N/H == g/A+4*(a*(R-t*P)+b*L)/H
        return N/H,H
    def score(xs):
        R,L = (sum(terms[i][j] for i in xs) for j in (0,1))
        c = (1-2*t*(Z*a*R-2*u*v*L))/(A+4*t*u*(Z+v)*L)
        V = g*c*c+K*(1-c)**2/Z+4*(a*c*R-r(c)*L)
        if sum(xs)==m:
            assert nu<c<=cp and ell(c)>0
            if len(xs)==2:
                assert ratio(Q(xs[0]*xs[1],n*n))[0] == V
            if xs==((m+1)//2,m//2) and not merge:
                assert 0<=r(c)<=w*ell(c)/5
        return V
    table = []
    for j in range(m-n,m//2+1):
        p = Q(j*(m-j),n*n)
        V,H = ratio(p)
        table.append((p,V,H))
    for z,M,_ in table:
        S = (M-g/A)/4
        G = b-4*t*u*(Z+v)*S
        B = A*S
        l = (-4*u*v*a*(2-rho-2*t*rho)+(2*Z*a-8*u*v*(1-rho))*G
             +8*u*v*B*(Z*a-2*u*v*(1-rho)))
        h = -8*u*v*(G+2*t*a+2*u*v*B)
        for p,V,H in table:
            assert (V-M)*H == 4*(p-z)*(l+h*(p+z))
    best = max(x[1] for x in table)
    wins = []
    count = 0
    for j in range(m+1):
        for xs in partitions(j,n,K):
            count += 1
            val = score(xs)
            assert val<=best
            if val==best:
                assert j==m and len(xs)==2
                wins.append(xs)
    if not merge:
        assert wins==[((m+1)//2,m//2)]
    return count,wins,merge


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    bounds()
    count = 0
    seen = set()
    for K,u,v in [(20,'0','.51'),(20,'.01','.01'),(20,'.01','.12'),
                  (20,'.14','.14'),(20,'.15','.15'),(20,'.17','.19'),
                  (100,'.21','.39'),(100000,'.325','.325')]:
        N,W,merge = verify(K,1,1,u,v,12)
        count += N
        seen.add(merge)
        if u=='.14':
            assert W==[(9,4)]
        print('K',K,'u',u,'v',v,'best',W,'merge test',merge)
    assert seen=={False,True}
    print('PASS: exact bounds, ratio and comparison identities,',count,'integer partitions.')
