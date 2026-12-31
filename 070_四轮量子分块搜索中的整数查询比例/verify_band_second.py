"""Independent four-round point checks via grouped address coordinates.

Requires only verify_wide for outward arithmetic. No finite-step scalar
formulas, derivative tables or numerical solution imported from the main test.
"""
from fractions import Fraction as Q
from verify_wide import AD, I, U, box, dot, inverse

K = 10000
V4 = Q(1,2)


def block(x,Z,u,v):
    # Coordinates on flipped / unflipped addresses in one block.
    # D=diag(-1,1); B subtracts the weighted block mean.
    # Invert M=Z I + v B - u D B D on De and e respectively.
    a,b = Z+(v-u)*(1-x), -(v+u)*(1-x)
    c,d = -(v+u)*x, Z+(v-u)*x
    det = a*d-b*c
    return x, det, ((-d-b)/det, (a+c)/det), ((d-b)/det,(a-c)/det)


def sector(pair,Z,u,v,s):
    # Solve (M+s P) w = D e, P the global mean. Other K-2 blocks
    # contribute one common coordinate; include them with weight (K-2)/K.
    terms = [block(x,Z,u,v) for x in pair]
    empty = (K-2)/Z
    def mean(i):
        return (empty+sum(t[0]*t[i][0]+(1-t[0])*t[i][1] for t in terms))/K
    den = 1+s*mean(3)
    p = mean(2)/den
    c0 = (1-s*p)/Z
    a, mass = (K-2)*c0,(K-2)*c0*c0
    q,r = 0,0
    for x,delta,b,c in terms:
        lo,hi = (y-s*p*z for y,z in zip(b,c))
        a += (1-x)*hi-x*lo
        mass += (1-x)*hi*hi+x*lo*lo
        q += x*(1-x)*(hi-lo)*(hi-lo)
        r += x*(1-x)*(hi+lo)*(hi+lo)
    a /= K
    for t in terms:
        den *= t[1]
    # alpha, squared norm, then uniform and within-block masses
    # of w and Dw; den is a positive multiple of det(M+s P).
    return a, mass/K,p*p,q/K,a*a,r/K,den


def chain(y,m,n,check=False):
    # M = Z I + v B - u D B D. A rank-one subtraction s' D P D
    # attains a kernel at s'=1/<De,w>. Work backward from s4=K*v4.
    # V4 fixes the scale; unknowns are Z1..4, v1..3 and the mixing weight.
    rho = Q(m,n)
    E, F = (Q(1),rho-1), (Q(m//2,n),Q((m+1)//2,n))
    v = [box(0),*y[4:7],box(V4)]
    s = box(K*V4)
    out = []
    for i in (4,3,2,1):
        Z,u,w = y[i-1],v[i-1],v[i]
        b = sector(E,Z,u,w,s)
        if check:
            compare(E,F if i==4 else (rho/2,rho/2),Z,u,w,s,b,i)
        if i==4:
            c = sector(F,Z,u,w,s)
            out.append(c[0]-b[0])
            d = [x+y[-1]*(z-x) for x,z in zip(b,c)]
        else:
            d = b
        # Uniform and within-block masses match at each internal boundary.
        _,M,p,q,P,R,_ = d
        if i==4:
            out.append((K*p+q)/M-1)
        else:
            out.extend([p/M-p0,q/M-r0])
        s = 1/b[0]
        p0,r0 = P/M,R/M
    if check:
        # Primal success probability and telescoped dual bound agree.
        diff = p0-(V4+sum(y[:4]))/s
        assert diff.lo<=0<=diff.hi
    return out,p0


def jacobian(y,m,n):
    q = [AD(x,[box(int(i==j)) for j in range(8)]) for i,x in enumerate(y)]
    return [r.d for r in chain(q,m,n)[0]]


def solve(m,n):
    a = [box(Q(x)) for x in ['1.014','1.011','1.01','1.007','.045','.098','.224','.0012']]
    for i in range(9):
        r = chain(a,m,n)[0]
        mat = inverse(jacobian(a,m,n))
        a = [box((x-dot(row,r)).midpoint()) for row,x in zip(mat,a)]
    rad = U//10**72
    y = [x+I(-rad,rad) for x in a]
    J = jacobian(y,m,n)
    C = inverse(J)
    loss = max(sum((int(i==j)-dot(row,col)).absmax()
                   for j,col in enumerate(zip(*J))) for i,row in enumerate(C))
    move = max(dot(row,chain(a,m,n)[0]).absmax() for row in C)
    assert 10*loss<U and 10*move<rad,(loss/U,move/rad)
    assert 0<y[-1].lo<y[-1].hi<U
    result=chain(y,m,n,True)[1]
    print(m,n,result.digits(37))
    return result


def compare(E,F,Z,u,v,s,b,i):
    rho = sum(E)
    # capacity-analytic-quadratic.md (3), also valid for 2*rho/3 < 1.
    assert 1<rho<Q(3,2) and (Z-u).lo>0 and u.lo>=0 and v.lo>0 and s.lo>0
    assert b[0].lo>0 and b[1].lo>0
    a = Z+v-u
    w = 4*u*v/(Z*a)
    c = (1-2*rho/K)/(1+Z/s)
    r = v-u*c*c-u*v*(1-c)*(1-c)/Z
    assert w.hi<U and ((Z-u)*(1-v/s)-2*rho*a/K).lo>0
    assert (r*(1-w*rho*rho/4)-w*(rho-1)*(a*c-r)).lo>0

    # At fixed sum, den*(alpha-alpha_E) is at most quadratic in p=x*y.
    # Indeed den is the product of the two local determinants times
    # 1+s*<e,M^-1 e>. The numerator arises by adding one more rank-one
    # update along De and taking its linear coefficient. Both determinants
    # are symmetric polynomials of degree <=2 in each block proportion:
    # only the two columns for this block depend on its proportion, affinely. For u=0,
    # M^-1 e=e/Z, den is constant and the numerator is affine in p.
    B = (Q(1,4),rho-Q(1,4))
    def quotient(pair):
        q = sector(pair,Z,u,v,s)
        assert q[-1].lo>0
        return q[-1]*(q[0]-b[0])/(pair[0]*pair[1]-E[0]*E[1])
    assert E[0]*E[1]<B[0]*B[1]<F[0]*F[1]
    mid,end = quotient(B),quotient(F)
    if i>1:
        assert mid.hi<end.lo
    if i<4:
        assert end.hi<0
    else:
        assert end.lo<=0<=end.hi and mid.hi<0


def main():
    global K
    K=10000
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    p = solve(13,12)
    even = solve(26,24)
    lo,hi = (30086850,27772477),(30086863,27772489)
    for m,n in [lo,hi]:
        assert 13*n-12*m==1
    assert lo[0]%2==0 and hi[0]%2==1
    # The lower neighbor attains the continuous bound. Any improvement
    # below 13/12 needs n>(13*n-12*m)*lo[1] with 13*n-12*m == n mod 12.
    assert hi[1]==lo[1]+12 and hi[1]<2*lo[1] and hi[1]%12==1
    d,e = solve(*lo)-p,solve(*hi)-p
    assert p.digits(23)=='0.00862152530568833661266'
    assert Q('1.9881e-11')*U<(even-p).lo<=(even-p).hi<Q('1.9882e-11')*U
    assert Q('-1.291e-18')*U<d.lo<=d.hi<Q('-1.290e-18')*U
    assert Q('7.30015e-18')*U<e.lo<=e.hi<Q('7.30016e-18')*U
    print('PASS: four independent grouped-matrix enclosures; minimum n =',hi[1])


    for K in (587934957,587934958):
        p=solve(13,12)
        lo,cur,hi=[solve(13*k+1,12*k+1)-p for k in (2335516,2335517,2335518)]
        assert lo.hi<0 and hi.lo>0
        if K==587934957:
            assert Q('1.256364e-32')*U<cur.lo<=cur.hi<Q('1.256366e-32')*U
        else:
            assert Q('-7.744589e-32')*U<cur.lo<=cur.hi<Q('-7.744587e-32')*U
        print('PASS: independent final transition test at',K)
    K=10000

if __name__=='__main__':
    main()
