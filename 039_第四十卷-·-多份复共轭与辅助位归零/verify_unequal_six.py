"""Two queries, S=6, maximum A=27. Exact fractions only."""
from fractions import Fraction as F
def simple(a,b):
    def dir(t):
        return (1-t*t)/(1+t*t),2*t/(1+t*t)
    c,d=F(2,3),F(25,27)
    x,y,z,u,v,w=map(F,(1,0,0,1,0,0))
    for m in [a,b]:
        C,D=dir(m)
        e,f=C*x+D*y,-D*u+C*v
        r=(c-1)*e-(1-c*c)*z
        q=(d-1)*f-(1-d*d)*w
        x+=C*r;y+=D*r
        u-=D*q;v+=C*q
        z=e+c*z;w=f+d*w
    return x*u+y*v,x*x+y*y-F(1,6)

def main():
    if not __debug__: raise SystemExit("keep assertions on")
    v0,t0=simple(F(6,53),F(7,29))
    assert v0==F(-468916274194093138,9457506168021382640625)<0
    assert t0==F(156385380712027,420333607467617006250)>0
    p,u,v,h,g,k=461,293,157,58,84,73
    expected=[(F(139,6),220,F(7839,4)),(F(1,18),F(2345,9),F(73171,36),F(13115,324)),
              (F(173,588),220,F(128911,196),F(389853,2401))]
    for index,(j,l) in enumerate(((0,0),(1,0),(0,1))):
        c=1-F(j,3)
        C=1-F(l,14)
        E=1-c*c
        D=1-C*C
        gap=p*c*C-u*c*c-v*C*C-h*E-g*D+F(k,6)
        b=u-k*c*c
        M=(100*c*C-p)/2
        d2=b*v-M*M
        row=[gap,b,d2]
        if j:
            r=E*c*k
            s=-50*E
            t=h*E-k*E*E
            row.append(d2*t-(v*r*r-2*M*r*s+b*s*s))
        if l:row.append(d2*g*D-v*2500*D*D)
        assert tuple(row)==expected[index] and min(row)>0
        print((j,l),*[str(x) for x in row])
    print('PASS: six singleton blocks. 27 feasible, 28 impossible in two queries.')

if __name__=="__main__":main()
