"""An extra real one-qubit rotation; exact checks over Q(sqrt(2)).

Both selected ancillas are in the SAME basis state, hence their amplitude
is either c^2 or s^2. The two omitted kinds of coordinates contribute to
the third outcome, and no conditioning or rescaling is used.
"""
from fractions import Fraction as F

def plus(*vs):
    return tuple(sum(a) for a in zip(*vs))

def times(a,x):
    return tuple(a*v for v in x)

def mul(x,y):
    a,b=x
    c,d=y
    return a*c+2*b*d,a*d+b*c

def nonnegative(x):
    a,b=x
    return a>=0 if not b else (a>=0 or a*a<=2*b*b) if b>0 else (
        a>=0 and a*a>=2*b*b)

one=(F(1),F(0))
zero=(F(0),F(0))
h=(F(0),F(1))
c2=times(F(1,4),h)
s2=plus(one,times(-1,c2))

def probabilities(a,b):
    paths=[a,-1]+[-b]*4+[1]*4+[1]*6
    projected=[]
    for j,sign in enumerate(paths):
        for z in range(4):
            if j<2 and z in (0,3) or 2<=j<10 and z==0:
                projected.append(times(F(sign,4),s2 if z==3 else c2))
    assert len(projected)==12
    projected.extend([zero]*4)
    v=times(F(1,4),plus(*projected))
    assert v==times(F(1,16),plus(times(a-1,one),times(1-b,h)))
    p=mul(v,v)
    p1=times(F(1,2),p)
    p2=mul(p1,c2)
    p3=plus(one,times(-1,p1),times(-1,p2))
    assert all(map(nonnegative,(p1,p2,p3)))
    return p1,p2,p3

def entries(v):
    o,x,y,z=v
    assert o==zero
    return x,y,times(F(1,2),plus(z,times(-1,x),times(-1,y)))

def test():
    assert __debug__ and mul(h,h)==times(2,one)
    assert mul(c2,c2)==times(F(1,8),one)
    assert all(map(nonnegative,(s2,c2)))
    samples=[probabilities(a,b) for b in (1,-1) for a in (1,-1)]
    r1,r2=([times(m,p[i]) for p in samples] for i,m in enumerate((128,512)))
    assert r1==[zero,one,times(2,one),plus(times(3,one),times(-2,h))]
    assert r2==[zero,h,times(2,h),plus(times(3,h),times(-4,one))]
    assert entries(r1)==(one,times(2,one),times(-1,h))
    assert entries(r2)==(h,times(2,h),times(-2,one))
    for row in (r1,r2):
        x,y,z=entries(row)
        assert mul(x,y)==mul(z,z) and nonnegative(x) and nonnegative(y)
        print('scaled row',[(int(a),int(b)) for a,b in row])
    assert not nonnegative(times(-1,c2))
    print('PASS: four inputs, three complete probabilities, two PSD matrices')

if __name__=='__main__':
    test()
