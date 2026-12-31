"""整数轮数判定。参见 rounds.pdf 第 3、5、6、7、10 章。"""
import argparse
from fractions import Fraction as Q
from parallel_curve import Curve, turn
from single_rational import Curve as Single
from two_exact import meets as two_meets

def sum3(x, a, b, c):
    """x <= sqrt(a)+sqrt(b)+sqrt(c) via nonnegative sides only."""
    if x <= 0 or x*x <= a:
        return True
    w = x*x + a - b - c
    if w <= 0:
        return True
    # w <= sqrt(4*x*x*a) + sqrt(4*b*c)
    left, right = 4*x*x*a, 4*b*c
    h = w*w-left-right
    return h <= 0 or h*h <= 4*left*right

def balanced(c, t, goal):
    """Try the nearest admissible prefix followed by l concentrated rounds."""
    K, k = c.K, c.K-1
    p = turn(K*c.n, c.m, t-c.l)[0]
    tail = 1-p*p
    # C0^2/k = H* W^2, B0^2 = (1-H*) W^2. Use signed s.
    H = max(c.H,c.low)
    return sum3(c.A*p, (1-goal)*K/k, tail*c.W2*c.H*H,
                tail*c.W2*(1-c.H)*(1-H))

def cannot_be_exact(c,t):
    """Chapter 10 (2), divided by sqrt(K*d/k). Requires 2 <= t < G."""
    K,k=c.K,c.K-1
    d=Q(c.n-c.m,c.n)
    p=1-Q(2*c.m,K*c.n)
    x=turn(K*c.n,c.m,t-2)[0]**2
    r2=(1-p*p)*(1-c.low)
    return k*d*x>1-x and not sum3(p,r2*c.m/(K*(c.n-c.m)),x/(K*d),(1-x)*k/K)

def rounds(K,n,m,goal=1):
    """Return lower and upper bounds on unrestricted depth, restricted depth and reason."""
    goal = Q(goal)
    one = Single(K,n,m).first(goal)
    if K == 2 or m == n or m == 1:
        return one,one,one,'两模型等价'
    c = Curve(K,n,m)
    t = c.first(goal)
    assert t <= one <= t+1
    if one == t:
        return t,t,one,'上界与单块构造相合'
    u = c.at(t)
    if u.kind == 'exact':
        return t,t,one,'达到成功率上界'
    if t == 2:
        answer = 2 if two_meets(K,n,m,goal) else 3
        return answer,answer,one,'两轮精确判定'
    if u.kind == 'strict':
        # u.U - sqrt(u.D) equals the permitted difference precisely
        # when u.U = sqrt(u.D) + sqrt(d).
        d = (1-goal)*K/(K-1)
        z = u.U*u.U-u.D-d
        if z >= 0 and z*z == 4*d*u.D:
            return one,one,one,'严格上界排除临界目标'
    if balanced(c,t,goal):
        return t,t,one,'最接近目标比例的全局前缀可达'
    if (K,n,m,t)==(10,18,5,4) and 1-goal < Q(23921881,451887258369600):
        return one,one,one,'第六章十块精确损失证书'
    if goal==1 and cannot_be_exact(c,t):
        return one,one,one,'第十章末两轮排除零错误'
    return t,one,one,'现有判据无法区分这两个相邻轮数'

def selftest():
    if not __debug__:
        raise SystemExit('请启用断言')
    tests=[
        (6,15,4,1,4,4),(10,18,5,1,5,5),(10,36,10,1,4,4),(10,54,15,1,4,4),
        (7,21,7,1,3,3),(7,189,7,1,9,9),(6,18,6,'9/10',2,2),
        (6,4,2,'99/100',2,2),(4,3272,4,'9/10',26,26),
        (2,3,2,1,1,1),(4,1,1,1,1,1),(7,3,2,1,2,2),
        (8,17,3,'1/8',0,0),(11,8,3,0,0,0)]
    for q in range(1,25):
        t = 2 if q%3==0 or q>=19 else 3
        tests.append((15,19*q,5*q,'529/1215',t,t))
    for K,n,m,g,lo,hi in tests:
        answer=rounds(K,n,m,g)
        assert answer[:2] == (lo,hi),(K,n,m,g,answer)
    print('PASS',len(tests))

if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('K',nargs='?',type=int,help='块数')
    ap.add_argument('n',nargs='?',type=int,help='每块地址数')
    ap.add_argument('m',nargs='?',type=int,help='每轮槽数')
    ap.add_argument('goal',nargs='?',type=Q,default=Q(1),help='目标成功率，默认 1，可填 9/10')
    ap.add_argument('--selftest',action='store_true')
    args=ap.parse_args()
    if args.selftest:
        selftest()
    elif None in (args.K,args.n,args.m):
        ap.error('请提供块数、每块地址数、每轮槽数')
    else:
        try:
            x,y,z,why=rounds(args.K,args.n,args.m,args.goal)
        except ValueError as exc:
            ap.error(str(exc))
        print('一般并行最少轮数', x if x==y else f'{x} 或 {y}')
        print('限制单块最少轮数',z)
        print('判定依据',why)
