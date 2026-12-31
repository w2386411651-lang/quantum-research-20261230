"""Check a strict failure of monotonicity for exact block identification.

Standalone, Python 3.10+ standard library. Run python -B verify_angle_counterexample.py
without -O. Verification uses only integers and rational numbers. No solver,
network, input files or other project modules are required.
"""
from collections import Counter
from fractions import Fraction
from itertools import accumulate
from math import lcm


YES = {
    (6, 6, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1): [
        1000000, 15370, 3351, 444186, 59743, 156291, -69338, 126866, 28177, 53930, 12103,
        12101, -128055, -158278, 297179, 68087, 97929, 22787, 22786, -146291, -192361],
    (7, 6, 6, 6, 5, 4, 1, 1, 1, 1): [
        100000, 3050, 2983, 2161, 561, 1380, 88646, 65777, 33988, 9962, 27552, 58322, 83394,
        26049, 71419, -3048, -6146, -3296, -6868, -3863, -147, -7252, -4141, -170, 114, 25137,
        24658, 18038, 4710, 11623, 10683, 2026, 10498, 7720, 2024, 5000, -15024, -13708,
        -12872, -12331, -15368, -13748, -12908, -12365, -15561, -15258, -13070, -12518, -15685,
        -15379, -14034, -12612, -15761, -15454, -14102, -13232, 59013, 58096, 43164, 11370,
        28116, 19506, 3804, 19225, 14389, 3804, 9410, -17179, -15706, -14734, -14113, -17710,
        -15881, -14899, -14271, -18539, -18180, -15590, -14964, -19060, -18690, -17084, -15469,
        -19388, -19012, -17404, -16418],
    (8, 6, 6, 6, 4, 1, 1, 1, 1, 1, 1, 1, 1): [
        100000, 1531, 3044, 564, 1098, 44495, 63112, 10006, 18614, 62314, 25836, 78392, -3269,
        -6826, -3404, -9253, -5495, -1812, 12530, 24596, 4724, 9227, 5321, 2062, 10393, 2033,
        3985, -15034, -13020, -11180, -15392, -13034, -11183, -15739, -15390, -11392, -15975,
        -15613, -13472, 29586, 57799, 11319, 20736, 9861, 3767, 19507, 3771, 6578, -17109,
        -14603, -12032, -17871, -14728, -12383, -19147, -18499, -14316, -20503, -20135,
        -18524],
}

NO = {
    (7, 6, 6, 6, 5, 3, 3, 2): [
        2876343, 2158165, -1140428, -105417, -133043, 4904, 987830, 313404, 554006, 2078157,
        825925, 4173759, -313097, -387637, 19189, 313404, 3583463, 1663283, 6239032, 2479537,
        3619380, -109389, -1174760, 554006, 1663283, 2723501, 5259425, 1650536, 16993420,
        -9515911, 2078157, 6239032, 5259425, 24908618, 4115245, 13241281, 825925, 2479537,
        1650536, 4115245, 7428534, 1817143, 4528932, 3865321, 13929939, 5411319, 14508210,
        11597252, 41794434, 16235740, 10100233, 34752616, 13348872, 127041928, 47377256,
        20390612, 1553927, 829313, 443027, 1824386, 972455, 519645, 18642775, 9952292, 5314246,
        13961442, 7376733, 3898820, 22960880, 12074417, 6354181, 171184761, 90058893, 47383862,
        24683683, 12962078, 6808612, 1634043, 553258, -69859, -427817, -201060, 906472, 866662,
        484146, 1650340, 624865, 6020890, -211428, -1290101, -605736, 866662, 4457944, 1451855,
        4948931, 1873801, 4749136, -1348882, 150575, 484146, 1451855, 3265199, 3910544,
        1801111, 10543719, 3598862, 1650340, 4948931, 3910544, 20427636, 7714107, 1357441,
        624865, 1873801, 1801111, 7714107, 2974582, 1095124, 2496005, 1937511, 6874014,
        2658807, 8280392, 5812858, 20623200, 7976878, 5613685, 16740313, 6611102, 62410128,
        24110604, 9341510, 254408, 188652, 140130, 2097377, 1556934, 1156464, 3053587, 2265515,
        1681543, 3205712, 2348486, 1721140, 6720569, 4900235, 3575415, 50845508, 37082257,
        27047005, 8730737, 6366928, 4644104, 688090, -99522, 365957, 1251736, 463933, 594285,
        767140, 850103, 2902076, 1088798, 1854601, 1098899, 3758892, 1393218, 767140, 3312086,
        2550753, 8707822, 3267018, 934180, 3268334, 1013760, 850103, 2550753, 2116026, 7178878,
        2814871, 12077056, 2493192, 2902076, 8707822, 7178878, 23957020, 10207299, 3114241,
        1088798, 3267018, 2814871, 10207299, 2483274, 909500, 2251523, 1976425, 6750682,
        2524637, 7229034, 5929395, 20252497, 7574087, 4951175, 16937845, 6260075, 58191118,
        21015716, 8684194, 356279, 315215, 279070, 152533, 134529, 119208, 4272357, 3782420,
        3349226, 1428638, 2835149, 5628955, 13939973, -5320280, 2030877, 24531430, 39554378,
        63783708, 4421344, 6200920, 8698726],
    (7, 6, 6, 6, 5, 2, 2, 2, 2): [
        2738637, 3860987, -398315, -496656, 19886, 4950516, 2111255, 7918999, 3146235, 3450298,
        -109937, -1117020, 2111255, 2594436, 5005633, 1571996, 16177900, -9051625, 7918999,
        5005633, 23715071, 3921153, 12600019, 3146235, 1571996, 3921153, 7070161, 24169511,
        14722517, 53057478, 20610474, 9617042, 33087685, 12709624, 120958691, 45109117,
        19413018, 12334125, 6582556, 3515060, 23673217, 12636439, 6747197, 13290863, 7022607,
        3712027, 21868466, 11498904, 6051813, 162982779, 85744715, 45115466, 23504529,
        12342857, 6483769, 8340547, -268039, -1635896, -766598, 6757736, 1843217, 6283103,
        2379637, 4519753, -1281183, 142432, 1843217, 3108134, 3724451, 1714428, 10040985,
        3421558, 6283103, 3724451, 19450559, 7342711, 1296759, 2379637, 1714428, 7342711,
        2833889, 13680255, 7379359, 26181126, 10126850, 5344660, 15939202, 6294314, 59423036,
        22955382, 8894964, 5454667, 4047698, 3004763, 3874850, 2874822, 2134005, 3053057,
        2236526, 1639143, 6396547, 4663732, 3403230, 48413542, 35308745, 25754111, 8310487,
        6061076, 4421688, 2232470, 1394806, 4771362, 1768209, 5180944, 3238022, 11054465,
        4147847, 890121, 3111056, 965637, 3238022, 2014168, 6835507, 2680065, 11498707,
        2376237, 11054465, 6835507, 22810582, 9718948, 2963687, 4147847, 2680065, 9718948,
        2364960, 12036779, 7526832, 25710010, 9615420, 4713725, 16125019, 5960046, 55402865,
        20009112, 8269260, 2321521, 2053803, 1817837, 5426188, 4802032, 4250551, 1361123,
        2699557, 5357116, 13278008, -5067602, 1934492, 23357516, 37659886, 60727473, 4208634,
        5904300, 8285461],
}


NO3_HALVES = [106,647,3193,16081,10064,-2767,914,23756,15654,11103,
              874,2692,8480,6724,-3495,1859,10729,9283,8664]


def partitions(n, largest=None):
    if largest is None:
        largest = n
    if not n:
        yield ()
        return
    for a in range(1, min(n, largest)+1):
        for rest in partitions(n-a, a):
            yield (a,) + rest


def variables(g, T):
    """In each step c[row, col] means <old mean row, increment col>."""
    I = range(len(g))
    yield from (("x",i) for i in I)
    yield from (("y",i) for i in I)
    yield from (("b",i) for i,(n,m) in enumerate(g) if n > 1)
    yield from (("z",i,j) for i in I for j in range(i))
    for t in range(2,T):
        yield from (("d",t,i) for i in I)
        yield from (("q",t,i) for i,(n,m) in enumerate(g) if m > 1)
        yield from (("r",t,i) for i,(n,m) in enumerate(g) if n > 1)
        yield from (("c",t,i,j) for i in I for j in I if i != j)


def box(key):
    if key[0] in ("x","y","d"):
        return 0,4
    if key[0] in ("c","z"):
        return -2,2
    return 0,1


def divide(a,b):
    q,r = divmod(a,b)
    assert r == 0
    return q


def psd(A):
    """Scaled Schur complements. Bareiss division controls integer growth."""
    assert A == [list(row) for row in zip(*A)]
    prev = 1
    while A:
        pivot = A[0][0]
        if pivot < 0:
            return False
        if pivot == 0:
            if any(A[0]):
                return False
            A = [row[1:] for row in A[1:]]
            continue
        A = [[divide(pivot*a-row[0]*b,prev) for a,b in zip(row[1:],A[0][1:])]
             for row in A[1:]]
        prev = pivot
    return True


def joint(B,X,d):
    I = range(len(d))
    return [B[i]+X[i] for i in I] + [
        [X[j][i] for j in I]+[d[i] if i==j else 0 for j in I] for i in I]


def layer(a,b,s):
    off = divide(a+b-s,2)
    return [[a,off],[off,b]]


def lifted_step(g,H,B,X,d,q,q1,B1):
    """Independent positive check before combining answers of the same size."""
    groups = [i for i,(_,m) in enumerate(g) for _ in range(m)]
    K = range(len(groups))
    def lift(M,w):
        def entry(i,j):
            a,b = groups[i],groups[j]
            return M[a][b]+(w[a]*(g[a][1]*(i==j)-1) if a==b else 0)
        return [[entry(i,j) for j in K] for i in K]

    cross = [divide(new-old-delta,2) for old,new,delta in zip(q,q1,d)]
    b = lift(B,q)
    b1 = lift(B1,q1)
    x = lift(X,cross)
    delta = [d[i]*g[i][1] for i in groups]
    assert psd(joint(b,x,delta))
    for k in K:
        for j in K:
            assert b1[k][j] == b[k][j]+x[k][j]+x[j][k]+(delta[k] if k==j else 0)
        n = g[groups[k]][0]
        assert psd(layer(H-b[k][k],H-b1[k][k],(n-1)*delta[k]))
        if n==1:
            assert b[k][k] == b1[k][k] == H
    return b,b1


def scale(g):
    # Clear halves in X and L and the denominators of the terminal layers.
    return 4*lcm(*(m*(n-1) if n>1 else m for n,m in g))


def pencil(g,T,v,H,lift=False):
    """Each matrix equals H times its unscaled counterpart. v includes H."""
    I = range(len(g))
    L = [n*m for n,m in g]
    x = [v["x",i] for i in I]
    yield [[4*H-sum(a*a*z for a,z in zip(L,x))]]
    B = [[H for _ in I] for _ in I]
    q,r = [0]*len(g),[0]*len(g)
    old = None
    for t in range(1,T+1):
        if t == 1:
            d = q1 = r1 = x
            X = [[-divide(L[j]*x[j],2) for j in I] for i in I]
        elif t < T:
            d = [v["d",t,i] for i in I]
            q1 = [v.get(("q",t,i),0) for i in I]
            r1 = [v.get(("r",t,i),0) for i in I]
            diag = [H-(m-1)*q1[i]-(L[i]-m)*r1[i] for i,(n,m) in enumerate(g)]
            X = [[v["c",t,i,j] if i!=j else divide(diag[i]-B[i][i]-d[i],2)
                  for j in I] for i in I]
        else:
            d = [v["y",i] for i in I]
            q1 = [v["b",i] if n>1 else divide(H,m) for i,(n,m) in enumerate(g)]
            r1 = [divide(H-m*q1[i],L[i]-m) if n>1 else 0
                  for i,(n,m) in enumerate(g)]
            X = [[divide((q1[i]-d[i] if i==j else 0)-B[i][j],2)
                  +v.get(("z",i,j),0)-v.get(("z",j,i),0) for j in I] for i in I]
        B1 = [[B[i][j]+X[i][j]+X[j][i]+(d[i] if i==j else 0)
               for j in I] for i in I]
        for i,(n,m) in enumerate(g):
            assert B1[i][i]+(m-1)*q1[i]+(L[i]-m)*r1[i] == H
        if t > 1:
            yield joint(B,X,d)
            for i,(n,m) in enumerate(g):
                if m>1:
                    yield layer(q[i],q1[i],d[i])
                if n>1:
                    yield layer(r[i],r1[i],d[i])
        if lift:
            current,nxt = lifted_step(g,H,B,X,d,q,q1,B1)
            if old is not None:
                assert old == current
            else:
                assert all(z==H for row in current for z in row)
            old = nxt
        B,q,r = B1,q1,r1
    assert all(B[i][j] == (q[i] if i==j else 0) for i in I for j in I)
    if lift:
        assert all(z==0 for i,row in enumerate(old) for j,z in enumerate(row) if i!=j)


def certify_yes(p,cert,T=4):
    assert p == tuple(sorted(p,reverse=True)) and min(p)>=1
    g = sorted(Counter(p).items())
    keys = list(variables(g,T))
    den,*nums = cert
    assert den>0 and len(nums)==len(keys)
    for key,z in zip(keys,nums):
        lo,hi = box(key)
        assert lo*den<=z<=hi*den, (key,z)
    D = scale(g)
    v = {key:z*D for key,z in zip(keys,nums)}
    for i,A in enumerate(pencil(g,T,v,D*den,lift=True)):
        assert psd(A), (p,T,i)
    return len(keys)


def certify_no(p,cert,T=4):
    assert p == tuple(sorted(p,reverse=True)) and min(p)>=1
    g = sorted(Counter(p).items())
    keys = list(variables(g,T))
    H = scale(g)
    zero = dict.fromkeys(keys,0)
    entries = iter(cert)
    weights = []
    for M in pencil(g,T,zero,H):
        W = [[0]*len(M) for _ in M]
        for i in range(len(M)):
            for j in range(i,len(M)):
                W[i][j] = W[j][i] = next(entries)
        assert psd(W)
        weights.append(W)
    assert next(entries,None) is None

    def value(v):
        mats = list(pencil(g,T,v,H))
        assert len(mats)==len(weights)
        return sum(w*a for W,A in zip(weights,mats) for u,r in zip(W,A)
                   for w,a in zip(u,r))
    c = value(zero)
    upper = c
    for key in keys:
        e = zero.copy()
        e[key] = H
        slope = value(e)-c
        lo,hi = box(key)
        upper += max(lo*slope,hi*slope)
    assert upper<0, (p,upper)
    return Fraction(upper,H)


def dominates(x,y):
    assert sum(x)==sum(y)
    return len(x)<=len(y) and all(a>=b for a,b in zip(accumulate(x),accumulate(y)))


def merge_into(target,source):
    """Can whole source blocks be assigned to the target blocks?"""
    if len(target)>len(source) or sum(target)!=sum(source):
        return False
    if not source or target==source:
        return True
    a = source[0]
    for i,b in enumerate(target):
        if b<a or (i and target[i-1]==b):
            continue
        rest = target[:i]+target[i+1:]+((b-a,) if b>a else ())
        if merge_into(tuple(sorted(rest,reverse=True)),source[1:]):
            return True
    return False


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    for p,z in YES.items():
        print("YES",p,"variables",certify_yes(p,z))
    upper = {}
    for p,z in NO.items():
        upper[p] = certify_no(p,z)
        print("NO ",p,"separating upper bound",upper[p])
    assert upper == {(7,6,6,6,5,3,3,2):Fraction(-12223,30),
                     (7,6,6,6,5,2,2,2,2):Fraction(-7901,30)}
    # Keep three blocks of six on one side, and any 18 of the other 20
    # addresses on the opposite side. This reduces to two equal halves.
    assert certify_no((18,18),NO3_HALVES,3)==Fraction(-6625,34)
    # Five queries locate one address using sin(pi/22)<pi/22<1/7.
    assert 38<7**2
    easy0 = (6,)*5+(1,)*8
    easy1 = (7,6,6,6,5,4)+(1,)*4
    easy2 = (8,6,6,6,4)+(1,)*8
    assert set(YES)=={easy0,easy1,easy2}
    cases = Counter()
    for tail in partitions(8):
        a,b,c = [tuple(sorted((6+k,6,6,6,6-k)+tail,reverse=True)) for k in range(3)]
        assert all(sum(v)==38 and len(v)==5+len(tail) and 2*v[0]<38 for v in [a,b,c])
        assert all(v.count(6)>=3 for v in [a,b,c])
        assert dominates(c,b) and dominates(b,a) and len({a,b,c})==3
        assert merge_into(a,easy0) and merge_into(c,easy2)
        possible = merge_into(b,easy1)
        excluded = any(merge_into(w,b) for w in NO)
        assert possible != excluded
        assert excluded == (tail[0]<=3)
        cases["4-5-4" if excluded else "4-4-4"] += 1
    assert cases == {"4-5-4":10,"4-4-4":12}
    print("All partitions of 8:",dict(cases))
    print("PASS")


if __name__ == "__main__":
    main()
