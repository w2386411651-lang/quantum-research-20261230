"""Global lower bounds for redistributing the total width of J queries.

Python 3.11+, python-flint 0.9.0. Exact rational polynomial checks.
Arb is used only for angular inequalities. No optimization package needed.
"""
import sys
from pathlib import Path
from math import comb
try:
    from flint import arb, ctx, fmpq as Q, fmpq_poly as Poly
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb, ctx, fmpq as Q, fmpq_poly as Poly

R=Poly([0,1])

def positive(poly, a, b):
    """Sufficient test for strict positivity on a closed interval."""
    q=poly(Poly([a,b-a]))
    d=q.degree()
    return d>=0 and all(sum(q[k]*comb(i,k)/comb(d,k) for k in range(i+1))>0
                        for i in range(d+1))

def prove(test,a,b,depth=0):
    if test(a,b):
        return 1
    assert depth<24,(float(a),float(b))
    m=(a+b)/2
    return prove(test,a,m,depth+1)+prove(test,m,b,depth+1)

def step(K,s,v,B,S,u,lo,hi):
    t=Q(1,K)
    Z=R+B
    g=K/s
    G=K/S
    A=1+t*Z*g
    a=Z+v-u
    P=1-2*t*R
    H=4*u*v
    Y=Z*(v*A*A-u*P*P)-u*v*(A-P)**2
    assert lo+B>u and 4*u*v<(lo+B)*(lo+B+v-u)
    # Clear the common positive denominator in the merge tests.
    tests=[(Z-u)*(1-t*v*g)-2*t*R*a,Y,
           Y*(Z*a-u*v*R*R)-H*(R-1)*(a*Z*P*A-Y)]
    count=sum(prove(lambda l,r:positive(F,l,r),lo,hi) for F in tests)
    # After merging, the necessary polynomial is at most quadratic in
    # the product p. Use exact interpolation at 0 and +/-1.
    def difference(p):
        d=Z*a
        D=d*d-H*d*(R-R*R+2*p)+H*H*p*(1-R+p)
        L=d*(R-R*R+2*p)-2*H*p*(1-R+p)
        N=d*R-H*p*(2-R)
        T=d*R*R-2*H*p*(R-2*p)
        return ((G*A-g)*D + (4*t*u*(Z+v)*G-4*(u-v-t*g*v*(Z-u)))*L
                -4*a*(N-t*T))
    F=difference(Q(0))
    plus,minus=difference(Q(1)),difference(Q(-1))
    C=(plus+minus)/2-F
    D=(plus-minus)/2
    W=4*F*C-D*D
    for l,r,low in ((lo,min(Q(1),hi),Poly([0])),
                    (max(Q(1),lo),hi,R-1)):
        if l>=r:
            continue
        high=R*R/4
        left=F+low*(D+C*low)
        right=F+high*(D+C*high)
        deriv0=D+2*low*C
        deriv1=D+2*high*C
        def test(a,b):
            return (positive(left,a,b) and positive(right,a,b) and
                    (positive(-C,a,b) or positive(deriv0,a,b) or
                     positive(-deriv1,a,b) or positive(W,a,b)))
        count+=prove(test,l,r)
    return count

def first(K,s,v,B,lo,hi):
    t=Q(1,K)
    assert s*(1-2*t*hi)>v
    def question(x):
        return B+R+s*(1-2*t*R)**2+4*t*v*x*(1-x)
    return sum(prove(lambda a,b:positive(question(x),a,b),l,r)
               for l,r,x in ((lo,Q(1),R),(Q(1),hi,R-1)))

def certify(K,lo,hi,a,b,rows):
    lo,hi,a,b=[Q(x,1000) for x in (lo,hi,a,b)]
    seq=[tuple(Q(x,10**11) for x in row) for row in rows]
    s,v,B=seq[0]
    assert s == 0  # Use the exact readout boundary s_0=K*v_0.
    seq[0]=(K*v,v,B)
    count=0
    J=len(seq)
    for i,(s,v,B) in enumerate(seq):
        assert s>0 and v>0
        if i==J-1:
            count+=first(K,s,v,B,lo,hi)
        else:
            x,y=(a,b) if i==1 else (lo,hi)
            count+=step(K,s,v,B,*seq[i+1][:2],x,y)
    value=-seq[0][1]-sum(z for s,v,z in seq)
    print("  penultimate interval",a,b,"strict bound",value,"Bernstein intervals",count)
    return value

# (K, global left, global right, penultimate left, penultimate right, rows).
# Width endpoints are in units of 1/1000. The rows (s_i, v_i, B_i)
# are in units of 10^-11 and ordered from the terminal query backwards.
# A zero in the first s position means s_0 is set to K v_0.
CERTIFICATES = [
    (99, 840, 1370, 840, 1050, [
        (               0,      53874120362,      13643735601),
        (   1893256078815,      23938305520,      25323198164),
        (   1258248202711,      19551728363,      58770220417),
        (   1075636401383,      17896590337,     137245567093),
        (   1110969900429,      18209224293,     340430288637),
        (   1408962961434,      21044335124,    1157831357879),
        (   2552343750000,      25781250000,   -2550260396667),
    ]),
    (99, 840, 1370, 1050, 1065, [
        (               0,      53827224741,      13633077065),
        (   1892591146930,      23937379474,      24626103930),
        (   1255044172178,      19381646947,      58908080091),
        (   1074199346455,      17836868952,     137433518762),
        (   1110291219451,      18216702930,     340676955121),
        (   1408733355114,      21117912460,    1158020114854),
        (   2552343750000,      25781250000,   -2550260396667),
    ]),
    (99, 840, 1370, 1065, 1070, [
        (               0,      53819030741,      13631190393),
        (   1892475814753,      23935353977,      24500414978),
        (   1254475467199,      19335413191,      58937418497),
        (   1073954702044,      17810120279,     137478107906),
        (   1110193495913,      18225770722,     340711803047),
        (   1408699613679,      21135944339,    1158047745910),
        (   2552343750000,      25781250000,   -2550260396666),
    ]),
    (99, 840, 1370, 1070, 1075, [
        (               0,      53803285088,      13626500386),
        (   1892240450924,      23933525591,      24290808362),
        (   1253509032672,      19288214399,      58974657738),
        (   1073510897328,      17791063228,     137528406728),
        (   1109971584528,      18225609849,     340787360138),
        (   1408618246858,      21155171286,    1158114782562),
        (   2552343750000,      25781250000,   -2550260396667),
    ]),
    (99, 840, 1370, 1075, 1080, [
        (               0,      53788844471,      13619720000),
        (   1891996603554,      23930675776,      24051393633),
        (   1252418487857,      19236954793,      59021486518),
        (   1073018725665,      17790501282,     137594355375),
        (   1109742248576,      18234413986,     340861620060),
        (   1408529993273,      21166741806,    1158187656801),
        (   2552343750000,      25781250000,   -2550260396667),
    ]),
    (99, 840, 1370, 1080, 1100, [
        (               0,      53769075807,      13605948522),
        (   1891613033756,      23923352229,      23793320611),
        (   1251223231495,      19088464070,      59066896923),
        (   1072463279344,      17692218670,     137661253691),
        (   1109466300910,      18203252798,     340942869987),
        (   1408412953108,      21148358796,    1158284857715),
        (   2552343750000,      25781250000,   -2550260396667),
    ]),
    (99, 840, 1370, 1100, 1370, [
        (               0,      53570130857,      13297865922),
        (   1885864625373,      23738944444,      22251740773),
        (   1243549596779,      15596688505,      58812792007),
        (   1067544368925,      14688057484,     137501646102),
        (   1105816472167,      15405772972,     340990051215),
        (   1405576651106,      18508306455,    1160676288557),
        (   2552343750000,      25781250000,   -2550260396667),
    ]),
    (894, 860, 1340, 860, 1340, [
        (               0,      52645022751,       6406850705),
        (  15846227488366,      20407467799,       4771199213),
        (   9517534514928,      13050606403,       6467271145),
        (   6876616366339,       9783894431,       9599381327),
        (   5456072085850,       8004253236,      14781761393),
        (   4594371705302,       6603018047,      21691971925),
        (   4034716121408,       5492296171,      30677159684),
        (   3659772261585,       4614764616,      42250114857),
        (   3409383518717,       3911362733,      57063763499),
        (   3250503981079,       3384014274,      76186554560),
        (   3165153523255,       2950396993,     101037833571),
        (   3144429090087,       2630102548,     133849137649),
        (   3186346889075,       2381579496,     178055720314),
        (   3295253722810,       2191499133,     239331969535),
        (   3483097082071,       2076592608,     327306062067),
        (   3772706374417,       2027048245,     459699158976),
        (   4205514543075,       2071779349,     671959356315),
        (   4859022734103,       2202653289,    1043855818644),
        (   5890940068474,       2472842280,    1788155279179),
        (   7672057417734,       2981264333,    3649184250533),
        (  11317703845358,       3977563699,   11094956577276),
        (  22411388803189,       7550823295,  -22411225412537),
    ]),
    (1336, 860, 1340, 860, 1340, [
        (               0,      52575067108,       6102742346),
        (  23601698635361,      20260142164,       3960880847),
        (  14117181308874,      12880561052,       4658363385),
        (  10132729004291,       9559066387,       6581490167),
        (   7971880842526,       7863478100,       9888628657),
        (   6640260988343,       6429778538,      14137634489),
        (   5752631557085,       5287473289,      19531186041),
        (   5132565915959,       4380252534,      26239213385),
        (   4687947360095,       3646071961,      34520150246),
        (   4366566629131,       3050132412,      44656922411),
        (   4136990881505,       2579102363,      57095965008),
        (   3979926179551,       2186581664,      72366242737),
        (   3883458836614,       1890101199,      91255311165),
        (   3840868750639,       1644259881,     114840145456),
        (   3849350738865,       1451385961,     144632163550),
        (   3909518396968,       1300655369,     182838893643),
        (   4025521625603,       1188922128,     232810518822),
        (   4205822500803,       1101529519,     299690857434),
        (   4464695899839,       1027014688,     391933296450),
        (   4825392106076,        979918960,     523992038716),
        (   5325993676639,        982293789,     722349571955),
        (   6031348387690,        990543050,    1040011807754),
        (   7059526195414,       1099289246,    1596149577926),
        (   8647928290521,       1243152960,    2708817920616),
        (  11352140697240,       1562494455,    5490668075592),
        (  16840484054088,       2135213878,   16619306518015),
        (  33458956438466,       4697023276,  -33458854254570),
    ]),
]

EXPECTED = {
    # J, numerator of the strict bound in units of 10^-11,
    # (n, m, old Jensen ceiling, new ceiling)
    99:   (7,  763134595665, [(3434,3751,26145,26207),(3499,3822,26640,26703)]),
    894:  (22,2401293197419, [(6332,6917,151972,152050)]),
    1336: (27,2947243070649, [(26843,29321,790810,791129),(38033,41544,1120473,1120925)]),
}


def verify(K):
    J,numerator,examples=EXPECTED[K]
    W=Q(numerator,10**11)
    parts=[row for row in CERTIFICATES if row[0]==K]
    lo,hi=parts[0][1:3]
    assert parts[0][3]==lo and parts[-1][4]==hi
    assert all(left[4]==right[3] for left,right in zip(parts,parts[1:]))
    assert 0<Q(lo,1000)<1<Q(hi,1000)<Q(3,2)
    assert Q(lo,1000)<W/J<Q(hi,1000) and W<Q(K,2)
    print("K",K,"J",J)
    with ctx.workprec(192):
        omega=(arb(1)/K).sqrt().asin()
        beta=lambda r:2*(arb(r)/K).sqrt().asin()
        for z in (Q(lo,1000),Q(hi,1000)):
            assert omega+beta(z)+(J-1)*beta((W-z)/(J-1))<arb.pi()/2
        jensen=J*K*((arb.pi()/2-omega)/(2*J)).sin()**2
        assert jensen<arb(W)
        for n,m,old,new in examples:
            assert old-1<n*jensen<old
            assert new-1<=n*W<new
            print("  n",n,"Jensen",old,"new",new,"maximum saving",J*m-new)
    vals=[]
    for row in parts:
        assert row[1:3]==(lo,hi) and row[3]<row[4] and len(row[-1])==J
        vals.append(certify(*row))
    assert min(vals)==W


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    for K in EXPECTED:
        verify(K)
    print("PASS: simultaneous all-width lower bounds, including 26207 and 26703.")
