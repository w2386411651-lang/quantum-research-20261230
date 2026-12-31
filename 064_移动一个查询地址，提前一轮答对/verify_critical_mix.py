"""Uniform weighted terminal certificate for capacity-critical-mix.md.

python -B verify_critical_mix.py, Python 3.9+, standard library.
All numerical tests are exact rational or outward-rounded integer intervals.
"""
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from verify_wide import I, U, AD, box, inverse, dot
from verify_terminal_pair import seg

# Use a private instance of the recurrence routines with a different f range.
spec = spec_from_file_location('_mix_prefix', Path(__file__).with_name('verify_parity_open.py'))
op = module_from_spec(spec)
spec.loader.exec_module(op)

F0 = Q('.09236')
EPS = Q('.00006')
FL, FH = F0-EPS, F0+EPS
F = seg(FL,FH)
TOP,CAP = op.TOP,op.CAP
op.FL,op.FH,op.F0,op.F,op.EPS = FL,FH,F0,F,EPS
data = op.data
CENTER = [box(Q(x)) for x in ('1.03238','.22718','.512213')]
RADIUS = 320*U//10**6
Y = [x+I(-RADIUS,RADIUS) for x in CENTER]
TAU = seg(0, '.00003')
DU = seg('-.060','-.057')
DF = seg('.459','.507')
PREV = seg('.06101142155','.06101142345')
ZMAX = Q(1,484)


def inside(x, y):
    assert y.lo < x.lo <= x.hi < y.hi, (x.lo, x.hi)


def shape():
    assert Q(1,11)<FL<FH<Q(1,10)
    assert all((FL*k)//1==(FH*k)//1 and FL*k!=(FL*k)//1 for k in range(1,65))
    assert FL<Q(6,65)<FH
    zl,t = Q('1.02'),1-CAP
    al = zl+t*TOP
    assert TOP/zl < Q('.28') and 4*CAP*TOP**2/(zl*al) < Q('.12')
    assert 4*CAP*TOP/(t*al) < Q('1.06')
    Z,u,v = Y
    assert v.lo>U//2 and u.hi<TOP*U and Z.lo>u.hi>0
    assert (Z-u).lo>Q('.8')*U and (1+FH)/Q('.8')**2<2
    d,w = (v-u)/Z,4*u*v/(Z*(Z+v-u))
    inside(d,seg(0,'.28'))
    inside(w,seg(0,'.36'))
    inside(w/d,seg(0,'1.30'))
    c = 1+FH
    assert 1-Q('.36')*(1+Q('.28'))>0
    assert Q('1.30')*c*Q('1.28')/Q('.91')<2
    assert 1-Q('1.30')*FH-Q('.36')*(2*c/3)**2/2>0
    assert 1-Q('1.18')*c/2-FH*Q('2.06')/Q('.91')>0
    assert (1+FL)/2-Q(1,22)>FH and (1+FH)/2+Q(1,22)<1


LO = [107605285041,52429740020,25884086864,12859972715,6408935871,
      3198475471,1596598144,795533944,392956021,187080673,74822215]
HI = [107605307057,52429793748,25884198893,12860199017,6409389632,
      3199383673,1598415098,799168548,400226425,201623793,103913103]


def barrier(side, central):
    width = 0 if central else RADIUS
    knots = [Q('.22718')+Q(side*width,U)]
    for i,x in enumerate(LO if side<0 else HI):
        pad = (100 if central else 300000000)*Q(3,4)**i
        knots.append((x+side*pad)/10**12)
    knots.append(knots[-1]*(0 if side<0 else CAP))
    for a,b in zip(knots,knots[1:]):
        assert 0<=b<=CAP*a,(a,b)
    base = [data(a,b,True) for a,b in zip(knots,knots[1:])]
    tube = [data(a,b) for a,b in zip(knots,knots[1:])]
    for i in range(11):
        g = base[i][0]-base[i+1][1]
        dg = tube[i][5]-tube[i+1][6]
        assert (side*g).lo > (0 if central else EPS*dg.absmax()), (i,side,g.midpoint(),dg.midpoint())
    return base[0][1] if central else knots


def previous():
    a,b = (barrier(side,False) for side in (-1,1))
    chain = [seg(x,y) for x,y in zip(a,b)]
    coeff = [data(x,y) for x,y in zip(chain,chain[1:])]
    e,d = seg(0,CAP),seg(-400,400)
    for i in range(10,-1,-1):
        B,P = coeff[i][2:4]
        J,_,M,_,g = coeff[i+1][2:]
        Rf = coeff[i][5]
        D = P+M-J*e
        assert D.lo>0
        e,d = B/D,(g-Rf+J*d)/D
    return coeff[0][2]*e-coeff[0][4], coeff[0][6]+coeff[0][2]*d


def jac(y, tau, s, f=F):
    """Reduced Hessian, tau and f columns of gradient, allocation gap."""
    z,u,v,t,h,x = [AD(a,[box(int(k==i)) for k in range(6)])
                    for i,a in enumerate([*y,tau,s,f])]
    prev = AD(box(0), [box(0), DU, box(0), box(0), box(0), DF])
    g,n,r,q = op.equations([z,u,v,t],h,prev,x)
    B = [-n,r,-q]
    return [v.d[:3] for v in B], [v.d[3] for v in B], [v.d[5] for v in B], g


def solve(H,b):
    """Symmetric 3x3 solve by cofactors. Also test Sylvester's criterion."""
    (a,d,e),(_,c,l),(_,__,m)=H
    D = [[c*m-l*l,e*l-m*d,d*l-e*c],
         [e*l-m*d,a*m-e*e,d*e-a*l],
         [d*l-e*c,d*e-a*l,a*c-d*d]]
    det = dot(H[0],D[0])
    assert min(a.lo,D[2][2].lo,det.lo)>0
    return [dot(row,b)/det for row in D]


def coeff(y,f):
    Z,u,v=y
    c=1+f
    A=Z+v-u
    d,w=(v-u)/Z,4*u*v/(Z*A)
    M=1+d+f*(1+d*f)/(1-w*f*(1-f))
    c1=-2*d+w*(c*(1-d)-2)-M*w*(w*(1-c)-2)
    c2=w*(2*d-w*M)
    p=c*c/4-seg(0,ZMAX)
    D=1-w*c*(1-c)+w*(w*(1-c)-2)*p+w*w*p*p
    assert min(D.lo,c2.lo,(p-f).lo)>0
    return (p-f)*c2/(A*D), c*c/4+f+c1/c2


def base_gradient():
    _,n,r,q = op.equations(CENTER+[box(0)],box(0),PREV,F0)
    return [-n,r,-q]


def central_threshold():
    # The mean Hessian along the segment solves H (center - root) = grad(center).
    h = Y
    for _ in range(2):
        J = jac(h,box(0),box(0),f=box(F0))[0]
        y = [x-d for x,d in zip(CENTER,solve(J,base_gradient()))]
        h = [I(min(x.lo,a.lo),max(x.hi,a.hi)) for x,a in zip(CENTER,y)]
        for a,b in zip(h,Y):
            inside(a,b)
    inside(coeff(y,box(F0))[1],seg('.0007','.0008'))


def terminal(parts=32):
    for i in range(parts):
        s = seg(Q(i,22*parts),Q(i+1,22*parts))
        H,b,k,g = jac(Y,TAU,s)
        M = inverse(H)
        slope = max(sum((int(i==j)-dot(row,col)).absmax()
                        for j,col in enumerate(zip(*H))) for i,row in enumerate(M))
        corr = max((dot(row,base_gradient())+dot(row,b)*TAU
                    +dot(row,k)*seg(-EPS,EPS)).absmax() for row in M)
        assert 100*slope < 6*U and 100*corr < 73*RADIUS
        inside(-b[0],seg('.07','.11'))
        inside(solve(H,b)[1],seg(4,5))
        inside(dot(b,solve(H,b)),seg(3,'3.8'))
        inside(g.d[5]-dot(b,solve(H,k)),seg('-1.1','-.5'))
    inside(coeff(Y,F)[0],seg('.0049','.0055'))
    central_threshold()
    a,b = Q('.0049'),Q('.0055')
    c,d = Q(3),Q('3.8')
    assert max(Q('.0008'),ZMAX-Q('.0007'))*b<Q('.000008')
    assert Q('.000008')+Q('1.1')*EPS<c*Q('.00003')
    assert Q('.000008')<Q('.5')*EPS
    assert a*Q('.0007')>Q('1.1')*Q('.000003')
    assert b*Q('.0008')<Q('.5')*Q('.000009')
    assert Q(1,4*65**2)<Q('.0007')
    assert Q(6,65)<F0 and F0+Q('.000009')<Q(17,184)<FH
    assert Q('.0044')<a/Q('1.1') and b/Q('.5')<=Q('.011')
    assert Q('.00128')<a/d and b/c<Q('.00184')
    assert Q('6.3e-6')<a*a/d and b*b/c<Q('10.1e-6')


def growth():
    for i in range(4):
        for j in range(i+1):
            v = seg(TOP*i/4,TOP*(i+1)/4)
            u = seg(CAP*TOP*j/4,CAP*TOP*(j+1)/4)
            B,P = data(v,u)[2:4]
            assert B.lo>Q('.06')*U and P.hi<Q('.17')*U
    assert Q('.06')/Q('.32')>Q('.18')
    assert 4*Q('.06')*Q('.22686')>Q('.05')
    assert 5*Q('.12')*CAP*TOP<Q('.08')


# Integer proposals for the J=36 example. Every coordinate is checked below.
PROPOSAL = [
    8880143234841526857776565634983333494904310374107372024780826973459239618854525198685776054,
    22202739196476940336850578367599308712885684114733484110980916360399655205862023445132256627,
    46632658168444001646223501212813968268293031918371192123180219180699422527963779242515291819,
    94391410242653088747273944965406436810861946110398953199129457188722320118207975968649242210,
    189371177427251087629583412042817826486557579517093268433681170954067945970118504840017323362,
    379087311079885422925277770349461671457458345970778441878626207340654411980285129737993393042,
    758448748337681640820041900676800005822586897422814366347615671992995283346516376702774326784,
    1517237929639914687922782614259661579462341250156260362922176401007832974177172960205945736565,
    3035052907762245601446137791459281870340806645668042405560452968976145334530959761286460365046,
    6071208162359245869537809665635360053988174576762280000329374973731371735222675273721104841516,
    12144595454367386902655561589735519582499099286980603204077910102338582086069934061284951656458,
    24293537032203873531608876331594120564155880742945078425489523650109830879734030508808225048476,
    48595761656374886281238748636324158524031083402628756810202744980609086400822340500424938196390,
    97208899489350603390253367773244181174046538121449340693208637900337054768525189374790049543307,
    194452560451570262589496730390386816594409331548962108474812061074614404197767394808988817780398,
    388974673591719647122288595052119538107109340000535454314023473954224424484959885189508097499187,
    778088549552953549956373194451973629784026518132711210242813941937100276431540186509901159661739,
    1556455843642371220640800327281832198327956996993061018881415332981831226768806098470355418517246,
    3113470437266764093017463458233036796910282710968621716871100207375133703246631822262897754821465,
    6228063221317383942772636994600786768506691127684600050338488133912189904427186856364913397802739,
    12458390132676913109142280212185271837625852722743273046836289803625780360719035433906582010680679,
    24921382863474567979210358352668022025920119120895306879418678329523553397532657859578679275014306,
    49852270319256413363811734422085489789079426409460090137337028645856237257094049626243111038969709,
    99724744722249362787456673178379000675290876398814513384001591981641583360037671661880457522545645,
    199494673126792242785126404517459126201518215586034641003534816159803512302797395558041747149035264,
    399098814424681389095603388222433201715168521477450593898322319211143643911417030397506328904591805,
    798493007601445622477682781563674666145532079249300629616312549758772097042418891837743096818972589,
    1597882900025412741469810542752169123483905963820038124846743561742964219601867933726636013152693046,
    3198786814971454351695988645063675356248995471359271010344885763106108489456095616538678653988512283,
    6408545468281615035285436838684790319821405743866655641984300136609527498009198092609285853452287501,
    12858915816448523188644340549129652742801542370915122654098065086946574483884732366985178006229435862,
    25882293872738645854897311018371949687274994095080470144748164674952290103140697612671244869510250651,
    52427237674176791059720039730631172769531854430105350893852077818850255321305623084422642026796022526,
    107602751176377611069125256606661901993757914164777394598331485434999629178752520349073131875348129140,
    227180686338704681327216355673113586322143662924116497713143107223827993212588438767317709099139601578,
    512213560138964182593191344894874232191853404636606122120208124222004058413531893202860430116212931072
]


def plateau():
    """An actual odd numerator, with q=1,3,5 on the pure plateau and q=7 active."""
    p = 726523837307337475182573513789435307520336272
    b = 7865784282403135296026985685547087426422475779
    f = Q(p,b)
    assert f.denominator==b and (p+b)%2==1 and FL<f<FH
    xs = [0]+[Q(t,10**102) for t in PROPOSAL]
    assert len(xs)==37
    err = 0
    for i,(u,v) in enumerate(zip(xs,xs[1:]),1):
        if i<=35:
            assert 0<=u<=CAP*v and 0<v<TOP
        a,c = int(v*U),int(u*U)
        assert v*U==a and u*U==c
        lo,hi = op.ZLO,op.ZHI
        assert op.sign(lo,a,c,f)>0>op.sign(hi,a,c,f)
        while hi-lo>1:
            mid = (lo+hi)//2
            if op.sign(mid,a,c,f)>0:
                lo=mid
            else:
                hi=mid
        z = I(lo,hi)
        _,_,R,Qout = op.total([1,f],z,u,v)
        if i>=2:
            res = Q((R-prev).absmax(),U)+Q('.12')*err
            if i<=35:
                err = res/Q('.13')
        prev = Qout
    y = [z,box(u),box(v)]
    for x,X in zip(y,Y):
        inside(x,X)
    res = max(res,Q((Qout-1+1/(4*v*v)).absmax(),U))
    assert res<Q('1e-102')
    H = jac(Y,box(0),box(0),box(f))[0]
    cols = [solve(H,[box(int(i==j)) for i in range(3)]) for j in range(3)]
    assert max(sum(x.absmax() for x in row) for row in zip(*cols))<10*U
    root = [x+seg('-1e-101','1e-101') for x in y]
    scaled = b*b*coeff(root,box(f))[1]
    inside(scaled,seg('.00664','.00665'))
    assert Q(1,4*7**2)<Q('.00664')<Q('.00665')<Q(1,4*5**2)
    assert Q('1.9e-195')<Q('3.15e-6')*((Q('.00664')-Q(1,196))/(b*b))**2
    assert Q('5.05e-6')*((Q('.00665')-Q(1,196))/(b*b))**2<Q('3.2e-195')
    assert Q('.0055')/(4*b*b)<Q('.05')*Q('.18')**69
    print('PASS J=36, q=1,3,5 pure, q=7 active')


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    shape()
    leaves = op.triangle()
    growth()
    inside(I(barrier(-1,True).lo,barrier(1,True).hi),PREV)
    du,df = previous()
    inside(du,DU)
    inside(df,DF)
    print('PASS f in [.09230,.09242], all N>=12, prefix leaves:',leaves)
    terminal()
    plateau()
    print('PASS 32 weighted boxes, norm < .06, correction < .73 r')
    print('PASS curvature in (3,3.8), gap f derivative in (-1.1,-.5)')
    print('PASS center threshold in (.0007,.0008), quadratic onset bounds')


if __name__=='__main__':
    main()
