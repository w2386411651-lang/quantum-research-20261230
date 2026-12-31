"""Reproduce the four-round table at K=10000 (root and sign checks included)."""
import math,sys
from pathlib import Path
from verify_band_four import Q,I,W,point,ctx
root=Path(__file__).resolve().parent
ctx.prec=194
def trunc(x,n=24):
    y=x*10**n
    k=int(y.floor().unique_fmpz())
    assert k>=0 and y>k and y<k+1
    return '0.'+str(k).zfill(n)
def gen(B=4000):
    rows=[]
    for b in range(1,B+1):
        for a in range(math.ceil((1+I-W)*b),math.floor((1+I+W)*b)+1):
            if math.gcd(a,b)!=1:continue
            x=Q(a-b,b)
            if a%2:
                s,p,_=point(x,W,0)
                r,q,_=point(x,W,Q(1,4*b*b))
                assert s>r and p>q
                d,e=trunc(s-r),trunc(p-q)
            else:
                _,q,_=point(x,W,0)
                d=e='0'
            rows.append((a,b,trunc(q),d,e))
    return rows
def run():
    if not __debug__:raise SystemExit('keep assertions on')
    rows=gen()
    lines=['m,n,P_min,D_scaled_angle,P_double_minus_min']
    lines.extend(','.join(map(str,r)) for r in rows)
    out='\n'.join(lines)+'\n'
    if '--generate' in sys.argv:
        with open('band-four.csv','x',encoding='ascii',newline='') as f:f.write(out)
    else:
        assert out==(root/'band-four.csv').read_text(encoding='ascii')
    print('PASS:',len(rows),'primitive ratios,',sum(r[0]%2 for r in rows),'strict, through n=4000')
if __name__=='__main__': run()
