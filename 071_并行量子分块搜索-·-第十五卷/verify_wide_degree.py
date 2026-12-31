"""Degree certificate for the two real stationary points of the assignment problem.
Inputs are the two exact elimination polynomials from verify_wide_irrational.py.
"""
from math import isqrt
from verify_wide_irrational import test

def rank(rows,p):
    n=len(rows)
    mat=[r[:] for r in rows]
    r=0
    for j in range(n):
        i=next((i for i in range(r,n) if mat[i][j]%p),None)
        if i is None:continue
        mat[i],mat[r]=mat[r],mat[i]
        for h in range(r+1,n):
            c=mat[h][j]*pow(mat[r][j],-1,p)%p
            for k in range(j,n):
                mat[h][k]=(mat[h][k]-c*mat[r][k])%p
        r+=1
    return r

def check(K,b,p,coeffs):
    assert all(p%i for i in range(2,isqrt(p)+1))
    F=[y for a in coeffs for y in (a,0)][:-1]
    n=len(F)-1
    assert n==60 and F[n]%p
    leading=pow(F[n],-1,p)
    last=[-v*leading%p for v in F[:n]]
    row=[1]+[0]*(n-1)
    cols=[]
    for j in range(n):
        cols.append(row)
        for _ in range(p):
            row=[(x+row[-1]*y)%p for x,y in zip([0]+row[:-1],last)]
    diff=[[(a-int(i==j))%p for j,a in enumerate(r)]
          for i,r in enumerate(cols)]
    assert rank(cols,p)==60 and rank(diff,p)==59
    print('PASS:',K,b,'prime',p,'ranks 60,59; degree 60 for x_*')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    for K,b,h,p in ((12,10,19,349),(11,13,59,397)):
        check(K,b,p,test(K,b,h))
