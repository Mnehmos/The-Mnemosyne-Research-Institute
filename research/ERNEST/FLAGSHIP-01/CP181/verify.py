"""Rational proof replay for compact sampling. No floating-point decisions."""
from fractions import Fraction as F
from math import comb, factorial, prod
from functools import lru_cache
import json
@lru_cache(None)
def moment_k_n(k,n):
    a=[(2*j-n,F((-1)**j*comb(k,j)*factorial(2*j),factorial(2*j-n)))
       for j in range(k+1) if 2*j>=n]
    return sum((2*c*d/F(i+j+1) for i,c in a for j,d in a),F())
def bernstein(poly):
    n=len(poly)-1
    return [sum((poly[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)),F()) for i in range(n+1)]
def split(v):
    a=list(v); l=[a[0]];r=[a[-1]]
    while len(a)>1:
        a=[(i+j)/2 for i,j in zip(a,a[1:])]
        l.append(a[0]);r.append(a[-1])
    return l,r[::-1]
@lru_cache(None)
def trigless_K(side,n,depth=9):
    c=F(side,4);d=1-c
    p=[F(0)]*(2*n+1)
    for j in range(5):p[2*n-4+j]=F(comb(4,j))*d**(4-j)*c**j/d**(2*n)
    p[2*n]-=1/d**(2*n)
    assert sum(p)==0
    stack=[bernstein(p)]
    for _ in range(depth):stack=[v for a in stack for v in split(a)]
    return max(max(v) for v in stack)
def norm(k,n,sigma):
    T2=F(4*k+3)*sigma*sigma
    return moment_k_n(k,n)/moment_k_n(k,0)/T2**n
def upper(k,sigma,side,depth=9):
    p=[]
    for n in range(2,k+1):
        v=F(2,9)*trigless_K(side,n,depth)*norm(k,n,sigma)
        p.append((v,n))
    return min(p)
def up(q,n=12):
    B=10**n; c=-((-q.numerator*B)//q.denominator)
    return f'{c//B}.{str(c%B).zfill(n)}'
def run():
    out={}
    for s in map(F,['1','1.25','1.5','1.75','2','2.5','3']):
        for k in [3,4,6,8,10,16]:
            I0=moment_k_n(k,0)
            rv=sum((2*F((-1)**j*comb(2*k,j),2*j+3) for j in range(2*k+1)),F())
            assert rv/I0==F(1,4*k+3)
            m,nm=upper(k,s,1)
            p,np=upper(k,s,-1)
            D=m+p
            ratios=[F('.01')*D/(F(rho)*(1+2*F(pc))) for rho,pc in [('.000116253','.14'),('.000163678','.32')]]
            out[f'{s}_{k}']=dict(sigma=str(s),k=k,T_squared=str((4*k+3)*s*s),orders=[nm,np],
                                 center_deficit_bound=up(D),weak=up(ratios[0]),strong=up(ratios[1]))
    return out
if __name__=='__main__':
    x=run()
    grouped={}
    for key,v in x.items():
        q=v['sigma']
        if q not in grouped or F(grouped[q]['weak'])>F(v['weak']):grouped[q]=v
    assert F(grouped['2']['weak'])<1
    g={}
    for k in grouped:
        s=F(k)
        def nbound(a,n):
            return F(2,9)*trigless_K(a,n)*F(prod(range(1,2*n,2)),1)/(4*s*s)**n
        D=sum(min(nbound(a,n) for n in range(2,17)) for a in (-1,1))
        g[k]=dict(center_deficit_bound=up(D),weak=up(F('.01')*D/(F('.000116253')*(1+2*F('.14')))),
                  strong=up(F('.01')*D/(F('.000163678')*(1+2*F('.32')))))
    out=dict(ratios_are_fractions_not_percent=True,best_tested=grouped,gaussian_same_method=g,full=x)
    t=json.dumps(out,indent=2)+'\n'
    open('result.json','w').write(t)
    print(json.dumps(grouped,indent=2))
