"""Exact bounds for adaptive CP260 certificates and a continuous stopping-time interval.

All arithmetic is Fraction arithmetic or CP256 outward fixed-point intervals. Float
conversions only print certificate results. No optimizer or numerical dependencies.
"""
import sys,json,math
from itertools import product
from functools import cache
from fractions import Fraction as F
sys.path.insert(0,'cp259')
from certify import I,M, pos, rational, K
from prior.exact import P, R, plus, times, exact_rho, ldl, cm, ca, cp, scl, ci
from mass import W
n=len(W)
Z=(F(0),F(0))
L=[list(map(F,r))for r in json.load(open('congruence.json'))]
N=M(F(60))
BM=[[F(a+b,2*P) for a,b in r]for r in N]
err=n*max(F(b-a,2*P)for r in N for a,b in r)
BM=[[x-(err if i==j else 0) for j,x in enumerate(a)]for i,a in enumerate(BM)]
def cgn(A,i,j):return sum(L[k][i]*A[k][l]*L[l][j]for k,l in product(range(n),repeat=2))
C=[[cgn(BM,i,j)for j in range(n)]for i in range(n)]
for m in range(200,0,-1):
    b=F(m,1000)
    try:
      p0=min(ldl([[x-(b if i==j else 0) for j,x in enumerate(a)]for i,a in enumerate(C)]))
      break
    except AssertionError:pass
else: raise AssertionError('no positive mass comparator verified')

def sqrtup(a):
    s=10**14
    return F(math.isqrt((a*s*s).numerator//(a*s*s).denominator)+1,s)

def taylor_norm(ell,y,delta,p):
    h=[(d,ell*(2*y-1))for d in W];z=[(d,ell)for d in W]
    c=[ci(zk)for zk in z]
    # Exact expansion in η = Y-y of U=[z h^2]^-1, or V=[z h^3]^-1.
    # h(η)=h(0)+2i ell η. For k>=5 ratio of successive binomial
    # terms is <= ((p+5)/6) * ηratio and decreases. No floating inputs.
    shells=[]
    for k in range(5):
       coeff=scl((-1)**k*math.comb(p+k-1,k),cp((F(0),2*ell),k))
       shells.append([cm(coeff,cm(a,cp(v,-p-k)))for a,v in zip(c,h)])
    dmin=[max(u,abs(v))for u,v in h]
    u0=[]
    for j in range(n):
       amp=F(0)
       for k,a in enumerate(shells):
          val=Z
          for i in range(n):val=ca(val,scl(L[i][j],a[i]))
          amp+=(abs(val[0])+abs(val[1]))*delta**k
       for i,hh in enumerate(dmin):
          s=2*ell*delta/hh;g=F(p+5,6)*s
          assert g<1
          amp+=abs(L[i][j])*F(math.comb(p+4,5),1)*s**5/(max(z[i])*hh**p*(1-g))
       u0.append(amp)
    return sqrtup(sum(x*x for x in u0))
@cache
def get_bulk(r,t):return rational(exact_rho(r+t,t/(r+t),W))
def verify(file, include_windows=True):
    row=json.load(open(file));ell,y,end=map(F,[row['l'],row['y'],row['end']]);S=[a.copy()for a in I(ell,y)]
    total=F(0);kinds={}
    for name,*R0,q in row['weights']:
       a=F(q);assert a>=0;kinds[name]=kinds.get(name,0)+1
       if name=='bulk':
          r,t=map(F,R0);assert r>0 and 0<=t<=end
          A=get_bulk(r,t);a=-a
       elif name=='mass':
          s=F(R0[0]);assert s>0;A=M(s);total+=a
       else:
          assert name in ('pt0','q0')
          s=F(R0[0]);assert s>=0;A=K(name,s,ell);a=-a
       for i,j in product(range(n),repeat=2):S[i][j]=plus(S[i][j],times(R(a),A[i][j]))
    for k in range(13,0,-1):
       extra=F(1,10**k)
       try:p,e=pos([[plus(S[i][j],times(R(extra),N[i][j]))for j in range(n)]for i in range(n)]);break
       except AssertionError:pass
    else: raise ArithmeticError(file)
    point=total+extra
    # Congruence: define Y=L^-1 X L^-T. tr(B60 X)>=b tr(Y).
    # Trace with rank-one complex bilinear <= tr(Y) ||L^T U|| ||L^T V||.
    # Thus uniform derivative on the y window bounded per sample compactness
    # by Lipschitz coefficient below. Positivity conditions stop at 'end'.
    result=[]
    for delta in (map(F,['.00025','.001','.002']) if include_windows else []):
       assert ell*(y-delta)>=end and y+delta<=1
       u=taylor_norm(ell,y,delta,2);v=taylor_norm(ell,y,delta,3)
       q=64*ell*ell*(1-y+delta)*u*v/b
       result.append(dict(delta=str(delta),Y_interval=[str(y-delta),str(y+delta)],norm_U=float(u),norm_V=float(v),derivative_cap=float(q),
                          compactness_coefficient=float(point+q*delta),exact_bound=str(point+q*delta)))
    return dict(ell=str(ell),y=str(y),through_bulk_t=str(end),point_cap=float(point),point_cap_exact=str(point),margin_guard=str(extra),LDL_min_pivot=float(p),
                error_matrix_bound=float(n*e),B60_comparator=str(b),B60_LDL_min_pivot=float(p0),dual_terms=kinds,time_windows=result,history=row['history'])
if __name__=='__main__':
    a=[verify('dual_'+k+'.json')for k in ('3','5')]
    print(json.dumps(a,indent=2,sort_keys=True))
    json.dump(a,open('exact260.json','w'),sort_keys=True,indent=2)
