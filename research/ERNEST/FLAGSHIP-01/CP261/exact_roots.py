"""Rational prefix sign and derivative certificates for CP260's stronger witness."""
import json
from fractions import Fraction as F
from pathlib import Path
from cp256.exact import exact_integral,R,plus,times,neg,P
L=F(3); W=list(map(F,['.6','.8','1','1.5','2.3','3.5','5','8']))
C=[[F(x)for x in q]for q in next(k['coeffs']for k in json.load(open('witness_inputs.json'))if k['ell']=='3')]
n=len(W);G=[[sum(c[i]*c[j]for c in C)for j in range(n)]for i in range(n)]
def J(t):
 A=exact_integral(L,t/L,W);s=(0,0)
 for i in range(n):
  for j in range(n):s=plus(s,times(R(G[i][j]),A[i][j]))
 return s
def interval(a,b=None):
 return (R(a)[0],R(a if b is None else b)[1])
def sq(a):
 x0,x1=a
 return (0 if x0<=0<=x1 else min(x0*x0,x1*x1)//P,-(-max(x0*x0,x1*x1)//P))
def recip(a):
 assert a[0]>0
 return (P*P//a[1],-(-P*P//a[0]))
def cadd(a,b):return (plus(a[0],b[0]),plus(a[1],b[1]))
def cm(a,b):return (plus(times(a[0],b[0]),neg(times(a[1],b[1]))),plus(times(a[0],b[1]),times(a[1],b[0])))
def cS(x,a):return (times(x,a[0]),times(x,a[1]))
def cr(a):
 norm=recip(plus(sq(a[0]),sq(a[1])))
 return (times(a[0],norm),times(neg(a[1]),norm))
def dJ(t0,t1):
 u=interval(2*t0-L,2*t1-L);ra=interval(L-t1,L-t0)
 A=[]
 for d in W:
  one=cr((R(d),R(L)));two=cr((R(d),u));u0=cm(one,cm(two,two));v0=cm(u0,two);A.append((u0,v0))
 z=(0,0)
 for c in C:
  U,V=((0,0),(0,0)),((0,0),(0,0))
  for j in range(n):
   U=cadd(U,cS(R(c[j]),A[j][0]));V=cadd(V,cS(R(c[j]),A[j][1]))
  z=plus(z,plus(times(U[0],V[0]),times(U[1],V[1])))
 return times(times(R(64),ra),z)
def roots(a,b,l,r,sign):
 a,b,l,r=map(F,[a,b,l,r]);assert a<l<r<b
 h0,h1=J(l),J(r)
 assert (h0[1]<0 and h1[0]>0)if sign>0 else (h0[0]>0 and h1[1]<0)
 k=1024;d=(b-a)/k
 s=[dJ(a+i*d,a+(i+1)*d)for i in range(k)]
 z=min(x[0]for x in s),max(x[1]for x in s)
 assert z[0]>0 if sign>0 else z[1]<0
 return dict(range=[str(a),str(b)],time_bracket=[float(l),float(r)],J_left=h0,J_right=h1,derivative=[x/P for x in z],n_cells=k)
O=dict(entry=roots('.56','.595','.57757202912','.57757202915',-1),
       return_to_launch=roots('1.00','1.04','1.01716456226','1.01716456230',1),
       values={t:[h/P for h in J(F(t))]for t in ('.900','1.25','1.35','3.0')})
print(json.dumps(O,indent=2,sort_keys=True))
Path('exact_roots.json').write_text(json.dumps(O,indent=2,sort_keys=True)+'\n')
