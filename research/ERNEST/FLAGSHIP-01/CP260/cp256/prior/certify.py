"""Exact launch certificate and outward-rounded fixed-point prefix range."""
from fractions import Fraction as F
from math import comb
import sympy as s
import json,sys
D=[F(x) for x in ['.6','.8','1','1.5','2.3','3.5','5','8']]
C=[F(x) for x in ['4.8','-21.28','29.44','-26.47','29.65','-27.64','11.16','16.09']]
def bern_check(poly):
 n=poly.degree(); coeff=[F(poly.nth(k)) for k in range(n+1)]
 # x=u/(1-u); coefficients of (1-u)^n P(x) in Bernstein basis.
 b=[a/comb(n,j) for j,a in enumerate(coeff)]
 leaves=[]; stack=[(b,0)]
 while stack:
  a,k=stack.pop()
  if min(a)>0: leaves.append((k,min(a)));continue
  assert k<45, (k,a[0],a[-1])
  assert a[0]>0 and a[-1]>0,(k,a[0],a[-1])
  l=[a[0]];r=[a[-1]]
  while len(a)>1:
   a=[(a[i]+a[i+1])/2 for i in range(len(a)-1)]
   l.append(a[0]);r.append(a[-1])
  stack.append((l,k+1));stack.append((r[::-1],k+1))
 return {'degree':n,'leaves':len(leaves),'depth':max(k for k,v in leaves),'min_bern':str(min(v for k,v in leaves))}
def launch():
 x=s.Symbol('x')
 factors=[s.Poly((x+s.Rational(d)**2)**2,x,domain=s.QQ) for d in D]
 den=s.prod(factors)
 j=sum((s.Rational(c)*den.exquo(f) for c,f in zip(C,factors)),s.Poly(0,x,domain=s.QQ))
 h=sum((s.Rational(c*d)*den.exquo(f) for c,d,f in zip(C,D,factors)),s.Poly(0,x,domain=s.QQ))
 p=h*j+s.Poly(x,x)*(h*j.diff()-j*h.diff())
 data={name:bern_check(poly) for name,poly in [('h',h),('j',j),('q',p)]}
 for name,poly in [('h',h),('j',j),('q',p)]:
  data[name]['sturm_nonnegative_root_count']=int(poly.count_roots(0,s.oo)); assert data[name]['sturm_nonnegative_root_count']==0
 return data
P=10**24
def rat(x):
 x=F(x)*P; return (x.numerator//x.denominator,-(-x.numerator//x.denominator))
def I(l,h):return (rat(l)[0],rat(h)[1])
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[1],-a[0])
def mul(a,b):
 z=[i*j for i in a for j in b]
 return (min(z)//P,-(-max(z)//P))
def sq(a):
 z=[i*i for i in a]
 return (0 if a[0]<=0<=a[1] else min(z)//P,-(-max(z)//P))
def inv(a):
 assert a[0]>0
 return (P*P//a[1],-(-P*P//a[0]))
def cmul(a,b):
 return (add(mul(a[0],b[0]),neg(mul(a[1],b[1]))),add(mul(a[0],b[1]),mul(a[1],b[0])))
def c_inv(d,x):
 v=inv(add(sq(d),sq(x)))
 return mul(d,v),mul(neg(x),v)
def cbasis(ell,y,L,k=5):
 if L is None:L=[tuple(mul(rat(c),u) for u in c_inv(rat(d),ell)) for c,d in zip(C,D)]
 u=mul(ell,add(mul(rat(2),y),rat(-1)))
 B=[[(0,0),(0,0)] for _ in range(2,k+1)]
 for d,z in zip(D,L):
  v=c_inv(rat(d),u);a=cmul(z,cmul(v,v))
  for k,p in enumerate(B):
   if k:a=cmul(a,v)
   for j in range(2):p[j]=add(p[j],a[j])
 return B
def re(A,B):return add(mul(A[0],B[0]),mul(A[1],B[1]))
def im(A,B):return add(mul(A[0],B[1]),neg(mul(A[1],B[0])))
def eval_q(ell,y,L=None):
 A,B=cbasis(ell,y,L,3)
 return mul(rat(64),re(A,B))
def prefix(lo,hi,ya,yb,N):
 ell=I(lo,hi)
 L=[tuple(mul(rat(c),u) for u in c_inv(rat(d),ell)) for c,d in zip(C,D)]
 dt=(yb-ya)/N; w=rat(dt); L2=sq(ell); co=rat(dt**3/24)
 Q=(0,0)
 for j in range(N):
  y=I(ya+j*dt,ya+(j+1)*dt); m=rat(ya+(F(j)+F(1,2))*dt)
  v=mul(L2,add(rat(1),neg(m)))
  Q=add(Q,mul(w,mul(v,eval_q(ell,m,L))))
  A,B,C4,C5=cbasis(ell,y,L,5)
  dq=mul(mul(rat(384),ell),im(A,C4))
  ddq=mul(mul(rat(384),L2),add(mul(rat(4),re(B,C4)),mul(rat(-8),re(A,C5))))
  M=mul(L2,add(mul(add(rat(1),neg(y)),ddq),mul(rat(-2),dq)))
  k=max(map(abs,M));Q=add(Q,mul(co,(-k,k)))
 return Q
def local_rho(lo,hi):
 ell=I(lo,hi); y=I(F('0.485999'),F('0.486001'))
 u=mul(ell,add(mul(rat(2),y),rat(-1)))
 r=mul(ell,add(rat(1),neg(y)))
 def components(v,w):
  A=[(0,0),(0,0)];B=[(0,0),(0,0)]
  for d,c in zip(D,C):
   a=c_inv(rat(d),v);b=c_inv(rat(d),w)
   z=cmul(a,cmul(b,b));v3=cmul(z,b)
   for j in range(2):
    A[j]=add(A[j],mul(rat(c),z[j]));B[j]=add(B[j],mul(rat(c),v3[j]))
  return A,mul(rat(64),re(A,B))
 Uminus,qminus=components(ell,u); Uplus,qplus=components(u,ell)
 pt=mul(mul(rat(8),inv(r)),im(Uplus,Uminus))
 rho=add(mul(rat(F(1,4)),add(qplus,qminus)),pt)
 assert rho[1]<0 and qminus[1]<0 and qplus[0]>0,(rho,qminus,qplus)
 return {'y':['0.485999','0.486001'],'rho':[v/P for v in rho],'q_in':[v/P for v in qminus],'q_out':[v/P for v in qplus]}
def report(N):
 lo,hi=F('21.63995'),F('21.64005'); y=F(22,45)
 p=prefix(lo,hi,F(0),y,N)
 assert p[1]<0,p
 # A time-collar extension: center around y=22/45 and bound any signed remainder.
 dy=F(3,100000); ell=I(lo,hi); yr=I(y-dy,y+dy)
 der=mul(mul(sq(ell),add(rat(1),neg(yr))),eval_q(ell,yr))
 e=mul(rat(dy),(-max(abs(v) for v in der),max(abs(v) for v in der)))
 ext=add(p,e);assert ext[1]<0
 return {'ell':[str(lo),str(hi)],'y':[str(y-dy),str(y+dy)],'quadrature_bins':N,'interval_scale':P,'at_fixed_y_int':p,'closed_time_collar_int':ext,'closed_time_collar_float':[v/P for v in ext]}
if __name__=='__main__':
 out={'widths':list(map(str,D)),'coeffs':list(map(str,C)),'launch':launch()}
 out['negative_prefix']=report(int(sys.argv[1]) if len(sys.argv)>1 else 4096)
 out['earlier_negative_density']=local_rho(F('21.63995'),F('21.64005'))
 E=sum(6*c*b/(d+a)**4 for c,d in zip(C,D) for b,a in zip(C,D));out['energy_over_16pi2']=str(E)
 print(json.dumps(out,indent=2));json.dump(out,open('certificate.json','w'),indent=2,sort_keys=True)
