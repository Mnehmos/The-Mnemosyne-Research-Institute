"""Rational/interval certification without any SDP solver or floating point."""
from fractions import Fraction as F
import json,math
P=10**34
def R(x):
 x=F(x)*P; return (x.numerator//x.denominator,-(-x.numerator//x.denominator))
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[1],-a[0])
def times(a,b):
 v=[x*y for x in a for y in b]
 return (min(v)//P,-(-max(v)//P))
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def ca(a,b):return a[0]+b[0],a[1]+b[1]
def cs(a,b):return a[0]-b[0],a[1]-b[1]
def scl(x,a):return x*a[0],x*a[1]
def cg(a):return a[0],-a[1]
ONE=(F(1),F(0))
def ci(a):
 z=a[0]**2+a[1]**2
 return a[0]/z,-a[1]/z
def cp(a,n):
 if n<0:return cp(ci(a),-n)
 v=ONE
 for j in range(n):v=cm(v,a)
 return v
def fracstep(z,n=88,alt=False):
 # For |z|≤1/2, omitted series bounded by absolute geometric tail.
 assert abs(z)<=F(1,2)
 zz=times(R(z),R(z));p=R(z);a=(0,0)
 for j in range(n):
  a=plus(a,times(p,R(F(1,2*j+1))))
  p=times(p,neg(zz) if alt else zz)
 err=R(abs(z)**(2*n+1)/((2*n+1)*(1-z*z)))[1]
 return (a[0]-err,a[1]+err)
PI=plus(times(R(16),fracstep(F(1,5),alt=True)),times(R(-4),fracstep(F(1,239),alt=True)))
def atan(x):
 if x<0:return neg(atan(-x))
 if x>1:return plus(times(PI,R(F(1,2))),neg(atan(1/x)))
 if x>F(1,2):return plus(times(PI,R(F(1,4))),fracstep((x-1)/(x+1),alt=True))
 return fracstep(x,alt=True)
ln2=times(R(2),fracstep(F(1,3)))
def log(x):
 assert x>0;k=0
 while x<1:x*=2;k-=1
 while x>=2:x/=2;k+=1
 return plus(times(R(k),ln2),times(R(2),fracstep((x-1)/(x+1))))
def logstep(a,b,p):
 d=p[1]; assert p[0]==0 and d!=0
 return (times(R(F(1,2)),log((b*b+d*d)/(a*a+d*d))),times(R(1 if d>0 else -1),plus(atan(b/abs(d)),neg(atan(a/abs(d))))))
def invstep(a,b,p,n):
 # primitive integral of (u-p)^(-n)
 return scl(F(-1,n-1),cs(cp(cs((b,F(0)),p),1-n),cp(cs((a,F(0)),p),1-n)))
def Ri(z,c):return plus(times(z[0],R(c[0])),times(z[1],R(-c[1])))
def term(l,a,b,di,dj):
 p=(F(0),-di);q=(F(0),dj)
 d=cs(p,q);e=cs(q,p);lp=(l,di);lq=(l,-dj)
 polep=[ca(scl(-1,cp(d,-3)),scl(-3,cm(lp,cp(d,-4)))),cm(lp,cp(d,-3))]
 poleq=[ca(scl(2,cp(e,-3)),scl(3,cm(lq,cp(e,-4)))),
        ca(scl(-1,cp(e,-2)),scl(-2,cm(lq,cp(e,-3)))),cm(lq,cp(e,-2))]
 pre=cm((F(0),F(-16)),ci(cm((di,-l),(dj,l))))
 total=(0,0)
 for pole,cs0 in [(p,polep),(q,poleq)]:
  for n,c in enumerate(cs0,1):
   k=cm(pre,c)
   if n==1:total=plus(total,Ri(logstep(a,b,pole),k))
   else:total=plus(total,R(cm(invstep(a,b,pole,n),k)[0]))
 return total
def exact_integral(l,y,ds):
 a=-l;b=l*(2*y-1)
 n=len(ds); T=[[term(l,a,b,di,dj) for dj in ds] for di in ds]
 return [[times(R(F(1,2)),plus(T[i][j],T[j][i])) for j in range(n)] for i in range(n)]
def outer(a,b):
 n=len(a);return [[scl(F(1,2),ca(cm(cg(a[i]),b[j]),cm(cg(a[j]),b[i]))) for j in range(n)] for i in range(n)]
def exact_rho(l,y,ds):
 t=l*y;r=l-t; a=[];b=[];ar=[];br=[]
 for d in ds:
  z=(d,t);g=ca((r*r,F(0)),cp(z,2))
  a.append(scl(2*r,cm(z,cp(g,-2))));b.append(scl(2*r*r,cp(g,-2)))
  ar.append(ca(scl(2,cm(z,cp(g,-2))),scl(-8*r*r,cm(z,cp(g,-3)))))
  br.append(ca(scl(4*r,cp(g,-2)),scl(-8*r**3,cp(g,-3))))
 A=outer(a,br);B=outer(b,ar);Y=outer(a,b);n=len(ds)
 return [[4*(A[i][j][0]-B[i][j][0]+2*Y[i][j][0]/r)/r**2 for j in range(n)] for i in range(n)]
def exact_launch(r,ds,kind):
 x=r*r;j=[1/(x+d*d)**2 for d in ds];h=[d*a for d,a in zip(ds,j)]
 jp=[-2/(x+d*d)**3 for d in ds];hp=[d*a for d,a in zip(ds,jp)]
 def sym(a,b,i,j):return (a[i]*b[j]+a[j]*b[i])/2
 n=len(ds)
 K=[[sym(h,j,i,k) for k in range(n)] for i in range(n)]
 if kind=='pt0':return [[16*v for v in row] for row in K]
 assert kind=='q0'
 return [[64*(K[i][k]+x*(sym(h,jp,i,k)-sym(j,hp,i,k))) for k in range(n)] for i in range(n)]
def ldl(A):
 A=[list(x) for x in A];n=len(A);pp=[]
 for j in range(n):
  z=A[j][j];assert z>0,(j,float(z));pp.append(z)
  for i in range(j+1,n):
   for k in range(i,n):
    v=A[i][k]-A[i][j]*A[k][j]/z
    A[i][k]=A[k][i]=v
 return pp
def certify(row):
 ds=list(map(F,row['widths']));l,y,beta=map(F,[row['ell'],row['yend'],row['beta']]);n=len(ds)
 T=exact_integral(l,y,ds)
 U=[[F(v[0]+v[1],2*P) for v in row] for row in T]
 # Each symmetric entry of the integration error has absolute error at most delta.
 delta=max(F(v[1]-v[0],2*P) for r in T for v in r)
 E=[[6/(x+y)**4 for y in ds] for x in ds]
 for i in range(n):
  for j in range(n):U[i][j]-=beta*E[i][j]+(n*delta if i==j else 0)
 for d in row['dual']:
  kind,where,lam=d;where=F(where);lam=F(lam);assert lam>=0
  K=exact_rho(l,where,ds) if kind=='rho' else exact_launch(where,ds,kind)
  for i in range(n):
   for j in range(n):U[i][j]-=lam*K[i][j]
 diag=ldl(U)
 return {'ell':str(l),'yend':str(y),'beta_E_over_16pi2':str(beta),'n_terms':len(row['dual']),'kinds':sorted(set(d[0] for d in row['dual'])),'entry_error_upper':str(delta),'min_exact_ldl_pivot':str(F((min(diag)*10**30).__floor__(),10**30)),'min_exact_ldl_pivot_approx':float(min(diag)),'max_exact_ldl_pivot_approx':float(max(diag))}
if __name__=='__main__':
 rr=[certify(x) for x in json.load(open('duals.json'))];print(json.dumps(rr,indent=2));json.dump(rr,open('certificates.json','w'),indent=2,sort_keys=True)
