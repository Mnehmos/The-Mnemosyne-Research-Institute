from exact import P,R,plus,neg,times
from fractions import Fraction as F
import json
ZERO=(0,0)
def I(a,b):return R(a)[0],R(b)[1]
def sq(a):
 a0,a1=a
 return (0 if a0<=0<=a1 else min(a0*a0,a1*a1)//P,-(-max(a0*a0,a1*a1)//P))
def inv(a):
 assert a[0]>0
 return P*P//a[1],-(-P*P//a[0])
def cm(a,b):
 return plus(times(a[0],b[0]),neg(times(a[1],b[1]))),plus(times(a[0],b[1]),times(a[1],b[0]))
def ca(a,b):return plus(a[0],b[0]),plus(a[1],b[1])
def cc(a,r):return times(a[0],r),times(a[1],r)
def ci(d,x):
 z=inv(plus(sq(d),sq(x)));return times(d,z),times(neg(x),z)
def ipow(z,n):
 a=(R(1),ZERO)
 for i in range(n):a=cm(a,z)
 return a
def conj(a):return a[0],neg(a[1])
def upper_abs(a):return max(abs(x) for x in a)
def fields(e,y,W,C):
 k=plus(times(R(2),y),R(-1));u=times(e,k);pc=plus(R(1),neg(y));r=times(e,pc)
 # U-, V-, U+, V+ share the same e,u but swap the double/triple factors.
 mons=[(1,2),(1,3),(2,1),(3,1)]
 v=[(ZERO,ZERO) for _ in mons];dv=v.copy()
 for d,c in zip(W,C):
  p=ci(R(d),e); q=ci(R(d),u)
  PP=[ipow(p,n) for n in range(5)]; QQ=[ipow(q,n) for n in range(5)]
  for j,(n,m) in enumerate(mons):
   b=cc(cm(PP[n],QQ[m]),R(c))
   f1=cc(p,R(n)); f2=cc(q,times(R(m),k))
   val=cm(b,ca(f1,f2));der=val[1],neg(val[0])
   v[j]=ca(v[j],b);dv[j]=ca(dv[j],der)
 def z(i,j):return cm(conj(v[i]),v[j])
 def dz(i,j):return ca(cm(conj(dv[i]),v[j]),cm(conj(v[i]),dv[j]))
 qin=times(R(64),z(0,1)[0]); dq=times(R(64),dz(0,1)[0]);dqo=times(R(64),dz(2,3)[0])
 rp=inv(r)
 dpt=times(R(8),plus(times(rp,dz(2,0)[1]),neg(times(times(pc,sq(rp)),z(2,0)[1]))))
 drho=plus(times(R(F('0.25')),plus(dq,dqo)),dpt)
 Fo=times(times(sq(e),pc),qin)
 dFo=times(pc,plus(times(times(R(2),e),qin),times(sq(e),dq)))
 return Fo,dFo,drho
def run(a,Ld,yD,N):
 y0=F(a['prefix_y']);l=F(a['ell']);rho0=F(a['rho_lower_on_center_ray']);ymax=F(a['rho_through_y']);assert y0+yD<=ymax
 W=list(map(F,['.6','.8','1','1.5','2.3','3.5','5','8']));C=list(map(F,a['coeffs'])); e=I(l-Ld,l+Ld)
 dR=0;dI=ZERO
 for j in range(N):
  me=I(j*ymax/N,(j+1)*ymax/N)
  _,_,drho=fields(e,me,W,C)
  dR=max(dR,upper_abs(drho))
  m2=I(j*y0/N,(j+1)*y0/N)
  _,df,_=fields(e,m2,W,C)
  # Keep sign in derivative integral rather than summing cell absolute values.
  dI=plus(dI,times(df,R(y0/N)))
 Y0=I(y0-yD,y0+yD); fi,_,_=fields(e,Y0,W,C)
 dr=max(dR,0);dell=upper_abs(dI);dy=upper_abs(fi)
 rel=(R(rho0)[0]-times(R(Ld),(dR,dR))[1])
 a0,a1=a['prefix_int_units_1e_34']
 loss=times(R(Ld),(dell,dell))[1]+times(R(yD),(dy,dy))[1]
 return dict(name=a['name'],delta_ell=str(Ld),delta_y=str(yD),derivative_maxrho_upper=float(F(dr,P)),derivative_I_ell_upper=float(F(dell,P)),derivative_I_y_upper=float(F(dy,P)),rho_lower=float(F(rel,P)),prefix=[float(F(a0-loss,P)),float(F(a1+loss,P))],pass_check=rel>0 and a1+loss<0, n=N)
if __name__=='__main__':
 data=json.load(open('witnesses.json'))
 best=[]
 for a in data:
  x=None
  for lrad in ['.0001','.00003','.00001','.000003','.000001','.0000003','.0000001']:
   r=run(a,F(lrad),F('.00003'),512)
   print(r,flush=True)
   if r['pass_check']:x=r;break
  assert x is not None
  best.append(x)
 json.dump(best,open('collars.json','w'),sort_keys=True,indent=2)
