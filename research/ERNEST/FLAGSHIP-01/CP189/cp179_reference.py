"""Certified static TOV enclosures and CP178 check, standard library only."""
from fractions import Fraction as Q
from math import isqrt
import json
S=10**42
def ceil(n,d):return -((-n)//d)
class I:
 def __init__(self,a,b=None):self.lo=a;self.hi=a if b is None else b;assert self.lo<=self.hi
 def __add__(self,o):
  o=iv(o);return I(self.lo+o.lo,self.hi+o.hi)
 __radd__=__add__
 def __neg__(self):return I(-self.hi,-self.lo)
 def __sub__(self,o):return self+-iv(o)
 def __rsub__(self,o):return iv(o)+-self
 def __mul__(self,o):
  o=iv(o);v=[self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi];return I(min(v)//S,ceil(max(v),S))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=iv(o);assert o.lo>0,(self,o)
  v=[(a*S,b) for a in (self.lo,self.hi) for b in (o.lo,o.hi)]
  return I(min(a//b for a,b in v),max(ceil(a,b) for a,b in v))
 def __rtruediv__(self,o):return iv(o)/self
 def sqrt(self):
  assert self.lo>=0
  return I(isqrt(self.lo*S),isqrt(self.hi*S)+1)
 def square(self):
  if self.lo>=0:return self*self
  if self.hi<=0:return (-self)*(-self)
  return I(0,ceil(max(self.lo*self.lo,self.hi*self.hi),S))
 def band(self,n=12):
  k=10**n
  def fmt(j):
   return ('-' if j<0 else '')+str(abs(j)//k)+'.'+str(abs(j)%k).zfill(n)
  return [fmt(self.lo*k//S),fmt(ceil(self.hi*k,S))]
 def __repr__(self):return str(self.band())
def iv(x):
 if isinstance(x,I):return x
 q=Q(x)
 return I(q.numerator*S//q.denominator,ceil(q.numerator*S,q.denominator))
def hull(a,b):return I(min(a.lo,b.lo),max(a.hi,b.hi))
def atan1(k,n=40):
 x=Q(1,k);r=sum(((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n)),Q(0))
 other=r+(-1)**n*x**(2*n+1)/(2*n+1)
 return hull(iv(r),iv(other))
PI=16*atan1(5)-4*atan1(239)
def exp0(a,n=28):
 assert 0<=a.lo<=a.hi<S
 t=iv(1);s=iv(1)
 for i in range(1,n+1): t=t*a/i;s=s+t
 upper=s+t*a/(n+1)/(1-a/(n+2))
 return I(s.lo,upper.hi)
def tov(pc,n):
 p=iv(pc);h=(1+p)/3
 # exact x mesh j/n; use slabs with certified drop below B dx²/2.
 B=16; lc=None; bracket=[]
 min_denom=S
 for j in range(2*n):
  xl=j; xr=j+1; dt=iv(Q(xr*xr-xl*xl,2*n*n))
  xb=hull(iv(Q(xl*xl,n*n)),iv(Q(xr*xr,n*n)))
  pbox=I((p-B*dt).lo,p.hi)
  assert pbox.lo>-S//20,(j,p,pbox)
  w=Q(xl**3,xr**3)
  def enclosure(pb):
   hb=hull(h,w*h+(1-w)*(1+pb)/3)
   den=1-2*xb*hb
   assert den.lo>0 and (hb+pb).lo>0
   ff=(1+2*pb)*(hb+pb)/den
   return hb,den,ff
  hbox,denom,f=enclosure(pbox)
  assert 0<f.lo<=f.hi<B*S,(pc,j,f,denom)
  pbox=I((p-dt*I(f.hi)).lo,p.hi)
  hbox,denom,f=enclosure(pbox)
  min_denom=min(min_denom,denom.lo)
  # H(x)=average over interior; if first crossing ever happens this step,
  # its x and H are included in these slabs. Keep only possible slabs.
  nextp=p-dt*f
  newh=iv(Q(xl**3,xr**3))*h+iv(1-Q(xl**3,xr**3))*(1+pbox)/3
  if p.hi>0 and nextp.lo<=0:
   bracket.append((xb,hbox))
  p,h=nextp,newh
  if p.hi<=0:break
 else:raise AssertionError('surface not bracketed')
 assert bracket and p.hi<0
 X,H=bracket[0]
 for xx,hh in bracket[1:]:X=hull(X,xx);H=hull(H,hh)
 C=2*X*H
 a0=((1-C)/(1+2*iv(pc))).sqrt()
 rho=X/(4*PI*18**2)
 return dict(x_s=X.sqrt(),h_s=H,compactness2M_over_R=C,alpha0=a0,rhoS=rho,minimum_1_minus_2xh_margin=I(min_denom,S)),j+1,len(bracket)
def bound(pc,rhohi,alphalo,rholo,t):
 b=1/iv(alphalo);mu=iv(rhohi);p=iv(pc)*mu;rho=mu+p
 z=8*PI*rho/3
 B=b.square()-1
 K=B+z*PI.square()
 Rad2=PI.square()/K
 hh=1-z*Rad2
 W=2/(1+hh.sqrt())
 D=exp0(2*PI*(rho/3+p)*PI.square()/B)
 d=(1+1/D)/(K.sqrt()*W)
 Am=2*D*K*K.sqrt()/PI
 Ap=Am/(1+d.square())
 beta=4-3*iv(t)
 q=[]
 for s,A in [(-1,Am),(1,Ap)]:
  dv=(beta*b+s).sqrt()-(beta+s).sqrt()
  q.append(A*dv.square()/(24*PI))
 cap=q[0]+q[1]
 return dict(R0=Rad2.sqrt(),A_minus=Am,A_plus=Ap,central_stress_cap=cap,ratio=iv('0.01')*cap/((1+2*iv(pc))*rholo))
def run():
 out={}
 for pc in ['.14','.32']:
  variants=[]
  a,slo,shi,price={'.14':('.720','.000116','.000117','.78'),'.32':('.550','.000163','.000165','.85')}[pc]
  for n in [2048,8192,32768]:
   X,j,k=tov(pc,n)
   eligible=X['alpha0'].lo>=iv(a).hi and X['rhoS'].lo>=iv(slo).hi and X['rhoS'].hi<=iv(shi).lo
   variants.append(dict(n=n,steps=j,surface_slabs=k,bracket={k:y.band() for k,y in X.items()},original_inputs_proved=eligible))
   if n==32768:assert eligible
  t0=bound(pc,shi,a,slo,'0');t1=bound(pc,shi,a,slo,price)
  assert t0['ratio'].hi<S and t0['R0'].hi<18*S
  # Round the certified metric enclosure OUTWARD at convenient decimal precision.
  rr=X['rhoS'].band(9); af=X['alpha0'].band(5)[0]
  tight=bound(pc,rr[1],af,rr[0],'0');tight_dual=bound(pc,rr[1],af,rr[0],price)
  out[pc]=dict(grids=variants,cp178_inputs=dict(alpha_floor=a,rho=[slo,shi]),cp178_ratio=t0['ratio'].band(),cp178_rho_nonnegative_ratio=t1['ratio'].band(),
            improved_inputs=dict(alpha_floor=af,rho=rr),improved_ratio=tight['ratio'].band(),improved_rho_nonnegative_ratio=tight_dual['ratio'].band(),
            improved_deficit=tight['central_stress_cap'].band())
 return out
if __name__=='__main__':
 ans=run()
 data=json.dumps(ans,indent=2,sort_keys=True)+'\n'
 open('result.json','w').write(data)
 print(data,end='')
