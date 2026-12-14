import numpy as np, json
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from scipy.special import expit
from matplotlib import pyplot as plt
def S(x):
 if x<=1e-6:return 0.,0.
 if x>=1-1e-6:return 1.,0.
 q=expit(1/(1-x)-1/x)
 return q,q*(1-q)*((1-x)**-2+x**-2)
def source(r,p,R0,R1,R2,d):
 h,hp=S((r-R0)/(R1-R0));k,kp=S((r-R1)/(R2-R1))
 psi=d*h;u=d*hp/(R1-R0)
 mom=-np.sqrt(p)*(1-k);kT=p*(1-k); dk=-p*kp/(R2-R1)
 U=p*(3*p-1)/2*np.exp(-2*psi/np.sqrt(p))*(1-S(psi/d)[0])
 Jr=-mom*u/(4*np.pi)
 kL=kT+r*(dk+4*np.pi*Jr)
 return mom,u,U,kT,kL,dk,Jr
def full(p,R0,R1,R2,d,N):
 M0=p*p*R0**3/2
 def derivatives(r,v,typ):
  pi,g,U,kT,kL,dk,J=source(r,p,R0,R1,R2,d)
  if typ=='M':A=1-2*v[0]/r+r*r*kT*kT
  else:A=1-2*v[0]/r
  amp=pi*pi+A*g*g+2*U
  if typ=='M':return [r*r*amp/2+r**3*kT*pi*g]
  return [r*r*amp/2-r*r*kT*kL-r*r*kT*kT/2]
 def go(ty):
  return solve_ivp(lambda r,y:derivatives(r,y,ty),(R0,R2),[M0 if ty=='M' else 0.],
   dense_output=True,rtol=5e-13,atol=2e-14,method='DOP853',max_step=(R2-R0)/N)
 a,b=go('M'),go('m');assert a.success and b.success
 r=np.linspace(R0,R2,2001)
 m=a.sol(r)[0];q=b.sol(r)[0]
 pi,g,U,kt,kl,dk,J=np.array([source(x,p,R0,R1,R2,d) for x in r]).T
 A=1-2*q/r; mismatch=np.max(abs(m-q-.5*r**3*kt*kt));un=1-2*m/r;dens=pi*pi+A*g*g+2*U
 assert mismatch<2e-11 and un.min()>.2 and A.min()>.2 and np.min(dens)>-1e-13 and np.min(m)>0
 return dict(p=p,R0=R0,R2=R2,delta=d,N=N,ADM=float(m[-1]),max_2M_r=float(max(np.max(2*m/r),p*p*R0**2)),
    min_A=float(np.min(A)),mismatch=float(mismatch),max_density_times8pi=float(np.max(np.abs(dens))),finite_center=True),(r,m,A,un)
def win(s):
 if s<=6:return S((s-.5)/.5)[0]
 return 1-S(s-6)[0]
def control(p,B,R0):
 def basic(s):
  x=np.exp(-s);I=(1-x**(1-p))/(1-p);chi=2-I
  Z=(B*np.sqrt(p)*win(s)-p)*chi*x**(p-1)
  l=-B*np.sqrt(p)*quad(win,0,s,points=[x for x in (.5,1.,6.,7.) if x<s],epsabs=1e-11)[0]
  return I,chi,Z,chi*x**p*np.exp(-l),l
 a=brentq(lambda t:basic(t)[2]-1,2,4);b=brentq(lambda t:basic(t)[2]-1,6,7)
 x0,x1=basic(a),basic(b)
 I=1/(1-p)
 assert max(x0[0]+x0[1],x1[0]+x1[1],I)<R0 and basic(7)[2]<-1
 out=dict(p=p,B=B,on=a,off=b,r_on=x0[3],r_off=x1[3],gain=x1[3]/x0[3],causal_margin=R0-2,
   central_crunch_margin=R0-I,ingoing_r_comoving_limit=2-I,affine_E_to_crunch=1/(1+p),F_after=float(np.exp(2*basic(8)[4])))
 return out,basic
def main():
 cases=[]; cache={}
 for p,R0,R1,R2,d in [(.06,2.1,2.8,3.5,.02),(.06,2.4,3.1,3.9,.025),(.075,2.1,2.8,3.5,.02)]:
  for n in (32,64,128):
   row,t=full(p,R0,R1,R2,d,n); cases.append(row)
  assert abs(cases[-1]['ADM']-cases[-2]['ADM'])<1e-10
  b,f=control(p,.55,R0);cache[(p,R0)]=(b,f,t)
  print(row,b)
 fig,ax=plt.subplots(1,2,figsize=(7.7,2.45),layout='constrained')
 b,f,(r,m,A,U)=cache[(.06,2.1)]
 ax[0].plot(r,1-U,label='2M/r');ax[0].plot(r,1-A,':',label='2m3/r');ax[0].set(xlabel='Initial areal radius r',ylabel='Compactness')
 ax[0].legend(fontsize=7)
 s=np.linspace(0,8,200);T=np.array([f(j) for j in s]);ax[1].plot(s,T[:,3]);ax[1].axvspan(b['on'],b['off'],alpha=.18,color='tab:green',label='both null signs positive')
 ax[1].set(xlabel='Core log clock',ylabel='Physical radius on matched ray');ax[1].legend(fontsize=7)
 fig.savefig('compact.png',dpi=185)
 with open('result.json','w') as z:json.dump(dict(initial=cases,optics=[v[0] for v in cache.values()]),z,indent=2);z.write('\n')
if __name__=='__main__':main()
