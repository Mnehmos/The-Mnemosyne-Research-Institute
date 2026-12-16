"""CP234, CP232 family: analytic onset checked against full CP233 evolution."""
from pathlib import Path
import json
import numpy as np
from mpmath import iv
from scipy.integrate import quad, solve_ivp, simpson
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from prior233 import rhs, step, bump, G, g0
iv.dps=33
def y(r):return .75*bump(r)**2
def w(r):
 a=y(r);return a*(1-a)
def D(r):return (r-1)*(2-r)
def yp(r):return y(r)*2*(3-2*r)/D(r)**2
def wp(r):return yp(r)*(1-2*y(r))
def I(r):return quad(w,1,r,epsabs=2e-13,epsrel=2e-13,limit=170)[0]
def froot(r):return r*w(r)-I(r)
R=brentq(froot,1.65,1.99,xtol=1e-15)
Y=float(y(R));W=float(w(R));AMPL=16*W/3
ALPHA=-wp(R)/(2*R*W)
c=(1-2*Y)/(2*R*(1-Y))
B=.5*(3+np.sqrt(1-8/(8+np.log(1.5))))
GL, GW=np.polynomial.legendre.leggauss(20)
def Gfun(r,eps):
 r=np.asarray(r); a=r-R
 avg=np.sum((W-w(R+a[...,None]*(GL+1)/2))*GW,axis=-1)/2
 return eps+(1-eps)*a*avg/(r*W)
def trapdistance(eps,lr):
 return quad(lambda r:1/np.sqrt(Gfun(r,eps)),*lr,epsabs=5e-11,epsrel=5e-11,limit=150)[0]
def exp_range(a):
 return iv.mpf(3)/4*iv.exp(8-2/a)
def y_range(r):
 return exp_range(iv.mpf(1)/4-(r-iv.mpf(3)/2)**2)
def w_range(r):
 return iv.mpf(1)/4-(y_range(r)-iv.mpf(1)/2)**2
def iv_pair(a):
 return [float(a.a),float(a.b)] # only after sign tests, for display
def i_certificate(N=16384):
 def certify(q):
  R0=iv.mpf(q); dh=(R0-1)/N; b=1+dh
  # W initially increases from zero and stays safely below .25 on this cell.
  val=w_range(b)
  amp=dh*iv.mpf([0,val.b])
  assert y_range(b)<iv.mpf('.5')
  for j in range(1,N):
   aa=1+j*dh;bb=aa+dh
   amp+=dh*w_range(iv.mpf([aa.a,bb.b]))
  return R0*w_range(R0)-amp
 qlo=certify('1.74595'); qhi=certify('1.74600')
 assert qlo>0 and qhi<0
 r=iv.mpf(['1.74595','1.74600'])
 yr=y_range(r); wr=w_range(r)
 wpr=(1-2*yr)*yr*2*(3-2*r)/(iv.mpf(1)/4-(r-iv.mpf(3)/2)**2)**2
 c_iv=(1-2*yr)/(2*r*(1-yr)); aiv=-wpr/(2*r*wr)
 assert aiv>0 and yr<iv.mpf('.5') and c_iv>0
 return dict(cells=N,root=[1.74595,1.746],q_sign_endpoint_bounds=[iv_pair(qlo),iv_pair(qhi)],
  alpha=iv_pair(aiv),c=iv_pair(c_iv),y=iv_pair(yr))
def init(x,eps):
 mid=len(x)//2;assert x[mid]==0.0
 def ode(s,H):
  f=Gfun(H[0],eps)
  assert f>0
  return [np.sqrt(f)]
 l=solve_ivp(ode,(0,x[0]),(R,),t_eval=x[:mid+1][::-1],rtol=2e-13,atol=2e-14,max_step=.008)
 r=solve_ivp(ode,(0,x[-1]),(R,),t_eval=x[mid:],rtol=2e-13,atol=2e-14,max_step=.008)
 rad=np.r_[l.y[0][::-1][:-1],r.y[0]]
 th=np.arctan(np.sqrt((1-eps)/AMPL))
 A=np.sqrt(rad*np.sin(th)*y(rad)/(8*abs(g0)*np.cos(th)**2))
 h=np.zeros((8,len(x)),complex);h[0]=rad
 h[4]=h[6]=A;h[5]=A*np.exp(1j*th);h[7]=h[5].conj()
 return h,th
def evolve(eps,dx,L=1.60):
 x=(np.arange(round(2*L/dx)+1)-round(L/dx))*dx;j=len(x)//2
 U,th=init(x,eps); init_range=[float(U[0,0].real),float(U[0,-1].real)]
 tpred=np.sqrt(eps)/((1-eps)*c)
 n=max(48,int(np.ceil(1.36*tpred/(dx/4))));dt=1.36*tpred/n
 T=np.arange(n+1)*dt; data=[]; inbound=[]; maxH=0.; wideH=0.;iniH=0.; maxIn=0.; curve=[]
 for i,t in enumerate(T):
  assert 2*t+.09<x[-1]
  H,a=rhs(U,dx,g0,True)
  rad,s,p,v,rx,sx,px,rxx,rho,pr,pt,flux,_,_=a
  E=np.exp(2*s)
  tp=rho+pr+2*flux; tm=rho+pr-2*flux
  hu=H[2].real+rxx-2*(v*p+sx*rx)+4*np.pi*G*rad*E*(rho+pr)
  mo=px-sx*p-v*rx+4*np.pi*G*rad*E*flux
  basin=abs(x)<=t+.08
  wide=abs(x)<=L-t-.10
  mH=np.maximum(abs(hu+2*mo),abs(hu-2*mo))
  maxH=max(maxH,float(np.max(mH[basin])))
  wideH=max(wideH,float(np.max(mH[wide])))
  if i==0:iniH=float(np.max(mH[wide]))
  assert x[0]+t+.12<-t and t<x[-1]-t-.12
  J=CubicSpline(x,np.array([(p+rx)/E,(p-rx)/E]),axis=1)
  maxIn=max(maxIn,float(J(-t)[1])) if i>0 else float(J(-t)[1])
  I=CubicSpline(x,np.array([(p+rx)/E,(p-rx)/E,rad,tp,tm,rho,pr,pt,flux,E]),axis=1)
  row=I(t); inner=I(0.); data.append([float(t),*row[:5].tolist(),*inner[:2].tolist()]); inbound.append([float(t),*I(-t).tolist()])
  if i<n:U=step(U,dt,dx,g0)
  assert np.all(np.isfinite(U)) and U[0].real.min()>.36
 data=np.array(data); inbound=np.array(inbound); tt=CubicSpline(T,data[:,1])
 loc=np.flatnonzero((data[:-1,1]>0)&(data[1:,1]<=0))
 f=brentq(tt,T[loc[0]],T[loc[0]+1],xtol=5e-16) if len(loc) else None
 evals=CubicSpline(T,data[:,1:],axis=0)(f) if f is not None else None
 ct=CubicSpline(T,inbound[:,2]); ii=np.flatnonzero((inbound[:-1,2]<0)&(inbound[1:,2]>=0))
 ic=brentq(ct,T[ii[0]],T[ii[0]+1]) if len(ii) else None
 er=1e-9
 co=CubicSpline(T,inbound[:,1:],axis=0)
 ic_eval=co(ic).tolist() if ic is not None else None
 anti=(inbound[:,1]>er)&(inbound[:,2]>er)
 cauchy_distance=float(trapdistance(eps,(B,R)))
 if eps<=.001:assert not np.any(anti),(eps,dx,ic_eval)
 if eps==.01:assert np.any(anti)
 ij=np.flatnonzero((inbound[:-1,2]>0)&(inbound[1:,2]<=0))
 jc=brentq(ct,T[ij[0]],T[ij[0]+1]) if len(ij) else None
 aff=None
 if ic is not None and jc is not None:
  pfun=CubicSpline(T,inbound[:,-1]).antiderivative()
  aff=float(pfun(jc)-pfun(ic))
  if eps==.01: assert jc>ic and co(jc)[0]>0
 ai=simpson(-4*np.pi*G*inbound[:,3]*inbound[:,5],x=T)-inbound[-1,2]+inbound[0,2]
 plus0=float(data[0,1]); slope1=float(evals[1]) if evals is not None else None
 integral=simpson(-4*np.pi*G*data[:,3]*data[:,4],x=T)
 assert (slope1 is None or slope1<0) and max(data[:,2])<0
 if eps<=1e-3:assert f is not None,(eps,dx,list(data[-1]),maxH)
 assert abs(plus0-np.sqrt(eps))<5e-6
 return dict(eps=eps,dx=dx,dt=dt,theta=float(th),R_range_initial=init_range,L=L,
   c=float(c),t_pred=float(tpred),t_cross=f,ratio=float(f/tpred) if f is not None else None,
   t_cross_over_sqrt=float(f/np.sqrt(eps)) if f is not None else None,in_cross=slope1,in_scaled=float(slope1/np.sqrt(eps)) if slope1 is not None else None,
   end=data[-1].tolist(),start=data[0].tolist(),max_raytube_constraint_residual=float(maxH),wide_constraint_residual=float(wideH),wide_initial_constraint=float(iniH),max_inward_emitted_same_sphere=float(maxIn),
   affine_error=float((data[-1,1]-data[0,1])-integral),tkk_min=float(min(data[:,4])),incoming_cross=ic,incoming_cross_event=ic_eval,incoming_reconvergence=jc,affine_duration=aff,first_both_positive_sample=inbound[np.argmax(anti)].tolist() if np.any(anti) else None,incoming_end=inbound[-1].tolist(),incoming_ledger=float(ai),earliest_belt_signal_t=cauchy_distance/2,incoming_curve=inbound[::max(1,n//64)].tolist(),curve=data[::max(1,n//64)].tolist())
def cylinder_check():
 x=np.linspace(-.9,.9,181)
 U,th=init(x,1e-6)
 h=np.tile(U[:,90,None],(1,len(x)));h[0]=R
 # Exactly δ=0 homogeneous limit, contact profile at the limiting phase.
 th0=np.arctan(AMPL**-.5)
 A=np.sqrt(R*np.sin(th0)*Y/(8*abs(g0)*np.cos(th0)**2))
 h[4]=h[6]=A;h[5]=A*np.exp(1j*th0);h[7]=h[5].conj()
 d,aux=rhs(h,.01,g0,True)
 a=float(d[2,90].real)
 assert abs(a+c)<2e-10,(a,c)
 return dict(calculated_Rtt=a,predicted=-c,tau=float(aux[8][90]+aux[9][90]))
def main():
 cert=i_certificate()
 const=dict(rstar=R,y_star=Y,w_star=W,theta_star=np.arctan(AMPL**-.5),a_star=AMPL,alpha=ALPHA,
   belt=[3-B,B],c=c,limit_time_scale=1/c,one_side_log=1/(2*np.sqrt(ALPHA)),certificate=cert,cylinder=cylinder_check())
 a=[]
 for eps in [1e-2,1e-3,1e-4,1e-6,1e-8,1e-10,1e-12]:
  dist=float(trapdistance(eps,(B,R))); two=float(trapdistance(eps,(B,1.89)))
  a.append(dict(eps=eps,one_side=dist,two_side=two,log_resid=float(dist-const['one_side_log']*np.log(1/eps))))
 for z in a:print(z,flush=True)
 tests=[]
 for eps in [1e-2,1e-3,1e-4,1e-6]:
  for dx in ([.02,.01,.005,.0025] if eps==.01 else [.02,.01,.005]):
   z=evolve(eps,dx)
   tests.append(z);print({k:v for k,v in z.items() if k not in ('curve','incoming_curve')},flush=True)
 result=dict(constants=const,distances=a,evolutions=tests,boundary_control=evolve(1e-3,.005,1.20),intermediate_boundary_control=evolve(.01,.005,1.80),margin_controls=[evolve(m,.005,1.60) for m in [.008,.009,.011,.012]])
 Path('result.json').write_text(json.dumps(result,indent=1)+'\n')
if __name__=='__main__':main()
