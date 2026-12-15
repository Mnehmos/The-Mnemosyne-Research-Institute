"""Finite-boundary two-channel control of the exact forbidden-interval convexity."""
import json, numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.optimize import brentq
from scipy.special import lambertw
x0=3-2*np.log(2.)
omega=1/np.sqrt(27.)
def data(x):
 u=lambertw(np.exp(.5*x-1)).real
 r=2*(1+u);return r,np.sqrt(u/(1+u))/r
def test(k,rho,n,bounds,tol):
 E=k*omega-rho
 assert E>0
 v=lambda x:k*data(x)[1]
 turns=(brentq(lambda x:v(x)-E,bounds[0],x0,xtol=1e-13),brentq(lambda x:v(x)-E,x0,bounds[1],xtol=1e-13))
 x=np.linspace(*turns,n)
 def ode(x,z):
  a,b=z
  p=v(x)
  return 1j*np.array([E*a-p*b,p*a-E*b])
 sol=[]
 for edge,sgn,far in [(bounds[0],-1,turns[1]),(bounds[1],1,turns[0])]:
  r,w=data(edge);w*=k; vp=w*(3-r)/r**2
  p=np.sqrt(E**2-w**2); A=E*vp/(4*p**3);theta=np.arctanh(w/E)/2
  a,b=(1.,1j*A) if sgn==1 else (-1j*A,1.)
  c,s=np.cosh(theta),np.sinh(theta)
  u=np.array([c*a+s*b,s*a+c*b])
  u/=np.sqrt(abs(abs(u[0])**2-abs(u[1])**2))
  S=solve_ivp(ode,(edge,far),u,method='DOP853',rtol=tol,atol=tol*.03,
        max_step=.6/max(E,k*omega),dense_output=True)
  assert S.success
  sol.append(S.sol(x))
 L,R=sol
 z=L[0]*R[1]-L[1]*R[0]
 W=z[len(x)//2];T=-1/W
 raw=max(np.max(abs(abs(L[0])**2-abs(L[1])**2+1)),
    np.max(abs(abs(R[0])**2-abs(R[1])**2-1)))
 ell=k**(-.5)*rho**(-1/6)
 A=np.stack([(L[0]+L[1])*T,(R[0]+R[1])*T])/np.sqrt(2)
 B=np.stack([(L[0]-L[1])*T,(R[0]-R[1])*T])/np.sqrt(2)
 vv=v(x); s=cumulative_trapezoid(E+vv,x,initial=0);t=cumulative_trapezoid(vv-E,x,initial=0)
 def control(P,z,scale):
  y=abs(P)**2
  chord=y[:,[0]]+(y[:,[-1]]-y[:,[0]])*z[None,:]/z[-1]
  return dict(amp_scaled=float(np.sqrt(y.max())/scale),relative_chord_overshoot=float(max(0.,(y-chord).max())/max(1e-300,float(y.max()))),
     endpoint_envelope=float(np.sqrt(y[:,[0,-1]].max())/scale))
 L0,R0=L[:,len(x)//2],R[:,len(x)//2]
 Wlr=lambda a,b:a[0]*b[1]-a[1]*b[0]
 rr=-Wlr(L0,np.conjugate(R0[::-1]))/W
 rl=Wlr(R0,np.conjugate(L0[::-1]))/W
 U=np.stack([L,R])*T
 f=np.abs(U[:,0])**2-np.abs(U[:,1])**2
 t2=abs(T)**2
 flux=max(abs(abs(rr)**2+t2-1),abs(abs(rl)**2+t2-1),np.max(abs(f-np.array([-t2,t2])[:,None])))
 return dict(k=k,rho=float(rho),E=float(E),ell=float(ell),turns=list(turns),T2=float(t2),
    A=control(A,s,np.sqrt(k*ell)), B=control(B,t,1/np.sqrt(k*ell)),flux=float(flux),
    relative_wronskian=float(np.max(abs(z/W-1))), raw_unscaled_flux_residual=float(raw))
def main():
 out=[]
 for k in (20,40,80,160):
  for rho in (.65,1.25,.55*k**(2/7),1.10*k**(2/7)):
   a=test(k,rho,501,(-26.,34.),2e-10)
   b=test(k,rho,1001,(-34.,45.),1.5e-12)
   diff=max(abs(a[z]['amp_scaled']-b[z]['amp_scaled']) for z in ['A','B'])
   assert b['flux']<4e-7 and b['relative_wronskian']<4e-7 and max(b[z]['relative_chord_overshoot'] for z in ['A','B'])<4e-7 and diff<5e-4,(k,rho,b,diff)
   out.append(dict(coarse=a,fine=b,refine_scaled_envelope=diff))
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
