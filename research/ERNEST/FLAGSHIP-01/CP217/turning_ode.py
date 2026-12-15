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
 # Normalize before squared-current subtraction to avoid overflow.
 def raw_scaled(U,expectation):
  h=np.maximum(1.,np.max(abs(U),axis=0))
  Z=U/h[None,:]
  return np.max(abs(abs(Z[0])**2-abs(Z[1])**2-expectation/h/h))
 raw=max(raw_scaled(L,-1.),raw_scaled(R,1.))
 ell=k**(-.5)*rho**(-1/6)
 A=np.stack([(L[0]+L[1])*T,(R[0]+R[1])*T])/np.sqrt(2)
 B=np.stack([(L[0]-L[1])*T,(R[0]-R[1])*T])/np.sqrt(2)
 vv=v(x); s=cumulative_trapezoid(E+vv,x,initial=0);t=cumulative_trapezoid(vv-E,x,initial=0)
 gam=.8
 i,j=np.searchsorted(x,[turns[0]+.15*(turns[1]-turns[0]),turns[0]+.85*(turns[1]-turns[0])])
 xi=x[i:j+1];vv1=vv[i:j+1];r1=data(xi)[0]
 kap=np.sqrt(vv1**2-E**2)
 I=cumulative_trapezoid(kap,xi,initial=0.)
 vprime=vv1*(3-r1)/r1**2
 deriv=float(np.max(E*abs(vprime)/kap**3))
 margin=1-gam**2-gam*deriv
 def control(P,z,scale):
  y=abs(P)**2
  chord=y[:,[0]]+(y[:,[-1]]-y[:,[0]])*z[None,:]/z[-1]
  m=abs(P[:,i:j+1])/scale
  # Independent amplitude coefficients at the left and right endpoint.
  envelope=m[:,[0]]*np.exp(-gam*I)+m[:,[-1]]*np.exp(-gam*(I[-1]-I))
  norm=np.max(m,axis=1)[:,None]
  quotient=np.max(np.divide(m,envelope,out=np.zeros_like(m),where=envelope>0))
  mid=m[:,len(I)//2]; midE=envelope[:,len(I)//2]
  return dict(amp_scaled=float(np.sqrt(y.max())/scale),relative_chord_overshoot=float(max(0.,(y-chord).max())/max(1e-300,float(y.max()))),
     endpoint_envelope=float(np.sqrt(y[:,[0,-1]].max())/scale), max_action_ratio=float(quotient),
     center_relative_to_truncated_end=float(np.max(mid/norm[:,0])),
     center_relative_envelope=float(np.max(midE/norm[:,0])),
     L1_envelope_scaled=float(np.max(np.trapezoid(abs(P)/scale,x,axis=1))/ell))
 L0,R0=L[:,len(x)//2],R[:,len(x)//2]
 Wlr=lambda a,b:a[0]*b[1]-a[1]*b[0]
 rr=-Wlr(L0,np.conjugate(R0[::-1]))/W
 rl=Wlr(R0,np.conjugate(L0[::-1]))/W
 U=np.stack([L,R])*T
 f=np.abs(U[:,0])**2-np.abs(U[:,1])**2
 t2=abs(T)**2
 flux=max(abs(abs(rr)**2+t2-1),abs(abs(rl)**2+t2-1),np.max(abs(f-np.array([-t2,t2])[:,None])))
 return dict(k=k,rho=float(rho),E=float(E),ell=float(ell),turns=list(turns),T2=float(t2),log10_T2=float(-2*np.log10(abs(W))),
    A=control(A,s,np.sqrt(k*ell)), B=control(B,t,1/np.sqrt(k*ell)),flux=float(flux),
    derivative_ratio=deriv,marginal_core=margin,truncated_action=float(I[-1]), gamma=gam,
    relative_wronskian=float(np.max(abs(z/W-1))), raw_dynamic_scaled_flux_residual=float(raw))
def main():
 out=[]
 for k in (192,384,768):
  for rho in (.016*k,.032*k):
   a=test(k,rho,801,(-26.,34.),8e-11)
   b=test(k,rho,1601,(-34.,45.),1.2e-12)
   diff=max(abs(a[z]['amp_scaled']-b[z]['amp_scaled']) for z in ['A','B'])
   qualified=b['marginal_core']>0
   err=max(b[z]['max_action_ratio'] for z in ['A','B'])
   assert b['flux']<4e-7 and b['relative_wronskian']<4e-7 and (not qualified or err<=1.00001) and diff<6e-4,(k,rho,b,diff)
   out.append(dict(coarse=a,fine=b,refine_scaled_envelope=diff,qualified=qualified))
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
