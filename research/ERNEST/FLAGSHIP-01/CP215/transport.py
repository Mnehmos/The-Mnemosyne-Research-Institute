"""Independent finite-boundary transport matrices and boost-integral controls."""
import json,numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from scipy.special import lambertw
x0=3-2*np.log(2.);om=1/np.sqrt(27.)
I=np.eye(2,dtype=complex)
S1=np.array([[0.,1.],[1.,0.]],dtype=complex)
S2=np.array([[0.,-1j],[1j,0.]])
def geom(x,k):
 u=lambertw(np.exp(x*.5-1.)).real
 r=2*(1+u);f=u/(1+u);v=k*np.sqrt(f)/r;t=(3-r)/(r*r)
 return v,v*t,v*(t*t+f*(r-6)/r**3)
def ctrl(k,rho,mult,side,edge,tol):
 v=lambda x:geom(x,k)[0];E=k*om-rho
 xx=brentq(lambda x:v(x)-E,min(x0,edge),max(x0,edge),xtol=1e-12) if rho!=0 else x0
 mu=(1+rho)**(1/3);H=E+mult*mu
 def symbols(x):
  a,b,c=geom(x,k); p=np.sqrt((H-a)*(H+a)); theta=.5*np.arctanh(a/H)
  bj=-H*b/(2*p*p);u=bj/p; eta=-.5*np.arctanh(u)
  du=-(H/(2*p**3))*(c+3*a*b*b/(p*p))
  return theta,eta,u,float(.5*abs(du)/(1-u*u))
 def B(x,inv=False):
  t,e,_,_=symbols(x)
  a=np.cosh(t)*I+np.sinh(t)*S1;b=np.cosh(e)*I+np.sinh(e)*S2
  if not inv:return a@b
  return (np.cosh(e)*I-np.sinh(e)*S2)@(np.cosh(t)*I-np.sinh(t)*S1)
 def rhs(x,z):
  a,b=z.reshape(2,2);q=v(x)
  return (1j*np.array([H*a-q*b,q*a-H*b])).ravel()
 s=solve_ivp(rhs,(edge,xx),B(edge).ravel(),method='DOP853',rtol=tol,atol=.04*tol,max_step=.5/H)
 assert s.success
 T=B(xx,True)@s.y[:,-1].reshape(2,2)
 norm=float(np.linalg.norm(T,2))
 J,err=quad(lambda x:symbols(x)[3],min(xx,edge),max(xx,edge),epsabs=1e-10)
 check=float(np.linalg.norm(T.conj().T@np.diag([1.,-1.])@T-np.diag([1.,-1.])))
 assert abs(symbols(xx)[2])<.5 and norm<=np.exp(J)+4e-8 and check<1e-7,(k,rho,mult,side,norm,J,check)
 return dict(k=k,rho=float(rho),side=side,detuning_over_mu=mult,Eh=float(H),x=float(xx),norm=norm,L1=float(J),gronwall=float(np.exp(J)),quad_abs_error=float(err),jflux=check)
def main():
 out=[]
 for k in (96,192,384):
  for rho in (0.,.64*np.sqrt(k)):
   for mult in (2.,8.):
    for side in (-1,1):
     r=ctrl(k,rho,mult,side,(-24,35)[side==1],2e-10)
     q=ctrl(k,rho,mult,side,(-31,43)[side==1],3e-12)
     e=abs(r['norm']-q['norm']);assert e<5e-5,(r,q,e)
     out.append(dict(coarse=r,fine=q,norm_refine=e))
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
