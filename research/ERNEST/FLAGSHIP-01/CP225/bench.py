import numpy as np,json,argparse
from scipy.special import ive,kve
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
def nodes(n,a,b):
 x,w=leggauss(n)
 return (a+b)/2+(b-a)*x/2,w*(b-a)/2
def solution(k,L,m,omega,x,y):
 z=omega
 nu=k-.5
 le=ive(nu+1,z)/ive(nu,z)
 ri=kve(nu+1,z*L)/kve(nu,z*L)
 w=np.hypot(m,z)
 def plus(d,l):
  t=np.tanh(w*d)
  return (z*t/w+(1-m*t/w)*l)/(1+m*t/w+z*t*l/w)
 lx,ly=plus(x-1,le),plus(y-1,le)
 t=np.tanh(w*(L-y))
 ry=(z*t/w+(1+m*t/w)*ri)/(1-m*t/w+z*t*ri/w)
 d=y-x; a=w*d; t=np.tanh(a)
 # Exact ratio of the regular left G at x to its value at y.
 ratio=2*np.exp(-a)/(1+np.exp(-2*a))/(1+(m+z*lx)*t/w)
 G=ratio/(z*(ly+ry))
 B=ratio*lx*ry/(z*(ly+ry))
 return G,B
def run(length,k,eps,n,N,cmax,control=False):
 m=eps if control else eps/length
 x,wx=nodes(n,3.,4.);t,wt=nodes(n,0.,1.)
 x=x[:,None];y=x+(4.-x)*t[None,:]
 J=2*wx[:,None]*wt[None,:]*(4.-x)
 def F(z):
  g,b=solution(k,length,m,z,x,y)
  return np.array([np.sum(J*g),np.sum(J*b)])
 # Split at ζ=1/L, then integrate in log-frequency up to verified cutoff.
 lo,wl=nodes(N,0.,1/length)
 q,wq=nodes(N,np.log(1/length),np.log(cmax))
 Z0=np.stack([F(z) for z in lo])
 Z1=np.stack([F(z)*z for z in np.exp(q)])
 vals=(wl@Z0+wq@Z1)*2/np.pi
 # Independent k=1 zero-height diagonal formula, exact ratio control.
 diag=None
 if k==1:
  z=1e-2;x0=3.5
  l0=1/np.tanh(z)-1/z;r0=1+1/(z*length)
  t0=np.tanh(z*(x0-1));t1=np.tanh(z*(length-x0))
  exact=1/(z*((l0+t0)/(1+l0*t0)+(r0+t1)/(1+r0*t1)))
  obs=solution(k,length,0.,z,x0,x0)[0]
  diag=float(abs(exact-obs)/exact)
 return dict(L=length,k=k,epsilon=eps,m=m,control=control,G=float(vals[0]),B=float(vals[1]),tail_form_bound=2/(np.pi*cmax),closed_k1_diag_relative_error=diag)
def bump(x):
 t=np.asarray(x); q=np.clip(t,1.e-20,1-1.e-15)
 v=np.exp(4-1/(q*(1-q)))
 c1=v*(1-2*q)/(q*q*(1-q)**2)
 c2=v*((1-2*q)**2/(q**4*(1-q)**4)-2/(q**2*(1-q)**2)-2*(1-2*q)**2/(q**3*(1-q)**3))
 return tuple(np.where((t>0)&(t<1),h,0.) for h in (v,c1,c2))
def born(n):
 x,w=nodes(n,0.,1.)
 T=.05; t,u=nodes(n,0.,T)
 c,h,dh=bump(x)
 # Free line test g=H_∞(χ',0)=(0,-χ''). Translation solution of
 # i d_t ψ=J d_x ψ: lower component is the average of the two translations.
 hv=-.5*(bump(x[:,None]+t)[2]+bump(x[:,None]-t)[2])
 coeff=float(w@(c[:,None]*hv)@(u*bump(t/T)[0]))
 at0=float(w@(h*h))
 return dict(T=T,linear_signed_coefficient=coeff,t0_signed_coefficient=at0)
def main():
 p=argparse.ArgumentParser();p.add_argument('--level',type=int,default=2);a=p.parse_args()
 n,N,c=[(24,66,64.),(36,94,64.),(52,144,64.)][a.level]
 Ls=[16,64,256,1024,4096,16384,65536,262144]
 R={}
 for k,eps,iscontrol in [(1,.3,False),(2,.3,False),(4,.3,False),(1,1.,False),(1,.03,False),(1,.2,True)]:
  z=[run(L,k,eps,n,N,c,iscontrol) for L in Ls]
  s=float(np.polyfit(np.log(Ls[-4:]),[a['G'] for a in z[-4:]],1)[0])
  R[f'{k}_{eps}_{iscontrol}']=dict(rows=z,slope=s)
 print(json.dumps(dict(level=a.level,n=n,N=N,cutoff=c,series=R,born=born(N),expected_slope=2/np.pi),indent=2))
if __name__=='__main__':main()
