import argparse,json
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
def u(y,d):
 y=np.asarray(y);j=np.minimum(y,1.)
 intern=(3-j*j)/2 if d==0 else (15-10*j*j+3*j**4)/8
 return np.where(y<=1,intern,1/np.maximum(y,1.))
def mode(a,y,k,q,d,n,tail=32,ytiny=1e-9):
 q=np.atleast_1d(q)
 # Cell transfer in log isotropic radius: diagonal ±k, off-diagonal q*y*(a+u)^2.
 def step(m,ds,v,flip):
  c=q*m*(a+u(m,d))**2
  w=np.hypot(k,c)
  t=np.tanh(w*ds)/w
  b=c*t;h=flip*k*t
  return (b+(1-h)*v)/((1+h)+b*v)
 left=np.log(ytiny);end=np.log(y)
 dl=(end-left)/n;ell=np.zeros_like(q)
 for i in range(n):ell=step(np.exp(left+(i+.5)*dl),dl,ell,1)
 yr=np.maximum(5.,tail/(q*a*a));dr=(np.log(yr)-end)/n;r=np.ones_like(q)
 for i in range(n):r=step(np.exp(end+(n-i-.5)*dr),dr,r,-1)
 return ell,r
def zero(a,y,k,d):
 geom=lambda z:(a+u(z,d))**2
 low=y**(-2*k)*quad(lambda z:z**(2*k)*geom(z),0,y,epsabs=1e-14)[0]
 high=y**(2*k)*(quad(lambda z:z**(-2*k)*geom(z),y,1,epsabs=1e-14)[0]
                    +a*a/(2*k-1)+2*a/(2*k)+1/(2*k+1))
 return np.array([high,low])
def nodes(n,a,b):
 q,w=leggauss(n)
 return (a+b)/2+(b-a)*q/2,w*(b-a)/2
def run(a,y,k,d,n,N,tail):
 q,w=nodes(N,0,1);s,z=nodes(N,0,np.log(1/a));Q=np.exp(s)
 alls=np.r_[q,Q,1e-6]
 ell,r=mode(a,y,k,alls,d,n,tail)
 G=1/(ell+r);B=G*ell*r
 m=np.stack([G,B],axis=1)
 M=(2/np.pi)*(w@(m[:N]/q[:,None])+z@m[N:2*N])
 zero0=zero(a,y,k,d)
 zeron=m[-1]/alls[-1]
 dmax=3/(4*np.pi*(a+1)**3) if d==0 else 15/(8*np.pi*(a+1)**3)
 optical_mid=float(quad(lambda x:(a+u(x,d))**2,y,1)[0]/a)
 # Fastest inward causal curve is the ingoing radial null ray.
 # T(R0->R) exact antiderivative a+2log(a)-1/a in M=1.
 t_surface_to_a1=float((1-a)-2*np.log(a)+(1/a-1))
 return dict(a=a,L=1/a,k=k,y=y,profile=d,G=float(M[0]),B=float(M[1]),
   zero_GB_scaled=zero0.tolist(),zero_relative_error=float(max(abs(zeron/zero0-1))),
   intermediate_l_r=[float(ell[-2]),float(r[-2])],internal_travel_to_surface=optical_mid,
   exterior_null_travel_to_R2M=t_surface_to_a1,
   max_surface_speed=(a/(1+a))**2,
   density_bound=float(dmax))
def main():
 p=argparse.ArgumentParser();p.add_argument('--level',type=int,default=2);L=p.parse_args().level
 n,N,tail=[(320,40,20.),(640,56,32.),(1280,80,48.)][L]
 A=[2.**(-q) for q in [3,5,7,9,11,13,15,17]]
 ans={}
 for d,k,y in [(0,1,.5),(0,2,.5),(0,4,.5),(1,1,.5),(1,2,.25),(1,1,.7)]:
  r=[run(a,y,k,d,n,N,tail) for a in A]
  slopes=[float(np.polyfit(np.log(1/np.array(A[-4:])),[b[c] for b in r[-4:]],1)[0]) for c in ('G','B')]
  ans[f'{d}_{k}_{y}']=dict(rows=r,slopes=slopes)
 print(json.dumps(dict(level=L,n=n,N=N,tail=tail,data=ans,expected=1/np.pi),indent=2))
if __name__=='__main__':main()
