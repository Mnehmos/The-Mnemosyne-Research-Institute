"""Quadrature of the independent hard-band functional in a compact neutral pulse."""
import argparse,json,numpy as np
from scipy.special import spherical_jn,factorial2
from numpy.polynomial.legendre import leggauss
def nodes(n,a,b):
 x,w=leggauss(n)
 return (b+a)/2+(b-a)*x/2,w*(b-a)/2
def bump(t):
 return np.exp(-1/(t*(1-t))+4)
def run(k,n):
 x,wx=nodes(n,1,2);t,wt=nodes(n,0,1);p,wp=nodes(n,1,1.2)
 wp=wp/np.sqrt(.2)
 px=p[:,None]*x
 Q=px*spherical_jn(k-1,px)/np.sqrt(np.pi)
 P=px*spherical_jn(k,px)/np.sqrt(np.pi)
 w0=x**k/(np.sqrt(np.pi)*factorial2(2*k-1))
 u=wx*bump(x-1)
 b=bump(t)
 temporal=lambda q:((wt*b)[:,None]*np.cos((t-.5)[:,None]*(p-q)[None,:])).sum(axis=0)
 beta=float(np.dot(wp*temporal(0),P@(u*w0)))
 V=float(np.sqrt(np.dot(wx,(bump(x-1)*w0)**2)))
 R=.5*float(np.dot(wt,b))**2*V
 lam=min(.05,beta/(4*R))
 def born_scaled(q):
  y=q*x
  a=(y*spherical_jn(k-1,y)/np.sqrt(np.pi))/q**k
  d=(y*spherical_jn(k,y)/np.sqrt(np.pi))/q**k
  return float(np.dot(wp*temporal(q),P@(u*a)+Q@(u*d)))
 logs=np.arange(4,41,4)*np.log(2.)
 z0=2.**-3
 # Positive input energy only, writing q=exp(-y) avoids very small differences.
 def dual(loglow,off):
  a,b=nodes(n*2,-np.log(z0),loglow)
  v=np.array([born_scaled(np.exp(-y)) for y in a])
  return float(np.sum(b*v*v*np.exp(2*off*a)))
 d=[]
 for y in logs:
  d.append(dict(low=float(np.exp(-y)),scaled_kernel=born_scaled(float(np.exp(-y))),
  norm_squared=[dual(y,o) for o in [-.25,0,.25]]))
 return dict(k=k,beta0=beta,exact_dyson_error_bound_coefficient=R,
             chosen_amplitude=lam,nonperturbative_beta_lower_bound=lam*beta-lam**2*R,
             slope_squared=float(np.polyfit(logs[-4:],[a['norm_squared'][1] for a in d[-4:]],1)[0]),
             zero_drive=0.,rows=d)
def main():
 q=argparse.ArgumentParser();q.add_argument('--order',type=int,default=72);a=q.parse_args()
 print(json.dumps(dict(order=a.order,series=[run(k,a.order) for k in [1,2,4]]),indent=2))
if __name__=='__main__':main()
