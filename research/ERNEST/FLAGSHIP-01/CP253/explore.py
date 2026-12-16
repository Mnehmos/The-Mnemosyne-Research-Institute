import numpy as np
from scipy.integrate import simpson,cumulative_simpson
from fractions import Fraction
def fa(a,r,t):
 z=a+1j*t; d=z*z+r*r; h=2*r/d**2; hx=2/d**2-8*r*r/d**3
 return np.array([z*h,r*h,z*hx,h+r*hx])
def stress(C,r):
 a,b,ax,bx=C
 W=(np.conj(a)*bx-np.conj(b)*ax).real
 Y=(np.conj(a)*b).real/r
 F=-(np.conj(a)*ax+np.conj(b)*bx).imag
 return np.array([4*(W+2*Y)/r**2,4*W/r**2,4*Y/r**2,4*F/r**2,8*(W+Y-F)/r**2,8*(W+Y+F)/r**2])
def mixed(X,Y,r):return (stress(X+Y,r)-stress(X,r)-stress(Y,r))*.5
if __name__=='__main__':
 r=np.geomspace(.04,20.,250)[None,:]; t=np.r_[0,np.geomspace(.01,20.,280)][:,None]
 refs=fa(1,r,t);s0=stress(refs,r)
 M=(r*r+1+t*t)
 q0=64/(((r+t)**2+1)*(((r-t)**2+1)**3))
 assert np.max(abs(q0-s0[-2]))<1e-9
 choices=[]
 for b in np.r_[np.linspace(1.05,4.,36),np.linspace(4.1,12.,35)]:
  Y=fa(b,r,t)
  ss=stress(Y,r); sm=mixed(refs,Y,r)
  for c in np.r_[np.linspace(-2,2,180),-np.geomspace(2.05,100,80),np.geomspace(2.05,100,80)]:
   w=s0+2*c*sm+c*c*ss
   initial=float(np.min(np.minimum.reduce([w[0,0]+w[1,0],w[0,0]-abs(w[1,0]),w[0,0]-abs(w[2,0])])/w[0,0]))
   if initial<.005 or min(w[0,0])<=0:continue
   q=w[-2];g=w[0]>.000004*w[0].max()
   j,i=np.unravel_index(np.argmin(np.where(g,q,np.inf)),q.shape)
   if q[j,i]<0:
    E=2/(2**3)+4*c/(1+b)**3+2*c*c/(2*b)**3
    choices.append([q[j,i]/E,float(r[0,i]),float(t[j,0]),float(b),float(c),float(w[0,j,i]),initial])
 print('Count',len(choices))
 for p in sorted(choices)[:32]:print(p)
 np.save('pilot_candidates.npy',np.array(choices))
