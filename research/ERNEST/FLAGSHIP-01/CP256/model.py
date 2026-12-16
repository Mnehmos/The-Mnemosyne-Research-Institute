import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_legendre
W0=[.6,.8,1.,1.5,2.3,3.5,5.,8.]
C0=[4.8,-21.28,29.44,-26.47,29.65,-27.64,11.16,16.09]
def S(a,b):
 u=a[...,None].conj()*b[...,None,:]
 return ((u+u.swapaxes(-1,-2))/2)
def wm(r,t,W):
 r,t=np.broadcast_arrays(np.asarray(r),np.asarray(t))
 return r[...,None],W+1j*t[...,None]
def tensor(r,t,W):
 r,z=wm(r,t,W);g=r*r+z*z
 a=2*r*z/g**2;b=2*r*r/g**2
 ar=2*z/g**2-8*r*r*z/g**3;br=4*r/g**2-8*r**3/g**3
 M=(S(a,br)-S(b,ar)).real
 Y=S(a,b).real/r[...,None]; K=-(S(a,ar)+S(b,br)).imag; r2=(r*r)[...,None]
 return 4*(M+2*Y)/r2, 4*M/r2,4*Y/r2,4*K/r2
def beam(l,y,W):
 r=l*(1-np.asarray(y));t=l*np.asarray(y);r,t=wm(r,t,W)
 # wm adds W only to second parameter; reconstruct the argument .
 z=t+1j*r;h=t-1j*r
 U=1/(z*h**2); V=U/h
 return 64*S(U,V).real
def integral(l,y,W,N=180):
 v,x=roots_legendre(N); q=(v+1)*y/2
 return l*l*y/2*np.einsum('k,k,kij->ij',x,1-q,beam(l,q,W))
def energy(W):return 6/(W[:,None]+W)**4
def whitening(W):
 s,V=eigh(energy(W));return V/np.sqrt(s),s
def radial_launch(r,W):
 r=np.asarray(r)
 x=r[...,None]**2
 j=1/(x+W**2)**2;h=W*j; jp=-2/(x+W**2)**3;hp=W*jp
 H=S(h,j).real; Q=H+x[...,None]*(S(h,jp)-S(j,hp)).real
 return 16*H,64*Q
def eqpt(x,y,a,b):
 return np.max(np.abs(x-y))/max(np.max(abs(a)),np.max(abs(b)),1e-100)
def mass_proxy(R,W,N=160):
 v,g=roots_legendre(N);r=R/2*(v+1);M=tensor(r,np.zeros(len(r)),W)[0]
 # 2M(R)/(R*16pi^2): normalized by E/(16pi^2).
 return np.einsum('k,k,kij->ij',g,r*r,M)/(4*np.pi)
