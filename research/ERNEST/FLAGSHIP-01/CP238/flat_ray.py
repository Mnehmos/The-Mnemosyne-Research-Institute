"""Causal-prefix check of the explicit flat UV sequence, using exact FFT harmonics."""
import json,numpy as np
from pathlib import Path
from scipy.optimize import brentq
from scipy.integrate import cumulative_simpson,simpson
from prior233 import source,G
def datum(L,s,E,rho,N):
 k=np.arange(1,N+1)*np.pi/L;C=1/np.sqrt(16*np.pi*L)
 u=C*np.sin(k*s)/np.sqrt(k);v=C*(np.sin(k*s)/(k*s)-np.cos(k*s))/np.sqrt(k)
 U,V=k*u,k*v
 q,_=np.linalg.qr(np.array([U,V]).T,mode='reduced')
 a=u-q@(q.T@u);b=v-q@(q.T@v)
 x=a/np.linalg.norm(a)+b/np.linalg.norm(b);x/=np.linalg.norm(x)
 h=(u@x)*U+(v@x)*V;h/=np.linalg.norm(h)
 dd=lambda z:4*E/s**2*((u@z)*(U@z)+(v@z)*(V@z))
 fn=lambda t:dd(np.cos(t)*x+np.sin(t)*h)-rho
 eps=1e-5
 while fn(-eps)>0 or fn(eps)<0:
  eps*=2
  assert eps<.35
 th=brentq(fn,-eps,eps,xtol=1e-16)
 return k,C/np.sqrt(k)*np.sqrt(E)*(np.cos(th)*x+np.sin(th)*h)
def main():
 import sys
 s0=2.; E=19.5; dd=float(sys.argv[1]) if len(sys.argv)>1 else .12; L=36.
 out=[]
 for n in [256,1024,4096,16384,65536,262144]:
  k,c=datum(L,s0,E,dd,n)
  nfft=max(16384,8*n); dt=L/nfft
  num=int(.4/dt)+1; tt=np.arange(num)*dt; r=s0-tt
  xp=np.exp(1j*k*s0); xm=xp.conj()
  def term(h,mode):
   if mode==0:return np.full(num,h.sum(),complex)
   a=np.r_[0j,h,np.zeros(nfft-len(h)-1,complex)]
   b=np.fft.fft(a)
   return b[:num] if mode==1 else np.r_[b[0],b[-1:-num:-1]]
  def one(ch):
   def sin(h):return (term(h*xp,int(ch==1))-term(h*xm,-int(ch==-1)))/2j
   def cos(h):return (term(h*xp,int(ch==1))+term(h*xm,-int(ch==-1)))/2
   a=sin(c);b=1j*(sin(c/k)/r-cos(c));ap=cos(c*k)
   bp=1j*(sin(c*k)+cos(c)/r-sin(c/k)/r**2)
   # Independent dense check on 11 points and both propagation signs.
   t=tt[np.linspace(0,num-1,11,dtype=int)];z=s0-t;K=k[None,:]*z[:,None];phase=np.exp(-1j*ch*t[:,None]*k)
   aa=(np.sin(K)*phase)@c;bb=(1j*(np.sin(K)/K-np.cos(K))*phase)@c
   assert np.max(abs(aa-a[np.linspace(0,num-1,11,dtype=int)]))<1e-10
   assert np.max(abs(bb-b[np.linspace(0,num-1,11,dtype=int)]))<1e-10
   return [a,b],[ap,bp]
  a,ap=one(1);bc,bp=one(-1)
  h=np.zeros((8,num),complex);d=np.zeros_like(h);h[0]=r
  h[4:6]=a;h[6:8]=np.conj(bc);d[4:6]=ap;d[6:8]=np.conj(bp)
  _,rho,pr,pt,f,_,_=source(h,d,0.)
  assert abs(rho[0]-dd)<1e-7
  tau=rho+pr-2*f; y=-4*np.pi*G*r*tau
  q=cumulative_simpson(y,x=tt,initial=0)
  # The first actual opening can be shorter than a nominal FFT sample. Resolve it
  # independently with direct modes on 129 points before the first eight FFT points.
  early=np.linspace(0,4*dt,129); vals=[]
  for tau0 in early:
   x=s0-tau0; ss=np.sin(k*x);cc=np.cos(k*x)
   H=np.zeros((8,1),complex);Dh=np.zeros_like(H);H[0]=x
   for j,ch in enumerate([1,-1]):
    phase=np.exp(-1j*ch*k*tau0);p=c*phase
    v1=np.array([ss@p,1j*(ss/(k*x)-cc)@p])
    dv1=np.array([(k*cc)@p,1j*(k*ss+cc/x-ss/(k*x*x))@p])
    H[4+2*j:6+2*j,0]=v1 if ch==1 else v1.conj()
    Dh[4+2*j:6+2*j,0]=dv1 if ch==1 else dv1.conj()
   _,r0,p0,_,f0,_,_=source(H,Dh,0)
   vals.append(float(-4*np.pi*G*x*(r0+p0-2*f0)[0]))
  eq=cumulative_simpson(vals,x=early,initial=0)
  assert abs(eq[-1]-q[4])<.004
  jj=int(np.argmax(eq))
  i=np.argmax(q);w=int(.1/dt)
  j=int(.2/dt)
  assert len(q)>j
  out.append(dict(N=n,dt=dt,initial_tau=float(tau[0]),initial_rho=float(rho[0]),max_signed_gain=float(max(eq[jj],q[i])),at=float(early[jj] if eq[jj]>q[i] else tt[i]),
     signed_0p1=float(q[w]),t_01=float(tt[w]),signed_0p2=float(q[j]),t_02=float(tt[j]),terminal_signed=float(q[-1]),
     t_end=float(tt[-1])))
  print(out[-1],flush=True)
 Path(f'flat_ray_{dd}.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':main()
