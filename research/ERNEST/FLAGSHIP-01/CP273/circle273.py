"""Finite truncation replay; root with FFT, independent direct Fourier and holdout."""
from pathlib import Path
import numpy as np
import json
from scipy.optimize import root
D=Path(__file__).resolve().parent
E=lambda p:np.hypot(1,p)
def spin(p):return np.array([np.ones_like(p),(1-1j*p)/E(p)]).T/np.sqrt(2)
def overlap(p):
 return np.vdot(spin(1),spin(p))
def side(n,j):return j/((E(1)+E(1+j*n))*overlap(1+j*n))
G=float(E(1))
W=lambda n:sum(abs(side(n,j))**2*(E(1+j*n)-G) for j in (-1,1))
d1,d2=W(1),W(2);a0=np.sqrt(-d1/d2)
assert -.019958<d1<-.019957 and .088113<d2<.088115
B=lambda p:np.vdot(spin(1),spin(p)[::-1])
dB0=float(2*np.real(sum(side(1,j)*B(1+j) for j in (-1,1))))
assert -.504<dB0<-.503
def fit(N,ep):
 P=np.arange(-1,N+1); Q=E(P); S=spin(P);xc=np.arange(256)*2*np.pi/256
 X=np.exp(1j*xc[:,None]*P[None]); SX=X[:,:,None]*S[None,:,:];H=SX*Q[None,:,None]
 def build(u):
  c=np.zeros(len(P),complex); alpha=u[-1]
  c[0]=ep*alpha*side(2,-1); c[1]=ep*side(1,-1)
  c[3:]=ep*(u[:N-1]+1j*u[N-1:2*(N-1)])
  q=1-np.vdot(c,c).real
  if q<=0: raise ValueError('invalid normalization')
  c[2]=np.sqrt(q)
  return c
 def res(u):
  c=build(u); w=np.einsum('xpc,p->xc',SX,c); h=np.einsum('xpc,p->xc',H,c)
  rho=np.sum(np.conj(w)*h,axis=1).real; f=np.fft.fft(rho)[1:N]/(len(xc)*ep)
  return np.r_[f.real,f.imag,np.sum((Q-G)*np.abs(c/ep)**2)]
 u=np.zeros(2*N-1);u[0]=side(1,+1).real;u[N-1]=side(1,+1).imag
 u[1]=a0*side(2,+1).real;u[N]=a0*side(2,+1).imag;u[-1]=a0
 F=root(res,u,method='hybr',tol=2e-12)
 residual=float(np.max(np.abs(res(F.x))))
 assert residual<2e-11,(N,ep,F.message,residual)
 c=build(F.x)
 K=(Q[:,None]+Q[None,:])/2*(S.conj()@S.T)
 Z=np.multiply(np.conj(c[:,None])*c[None,:],K)
 coeff=np.array([np.trace(Z,offset=k) for k in range(len(P))]); coeff[0]-=G
 x=(np.arange(8192)+.381966)*np.pi/4096
 U=np.exp(1j*x[:,None]*P)*c
 psi=U@S; h=(U*Q)@S
 err=np.max(np.abs(np.sum(psi.conj()*h,axis=1).real-G))
 numerr=abs(np.mean(np.sum(abs(psi)**2,axis=1))-1)
 j0=2*np.real(np.conj((c@S)[0])*(c@S)[1]);base=1/G
 H1=np.trace(np.multiply(np.conj(c[:,None])*c[None,:],S.conj()@S[:,::-1].T),offset=1)
 du=np.sum(abs(psi)**2,axis=1)
 assert abs(err - np.max(abs(coeff[0]+2*np.real(np.sum(coeff[1:]*np.exp(1j*x[:,None]*np.arange(1,len(P))[None,:]),axis=1)))))<2e-13
 return dict(mode_max=N,eps=ep,alpha=float(F.x[-1]),root_residual=residual,held_dense_density_error=float(err),held_dense_number_error=float(numerr),fitted_fourier_error=float(max(abs(coeff[1:N]))),omitted_fourier_amplitude=float(max(abs(coeff[N:]))),top_fourier_amplitude=float(abs(coeff[-1])),pressure_at_zero=float(j0-base),pressure_first_fourier=[float(H1.real),float(H1.imag)],local_number_delta=float(np.max(abs(du-1))),high_modes=[[int(k),float(abs(z))] for k,z in zip(P,c) if k>=4],ground_weight=float(abs(c[1])**2),above_parent_weight=float(np.sum(abs(c[Q>G])**2)),number_fourier_mean=float(np.vdot(c,c).real))
rows=[]
for ep in (.05,-.05,.1,.2,.4):
 for n in (4,8,12,20,28,36):rows.append(fit(n,ep))
for ep in (.05,-.05,.1,.2,.4):
 a=[r for r in rows if r['eps']==ep]
 assert a[-1]['held_dense_density_error']<1e-11
 assert a[0]['omitted_fourier_amplitude']>1e-7
 assert a[-1]['omitted_fourier_amplitude']<a[0]['omitted_fourier_amplitude']/1e4
 assert a[-1]['held_dense_number_error']<1e-13
 assert abs(a[-1]['pressure_at_zero'])>.01
 print(ep,[(r['mode_max'],r['held_dense_density_error'],r['omitted_fourier_amplitude']) for r in a],a[-1]['alpha'],a[-1]['pressure_at_zero'])
(D/'circle273.json').write_text(json.dumps(dict(energy_base=G,delta1=d1,delta2=d2,alpha0=float(a0),pressure_derivative=dB0,cases=rows),indent=2,sort_keys=True)+'\n')
