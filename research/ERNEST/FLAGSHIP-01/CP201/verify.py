"""Check CP201 joint negative stress of one spectrum in the limiting kernels."""
import json,numpy as np
from scipy.special import roots_legendre
from scipy.linalg import null_space,eigh
from scipy.integrate import simpson,quad

def rule(n,lo,hi):
 x,w=roots_legendre(n)
 return (hi+lo)/2+(hi-lo)*x/2,(hi-lo)*w/2

def run(D,n,power=5,N=42):
 # Disjoint real C^4 compact polynomial bumps; dense numerical space only.
 h=D/N; c=(np.arange(N)+.5)*h
 z,w=rule(n,-.47*h,.47*h)
 b=(1-(z/(.47*h))**2)**power
 b/=np.sqrt(w@b**2)
 x=c[:,None]+z
 M=np.eye(N,dtype=complex)/2
 for i in range(N):
  for j in range(i):
   v=(w*b) @ (1/np.tanh((x[i,:,None]-x[j,None,:])/2)) @ (w*b)
   M[i,j]=-1j*v/(4*np.pi); M[j,i]=M[i,j].conjugate()
 moment=np.array([np.exp(-q*x)@(w*b) for q in (1,2)])
 B=null_space(moment)
 l,V=eigh(B.T@M@B); w0=B@V[:,0]
 # Construct small outgoing-negative vector with corrected two linear moments.
 v=moment.T@np.linalg.solve(moment@moment.T,np.array([1.,-1.]))
 if l[0]>=0:
  return dict(D=D,N=N,n=n,projected_min=float(l[0]),general_min=float(np.linalg.eigvalsh(M)[0]))
 # Choose relative sign to avoid positive fast cross term, then use finite t.
 if np.real(v@M@w0)>0:w0=-w0
 t=1.35*np.sqrt((max(0.,np.real(v@M@v))+.001)/(-l[0]))
 g=v+t*w0;g/=np.linalg.norm(g)
 T=.0625;r0=4.; C=1/(np.sqrt(2)*np.pi)
 # Evaluate actual slow-limit product without dropping the weak phase at finite lambda.
 def slow(scale):
  tau,f=rule(40,-T,0);r=r0+tau
  a=np.exp(-x)/(2*scale)
  ph=np.exp(1j*(1/r[:,None,None]-1/r0)*a)
  bq=np.sqrt(2)*np.sum(ph*a*(g[:,None]*b*w),axis=(1,2))
  ba=np.sqrt(2)*np.sum(ph*a*a*(g[:,None]*b*w),axis=(1,2))
  return float(C*C/4*(f@((bq.conj()*ba).real/r**6)))
 energies=float(np.sum(abs(g)**2*(np.exp(-x)@(w*b*b)))) # norm of F in L2 du
 return dict(D=D,N=N,n=n,projected_min=float(l[0]),general_min=float(np.linalg.eigvalsh(M)[0]),
    in_fraction=float(np.real(g.conj()@M@g)),leak_moments=float(np.max(abs(moment@w0))),
    m=(moment@g).real.tolist(),norm_F_squared=energies,outgoing=[dict(scale=s,raw=slow(s),unit_particle=slow(s)*s/energies,unit_scale2=slow(s)*s**3/energies) for s in [1,2,8]],
    real_control=float(np.real(v@M@v)/np.dot(v,v)),g_real=g.real.tolist(),g_imag=g.imag.tolist())

def direct_control():
 # Reconstruct the historical two-band sharp coefficient in the time domain.
 E0=2.625
 def mode(s,c):
  v=np.sinc(s/np.pi)
  d=(s*np.cos(s)-np.sin(s))/s**2 if s else 0.
  phase=np.exp(-2j*c*s)
  return phase*v,phase*(2*c*v+1j*d)
 def q(s):
  U,A=mode(s,1.5);V,B=mode(s,4.5)
  return float(np.real(np.conj(U+.5j*V)*(A+.5j*B))/(2*np.pi*E0))
 z,w=rule(64,1,2);y,v=rule(64,4,5)
 expected=.5-float(w@((z[:,None]+y)/(y-z[:,None]))@v)/(4*np.pi*E0)
 approx=.5+sum(quad(lambda t:.5*(q(-t)-q(t)),j,j+1,epsabs=2e-12)[0] for j in range(500))
 assert abs(approx-expected)<2e-6
 return dict(kernel=expected,time_cap_500=approx)

def main():
 rows=[run(D,n) for D in (8.,12.,16.,20.,28.,40.) for n in (16,28)]
 good=[v for v in rows if 'in_fraction' in v]
 for r in good:
  assert r['in_fraction']<0 and r['outgoing'][-1]['raw']<0 and r['leak_moments']<1e-12
  assert abs(r['real_control']-.5)<1e-12
 assert good
 q=next(r for r in good if r['n']==28)
 print(json.dumps(dict(rows=rows,control_two_band=direct_control(),first_negative_D=q['D']),indent=2))
if __name__=='__main__':main()
