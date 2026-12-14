import json
from fractions import Fraction as F
import numpy as np
from scipy.fft import ifftn
from scipy.integrate import simpson
M=.75; R=.15; K=np.sqrt(1-M*M)
Emax=np.hypot(M,K+R)
Ef=Emax+R*np.sqrt(1-1/Emax**2)
vmax=np.sqrt(1-1/Ef**2)
vmin=(K-R)/np.hypot(M,K-R)
# Exact outward enclosures for the cap bound, not a random sample.
assert F(6614378,10**7)**2<F(7,16)<F(6614379,10**7)**2
Ehi=F(110496,100000)
assert F(3,4)**2+(F(6614379,10**7)+F(3,20))**2<Ehi**2
bhi=F(426,1000)
assert 1-1/Ehi**2 < bhi**2
Fhi=Ehi+F(3,20)*bhi
assert 1-1/Fhi**2<F(519,1000)**2
pl=F(6614378,10**7)-F(3,20)
assert pl**2/(pl**2+F(3,4)**2)>F(563,1000)**2
q0=np.hypot(M,.75)
qz=(.25*q0-.1875)/K
p=np.array([np.sqrt(q0*q0-1-qz*qz),0,qz])
k=np.array([0.,0.,K])
vp=p/q0; vk=k.copy()
rel=float(np.linalg.norm(vp-vk))
po=p+k; eo=q0+.25
assert abs(eo**2-po@po-1)<2e-15
rng=np.random.default_rng(172)
uu=rng.normal(size=(50000,2,3));uu*=R*rng.random((50000,2,1))**(1/3)/np.linalg.norm(uu,axis=-1,keepdims=True)
pa=k+uu[:,0];pb=-k+uu[:,1]
P=pa+pb; Eb=np.hypot(M,np.linalg.norm(pa,axis=1))+np.hypot(M,np.linalg.norm(pb,axis=1))
PP=np.linalg.norm(P,axis=1)
s=Eb**2-PP**2; ok=s>=4
Es=(Eb[ok]+PP[ok]*np.sqrt(1-4/s[ok]))/2
assert max(Es)<Ef and vmax<vmin
def energy(q,center,m):
 return np.sqrt(m*m+sum((w+j)**2 for w,j in zip(q,center)))
def packet(q,cen,m,spin):
 q2=sum(w*w for w in q); u=q2/.12**2
 amp=np.zeros_like(u)
 inside=u<1
 amp[inside]=np.exp(-1.30*u[inside]/(1-u[inside]))
 amp/=np.sqrt(np.sum(amp**2))
 E=energy(q,cen,m)
 if spin:
  z=np.sqrt((E+m)/(2*E))
  xx,yy,zz=[v+h for v,h in zip(q,cen)]
  A=[amp*z,amp*z*zz/(E+m),amp*z*(xx+1j*yy)/(E+m)]
 else:A=[amp]
 return E,A
def work(N,h,times,match_times):
 # fft envelope quadrature in x, star-centered move applied to both phases.
 q=np.meshgrid(*[np.fft.fftfreq(N)*N*h]*3,sparse=True,indexing='ij')
 Efq,Af=packet(q,p,1,True); Ek,Ak=packet(q,k,M,False)
 Em,Am=packet(q,M*p,M,False) # exactly matched group velocities
 vol=(2*np.pi/(N*h))**3
 lin=sum(c*w for c,w in zip(vp,q))
 def evolve(E,A,t):
  ph=np.exp(-1j*t*(E-E[0,0,0]-lin))
  D=sum(abs(ifftn(a*ph,norm='ortho',workers=2))**2 for a in A)
  assert abs(D.sum()-1)<4e-13
  return D
 def trace(times,E,A):
  vals=[]
  for t in times:
   f=evolve(Efq,Af,t);c=evolve(E,A,t)
   # Measurement near simulation-boundary issue checked by two momentum steps.
   vals.append(float(np.sum(f*c)/vol))
  vals=np.array(vals)
  return vals.tolist()
 return dict(split=trace(times,Ek,Ak),matched=trace(match_times,Em,Am))
t=np.arange(0.,601.,10.)
t2=np.r_[np.arange(0.,601.,25.),800.,1200.,1600.,2400.,3200.]
# Stable tails require a large periodic box; coarse .014 fails a wrap check.
coarse=work(96,.0085,t,t2)
fine=work(128,.006375,t,t2)
z,w=np.polynomial.legendre.leggauss(96)
rr=.06*(z+1)
def density(r): return np.exp(-2.60*(r/.12)**2/(1-(r/.12)**2))
Z=4*np.pi*.06*np.sum(w*rr**2*density(rr))
pabs=np.sqrt(p@p)
p2=pabs*pabs+rr[:,None]**2+2*pabs*rr[:,None]*z
amp=density(rr)[:,None]*density(M*rr)[:,None]/Z**2
J=(M*np.sqrt(1+p2))**5/M**2
finite_velocity_coefficient=float(2*np.pi*.06*np.sum(w[:,None]*w*rr[:,None]**2*amp*J))
def summarize(A):
 split=np.array(A['split']); match=np.array(A['matched'])
 return dict(split_0=split[0],split_at={str(k):split[int(k)//10]/split[0] for k in (100,150,200,250,300,400,500,600)},
             split_amplitude_integral_normalized_m_inv=[float(simpson(np.sqrt(split[:k+1]/split[0]),x=t[:k+1])) for k in (20,40,60)],
             split_density_integral_normalized_m_inv=[float(simpson(split[:k+1]/split[0],x=t[:k+1])) for k in (20,40,60)],
             matched_norm=[float(match[j]/match[0]) for j in [-5,-4,-3,-2,-1]],
             matched_tail_slope=float(np.log(match[-1]/match[-2])/np.log(t2[-1]/t2[-2])),
             matched_t_cubed_I=[float(q) for q in t2[-5:]**3*match[-5:]])
out=dict(kinematics=dict(Emax=Emax, fermion_energy_ceiling=Ef,fermion_speed_ceiling=vmax,scalar_speed_floor=vmin,gap=vmin-vmax,
        sample_pair_allowed=int(sum(ok)),sample_highest_fermion_speed=float(np.sqrt(1-1/max(Es)**2)),pole_q0=q0,pole_p=p.tolist(),vp=vp.tolist(),vk=vk.tolist(),delta_v=rel),
        finite_velocity_coefficient=finite_velocity_coefficient, coarse_summary=summarize(coarse),fine_summary=summarize(fine),times=t.tolist(),matched_times=t2.tolist(),coarse=coarse,fine=fine)
with open('result.json','w') as f:json.dump(out,f,indent=2)
print(json.dumps({k:v for k,v in out.items() if k.endswith('summary') or k in ('kinematics','finite_velocity_coefficient')},indent=2))
