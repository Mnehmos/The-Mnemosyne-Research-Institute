import numpy as np,json
from scipy.integrate import quad,cumulative_simpson
import contextlib,io,os,sys
from pathlib import Path
from tempfile import TemporaryDirectory
from explore import fa,stress
root=Path(__file__).resolve().parent/'parent'
sys.path.insert(0,str(root))
with TemporaryDirectory() as path,contextlib.redirect_stdout(io.StringIO()):
 cwd=os.getcwd()
 try:
  os.chdir(path)
  from prior232 import direct
 finally:os.chdir(cwd)
def gamma(v,r):
 a,b,ax,bx=v
 ca=np.array([[a,1j*b],[a,-1j*b]]); dx=np.array([[ax,1j*bx],[ax,-1j*bx]])
 T,J=direct(ca,dx,r,0.,0.)
 ro,pr,pt,f=T[0,0],T[3,3],T[2,2],T[0,3]
 return np.array([ro,pr,pt,f,ro+pr-2*f,ro+pr+2*f])
rng=np.random.default_rng(253)
r1=np.r_[rng.uniform(.05,16,300),rng.uniform(.72,.83,160)]
t1=np.r_[rng.uniform(-15,15,300),rng.uniform(1.96,2.02,160)]
e=[]; eb=[]; qsingle=[]
for i,(r,t) in enumerate(zip(r1,t1)):
 a=fa(1,r,t)+40*fa(5,r,t)
 v=stress(a,r); g=gamma(a,r);e.append(np.max(abs(v-g)))
 aa=1.3;single=stress(fa(aa,r,t),r)
 xs=[64*aa/((aa*aa+(r-s*t)**2)*(aa*aa+(r+s*t)**2)**3) for s in (-1,1)]
 qsingle.append(max(abs(single[4:]-xs)))
 if i<16:
  va=quad(lambda k:k*(np.exp(-k)+40*np.exp(-5*k))*np.sin(k*r)*np.exp(-1j*k*t),0,150,epsabs=4e-12,limit=300,complex_func=True)[0]
  vb=quad(lambda k:k*(np.exp(-k)+40*np.exp(-5*k))*(np.sinc(k*r/np.pi)-np.cos(k*r))*np.exp(-1j*k*t),0,150,epsabs=4e-12,limit=300,complex_func=True)[0]
  eb.append(max(abs(a[:2]-[va,vb])))
E=lambda c,b:16*np.pi**2*6*(1/16+2*c/(1+b)**4+c*c/(2*b)**4)
ee=E(40,5)
def direct_energy(t):
 return quad(lambda r:4*np.pi*r*r*stress(fa(1,r,t)+40*fa(5,r,t),r)[0],0,np.inf,epsabs=4e-9,limit=330)[0]
energies=[direct_energy(t) for t in [0.,.8,1.96,2.2,4.8,9.]]
assert max(abs(np.array(energies)-ee))<1e-7 and max(e)<1e-9 and max(eb)<1e-9 and max(qsingle)<1e-8
r_export=[]
for launch in [2.70,2.75,2.80,2.85,2.90]:
 for n in (501,1001,2001,4001):
  t=np.linspace(0.,launch*(1-1e-10),n);r=launch-t; q=stress(fa(1,r,t)+40*fa(5,r,t),r)[-2]; y=r*q
  I=cumulative_simpson(y,x=t,initial=0.); neg=cumulative_simpson(np.maximum(-y,0),x=t,initial=0.)
  first=np.flatnonzero(q<0)
  r_export.append(dict(launch=launch,n=n,terminal=float(I[-1]),loss=float(neg[-1]),min_prefix=float(min(I)),negative_start=float(t[first[0]]) if len(first) else None,negative_end=float(t[first[-1]]) if len(first) else None))
s=dict(gamma_checks=len(e),gamma_max=float(max(e)),spectral_quadratures=len(eb),quad_amplitude_max=float(max(eb)),single_formula_max=float(max(qsingle)),energy_closed=ee,energy_times=energies,energy_error=float(max(abs(np.asarray(energies)-ee))),point_stress=stress(fa(1,.78,2.)+40*fa(5,.78,2.),.78).tolist(),rays=r_export)
print(json.dumps({k:v for k,v in s.items() if k!='rays'},indent=2));Path('numerical.json').write_text(json.dumps(s,indent=2)+'\n')
