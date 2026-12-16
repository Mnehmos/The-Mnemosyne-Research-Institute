"""Independent CP247 finite-difference/RK4 short evolution in a local constrained slab."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0,str(Path(__file__).resolve().parent/'parent'))
import init_shape as sh
from check import diff
from run import step
F=np.longdouble
G=.1;theta=.65;s=np.sin(theta);c=np.cos(theta);g0=-3*np.pi*G/2
j=json.load(open('jets.json'))
base=next(q for q in j if q['shape']=='odd' and q['r']==1.32)
def data(dx):
 n=round(.15/dx)
 x=np.arange(-n,n+1)*dx
 def ode(x,z):
  r,m=z;q=.75*sh.bump(r)**2
  D=np.tan(theta)**2/abs(g0)*q
  rr=np.sqrt(1-2*G*m/r)
  return rr,4*np.pi*D*np.cos(.6*sh.phase(r,'odd')[0])*rr
 initial=[base['r'],base['m']]
 r=np.r_[solve_ivp(ode,[0,-.15],initial,rtol=1e-13,atol=1e-14,t_eval=x[n:0:-1].tolist()+[x[0]],max_step=.002).y[0][::-1][:-1],solve_ivp(ode,[0,.15],initial,rtol=1e-13,atol=1e-14,t_eval=x[n:],max_step=.002).y[0]]
 assert len(r)==len(x)
 # Reproduce the common compensated phase directly at the regular constraint slice.
 sh.active_phase=lambda R:sh.phase(R,'odd')
 r=r.astype(F);rr=0*r+1
 h,_,_,_=sh.fields(r,rr,F(theta),F(.6))
 H=np.zeros((8,len(x)),dtype=np.clongdouble);H[0]=r;H[4:]=h.reshape(4,-1)
 return H,sh.reverse(H),n
def do(dx,cf=.25):
 a,b,n=data(dx);T=[.01,.02,.04];dt=dx*cf;out=[]
 for it in range(round(.04/dt)+1):
  t=it*dt
  if any(abs(t-w)<1e-13 for w in T):
   k=round(t/dx)
   ids=np.array([n+k,n-k])
   def read(H):
    return np.exp(-2*H[1,ids].real)*(H[2,ids].real+np.array([1,-1])*diff(H,dx)[0][0,ids].real)
   out.append(dict(t=float(t),U=(read(a)-read(b)).astype(float).tolist()))
  if it*dt<.04-1e-14:
   a=step(a,dt,dx,0.); b=step(b,dt,dx,0.)
 return dict(dx=dx,cfl=cf,rays=out)
o=[do(x) for x in [.005,.0025,.00125]]
o+=[do(.00125,.125)]
for q in o:
 for r in q['rays']:
  ref=next(w['ray'] for w in base['evals'] if w['t']==r['t'])
  r['order10_jet']=ref;r['relative_error']=[float((u-v)/v) for u,v in zip(r['U'],ref)]
Path('short_ray.json').write_text(json.dumps(o,indent=2)+'\n')
print(json.dumps(o,indent=2))
