import math,json,random
from fractions import Fraction as Fr
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
R,m,U,W,p,rho,q=s.symbols('R m U W p rho q',real=True)
F=1-2*m/R; K=R*F
mt=-4*s.pi*R**2*(p*U+q*W); ml=4*s.pi*R**2*(rho*W+q*U)
Ft=s.diff(F,R)*U+s.diff(F,m)*mt;Fl=s.diff(F,R)*W+s.diff(F,m)*ml
assert s.simplify(Ft-2*U*(m/R**2+4*s.pi*p*R)-8*s.pi*R*q*W)==0
for a in [1,-1]:
 z={U:a*W,m:R/2}
 assert s.simplify(Ft.subs(z)-a*8*s.pi*R*W*(p+a*q+1/(8*s.pi*R**2)))==0
 assert s.simplify((Ft-a*Fl).subs(z)-a*8*s.pi*R*W*(rho+p+a*2*q))==0
assert s.simplify((s.diff(K,R)*U+s.diff(K,m)*mt)/U-(1+8*s.pi*R**2*(p+q*W/U)))==0
ep,em,pm=s.symbols('ep em pm', nonnegative=True)
assert s.expand((p+q).subs({p:pm+ep+em,q:ep-em})-pm-2*ep)==0
assert s.expand((p-q).subs({p:pm+ep+em,q:ep-em})-pm-2*em)==0
t=s.symbols('t',positive=True);r=t-t*t/4;kt=t**-2
rp=kt*s.diff(r,t); T=1/(2*s.pi*t**6)
assert s.simplify(kt*s.diff(rp,t)+4*s.pi*r*T)==0
assert rp.subs(t,1)==s.Rational(1,2) and rp.subs(t,2)==0
assert s.integrate(r*T/kt,(t,1,2))==1/(8*s.pi)
rng=random.Random(230)
for sig in [1,-1]:
 for _ in range(512):
  w=Fr(rng.randrange(17),17); p0,e0,e1=[Fr(rng.randrange(50),23) for i in range(3)]
  assert sig*(sig*(p0+e0+e1)+w*(e0-e1))>=0
def boost(S):
 r=sum(w for w,v in S);p=sum(w*v*v for w,v in S);q=sum(w*v for w,v in S)
 v=2*q/(r+p+math.sqrt((r+p-2*abs(q))*(r+p+2*abs(q))))
 b=1/(1-v*v);qp=b*((1+v*v)*q-v*(r+p));pp=b*sum(w*(w0-v)**2 for w,w0 in S)
 assert abs(v)<1 and pp>=0 and abs(qp)<2e-8
 return dict(rho=r,p=p,q=q,v=v,pprime=pp,qprime=qp)
beam=boost([(3,.25),(1,-1/3)])
assert abs(beam['q'])>beam['p'] and beam['pprime']>=0
sample=[boost([(10**rng.uniform(-2,2),rng.uniform(-.999,.999)) for j in range(rng.randrange(1,9))]) for i in range(1536)]
def run(n,tol,step):
 b=math.sqrt(n/(4*math.pi));V0=(3*n*n-n)/(8*math.pi);g=2/b
 xm=1/(n*2**(n-1))
 pos=lambda t:xm-np.log(t/2) if n==1 else xm+(t**(1-n)-2**(1-n))/(n-1)
 def rhs(t,z):
  a,H,phi,Dphi,x,e,lam,I=z
  V=V0*np.exp(-g*phi)
  return [a*H,-4*np.pi*Dphi*Dphi,Dphi,-3*H*Dphi+g*V,-1/a,-H*e,1/e,a*x*Dphi**2*e]
 ts=np.linspace(1,3,401)
 o=solve_ivp(rhs,(1,3),[1,n,0,b,pos(1.),1,0,0],t_eval=ts,method='DOP853',rtol=tol,atol=tol/50,max_step=step)
 assert o.success
 a,H,phi,Dphi,x,e,lam,I=o.y;R=a*x;V=V0*np.exp(-g*phi);rho=Dphi**2/2+V;p=Dphi**2/2-V;D=e*(H*R-1)
 f=float(np.max(abs(H**2-8*np.pi*rho/3)));res=float(np.max(abs(D-D[0]+4*np.pi*I)));rad=float(np.max(abs(R-ts**n*pos(ts))))
 v=float((1+3*p[200]/rho[200])/2)
 assert abs(v-(1/n-1))<1e-7 and f<1e-6 and res<1e-6
 assert D[0]>0 and abs(D[200])<1e-6 and D[-1]<0 and np.min(R)>0
 return dict(n=n,tol=tol,step=step,front_v=v,proper_time_reflected_front=-v,initial_dR=float(D[0]),mid_dR=float(D[200]),final_dR=float(D[-1]),I_mid=float(I[200]),
   frw_res=f,null_res=res,radius_error=rad,history=np.column_stack([ts,R,H,a,e,lam,D,I]).tolist())
A=[run(n,tol,dt) for n in (1.,1.5,2.,3.) for tol,dt in [(1e-7,.2),(1e-9,.06),(1e-11,.02)]]
z=next(x for x in A if x['n']==2 and x['tol']==1e-11)
assert abs(z['I_mid']-1/(8*np.pi))<1e-10 and abs(z['initial_dR']-.5)<1e-12
out=dict(rational_tests=1024,kinetic_tests=len(sample),tilted_counterexample=beam,
 n_p_lt_abs_q=sum(x['p']<abs(x['q']) for x in sample),max_energy_flux_residual=max(abs(x['qprime']) for x in sample),runs=A)
Path('results.json').write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n')
print({k:v for k,v in out.items() if k!='runs'})
for v in A[2::3]:print({k:v[k] for k in ['n','front_v','initial_dR','mid_dR','final_dR','I_mid','frw_res','null_res','radius_error']})
