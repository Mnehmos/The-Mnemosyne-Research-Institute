import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
O=1/np.sqrt(27.)
def star(pc,ref):
 e=8e-7/(ref+1)
 def rhs(x,y):
  m,p=y
  return np.array([4*np.pi*x*x*(1+p),-(1+2*p)*(m+4*np.pi*x**3*p)/(x*(x-2*m))])
 def ev(x,y):return y[1]
 ev.terminal=True;ev.direction=-1
 cc=2*np.pi*(1+2*pc)*((1+pc)/3+pc)
 def center(x):return 4*np.pi*(1+pc)*x**3/3,pc-cc*x*x
 t=solve_ivp(rhs,(e,2.),center(e),method='DOP853',events=ev,rtol=2e-11/(20**ref),atol=2e-13/(20**ref),max_step=.006/(ref+1),dense_output=True)
 assert t.success and len(t.t_events[0])==1
 surf=t.t[-1]; M=t.y[0,-1];R=surf/M;alphaR=np.sqrt(1-2/R)
 def metric(r):
  if r>=R:
   a0=np.sqrt(1-2/r);return a0,1/a0
  m,p=center(r*M) if r*M<e else t.sol(r*M)
  return alphaR/np.sqrt(1+2*p),1/np.sqrt(1-2*m/(r*M))
 return R,metric,dict(pc=pc,M=M,R=R,central=alphaR/np.sqrt(1+2*pc),surface=alphaR)
def one(pc,E,k,wall,ref):
 R,metric,D=star(pc,ref)
 r0=R if wall else R*(6e-6/(9**ref))
 rprobe=1.23*R
 b0=E*r0/(D['central']*(2*k+1))
 data=np.array([0.,-1.]) if wall else np.array([1.,b0])
 rt=brentq(lambda r:k*np.sqrt(1-2/r)/r-E,max(3.,1.3*R),5*k/E,xtol=3e-11)
 tr=np.log(rt);x0=np.log(r0)
 def mat(x):r=np.exp(x);a,b=metric(r);return k*b,E*r*b/a
 def ini(x,Y):
  g,b=Y;V,W=mat(x);return np.array([V*g-W*b,V*b*(-1)+W*g])
 # Take segments uniform in log radius; all spins remain in exact radial real form.
 log=0; logprobe=None; minratio=1.; maxratio=0.
 z=data; pos=x0
 targets=[np.log(R),np.log(rprobe),tr] if not wall else [np.log(rprobe),tr]
 for b in targets:
  while pos<b-1e-12:
   hi=min(b,pos+.34/(1+k/5))
   r=solve_ivp(ini,(pos,hi),z,method='DOP853',rtol=2e-10/(20**ref),atol=2e-12/(20**ref),max_step=.15)
   assert r.success
   if not wall:
    ratio=r.y[1]/r.y[0];minratio=min(minratio,float(ratio.min()));maxratio=max(maxratio,float(ratio.max()))
   z=r.y[:,-1];a=np.linalg.norm(z);z/=a;log+=np.log(a);pos=hi
  if abs(b-np.log(rprobe))<1e-8:logprobe=log
 assert logprobe is not None and minratio>-1e-10 and maxratio<=1+1e-9
 zz=np.array([z[0]+1j*z[1],1j*z[0]+z[1]])/np.sqrt(2.)
 # Far outgoing Jost column, seeded beyond outer turn, inward to turn.
 far=rt*(52+34*ref);tfar=np.log(far)
 f=np.sqrt(1-2/far);V=k*f/far;Vp=V*(3-far)/far**2
 p=np.sqrt(E*E-V*V);a=np.arctanh(V/E)/2;B=1j*E*Vp/(4*p**3)
 yy=np.array([np.cosh(a)+B*np.sinh(a),np.sinh(a)+B*np.cosh(a)])
 yy/=np.sqrt(abs(yy[0])**2-abs(yy[1])**2)
 norm=np.linalg.norm(yy);z=yy/norm;wlog=np.log(norm);x=tfar
 def ode(x,z):
  r=np.exp(x);v=k*np.sqrt(1-2/r)/r;sp=r/(1-2/r);u,w=z
  return 1j*sp*np.array([E*u-v*w,v*u-E*w])
 while x>tr+1e-13:
  rr=np.exp(x);f=np.sqrt(1-2/rr);d=min(.12,7./(E*rr/f**2+k/f))
  y=max(tr,x-d)
  q=solve_ivp(ode,(x,y),z,method='DOP853',rtol=3e-10/(20**ref),atol=2e-12/(20**ref))
  assert q.success
  z=q.y[:,-1];nn=np.linalg.norm(z);z/=nn;wlog+=np.log(nn);x=y
 W=lambda a,b:a[0]*b[1]-a[1]*b[0]
 inc=W(z,zz);out=W(zz,np.conj(z[::-1]))
 logIn=log+wlog+np.log(abs(inc))
 logAmp=logprobe-logIn
 mismatch=abs(abs(out/(-inc))**2-1)
 assert mismatch<1e-8 and np.isfinite(logAmp)
 return dict(E=E,wall=wall,k=k,R=R,probe=rprobe,turn=rt,log_amplitude=float(logAmp),
   reflect_flux=float(mismatch),reg_min=minratio,reg_max=maxratio,metric=D)
def go():
 Q=[]
 E=[.018,.0045,.001125,.00028125,.0000703125, .000017578125]
 for pc in (.14,.32):
  for k in (1,2,4):
   for wall in (False,True):
    a=[one(pc,e,k,wall,0)for e in E]
    b=[one(pc,e,k,wall,1)for e in E]
    q=[x['log_amplitude']for x in b];s=np.diff(q)/np.diff(np.log(E));goal=k-(1 if wall else 0)
    diff=max(abs(x['log_amplitude']-y['log_amplitude'])for x,y in zip(a,b))
    assert diff<8e-6 and abs(s[-1]-goal)<.01,(pc,k,wall,diff,s)
    Q.append(dict(pc=pc,k=k,wall=wall,coarse=a,fine=b,slopes=s.tolist(),target=goal,max_refinement=diff))
 return Q
if __name__=='__main__':print(json.dumps(go(),indent=2))
