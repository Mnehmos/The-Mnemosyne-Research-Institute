import numpy as np,json,csv
from pathlib import Path
from scipy.integrate import solve_ivp,cumulative_simpson,simpson
from scipy.optimize import brentq
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'base'))
from collapse import velocities,theta,G,eta,g0,bump,source,rhs,diff,direct,make_edge,step_edges
T=.30; betas=(.025,.20,.50); I=(1.62,1.70)
def construct(x,b,k):
 def baseline(r):
  return np.tan(theta)**2/abs(g0)*eta*bump(r)**2/np.maximum(r,1e-100)**2
 def ode(r,z):
  m=z[0];p,_=velocities(r,b); F=1-2*G*m/r if r>0 else 1
  Q=np.sqrt(F+p*p)
  grad=-.5*k*np.tan(theta)/(max(r,1)*Q)
  return [4*np.pi*r*r*(1-k/2)*baseline(r),1/Q,grad]
 sol=solve_ivp(ode,[0,4.5],[0.,0.,0.],rtol=8e-14,atol=1e-14,dense_output=True,max_step=.012)
 assert sol.success
 r=np.array([brentq(lambda t:sol.sol(t)[1]-z,0.,4.5,xtol=8e-15) for z in x])
 m,_,phase=sol.sol(r); p,V=velocities(r,b); rr=np.sqrt(1-2*G*m/r+p*p)
 phix=-k*np.tan(theta)/(2*np.maximum(r,1)); assert max(abs(phix))<.5
 L=(r-1)*(2-r); log_aR=.5/r+np.divide(3-2*r,L**2,where=L>0,out=np.zeros_like(r))
 a=np.sqrt(r*np.sin(theta)*eta/(8*abs(g0)*np.cos(theta)**2))*bump(r)
 s=np.array([1,-1])[:,None,None]
 c=a*np.exp(1j*s*phase)*np.exp(1j*s*np.array([0,theta])[None,:,None])
 cx=c*(rr*log_aR+1j*s*phix)
 H=np.zeros((8,len(x)),complex); H[0]=r;H[2]=p;H[3]=V;H[4:]=c.reshape(4,-1)
 D=np.zeros_like(H);D[0]=rr;D[2]=V*rr;D[4:]=cx.reshape(4,-1)
 hh,ro,pr,pt,f,nn,jj=source(H,D,0.)
 d=baseline(r)
 ex=np.array([(1-k/2)*d,-k/2*d,.5*d,0*r])
 re=np.array([ro,pr,pt,f]); assert np.max(abs(ex-re))<1e-13
 assert np.min(1-2*G*m/r)>.1
 ins=np.where((r>1.50)&(r<1.75))[0][::7]
 dc=np.array([direct(c[:,:,i],cx[:,:,i],r[i],0.,0.)[0] for i in ins])
 assert np.max(abs(re[:,ins].T-dc[:,[0,3,2,0],[0,3,2,3]]))<1e-13
 # f_t = p_r,x + 2 R_x/R (p_r-p_t); even-phase contributions have only geometric derivatives.
 log_dR=2*log_aR-3/r
 fx=rr*pr*log_dR+2*rr/r*(pr-pt)
 qm_t=-(2*V+2*p/r)*2*pr+(-V-3*p/r)*d-2*fx
 qp_t=qm_t+4*fx
 xm=(1-k)*d*log_dR*rr
 return H,sol,(qm_t-xm,qp_t+xm,ro,pr,pt, f, phix)
def gam(q,d,inds):
 c=q[4:].reshape(2,2,-1); cx=d[4:].reshape(c.shape)
 return np.array([direct(c[:,:,j],cx[:,:,j],q[0,j].real,q[1,j].real,0.)[0] for j in inds])
def run(dx,b,k,cfl):
 x=np.linspace(.42,3.82,round(3.4/dx)+1)
 H,sol,init=construct(x,b,k)
 n=round(T/dx); steps=round(1/cfl); dt=dx/steps; grid=np.arange(n+1)*dx
 xmids=np.array([brentq(lambda r:sol.sol(r)[1]-np.mean(xx),0,4.5,xtol=8e-15) for xx in (x[:2],x[-2:])])
 e0=make_edge(T,x[:2],0.,xmids[0],lambda r:velocities(r,b))
 e1=make_edge(T,x[-2:],2*G*sol.sol(4.5)[0],xmids[1],lambda r:velocities(r,b))
 assert max(np.max(abs(e0(0)-H[:,:2])),np.max(abs(e1(0)-H[:,-2:])))<1e-11
 # Fix same continuous launch locations across refinements; interp moving samples linearly.
 from scipy.interpolate import CubicSpline
 launchR=np.linspace(*I,33); lab=sol.sol(launchR)[1]
 trace=[]; constraints=[]; bl=[]; charges=[]; gammax=0.
 j=np.argmin(abs(H[0].real-1.66)); hh,prv=rhs(H,dx,0.,True); eps=1e-6
 T0=[]
 for u in (H-eps*hh,H+eps*hh):
  inds=np.array([j-1,j,j+1]); ts=gam(u,diff(u,dx)[0],inds)
  T0.append(np.array([ts[0,0,0]+ts[0,3,3]-2*ts[0,0,3],ts[-1,0,0]+ts[-1,3,3]+2*ts[-1,0,3]]))
 # Separate Eulerian derivative audit from x derivative via finite difference of Eulerian time data.
 for i,t in enumerate(grid):
  HH,dat=rhs(H,dx,0.,True);R,S,P,V,Rx,Sx,Px,Rxx,rho,pr,pt,f,nn,jj=dat; C=np.exp(2*S)
  ok=(x>=x[0]+t+.06-1e-12)&(x<=x[-1]-t-.06+1e-12)
  lo,hi=np.where(ok)[0][[0,-1]]; xx=x[lo:hi+1]
  hp=HH[2].real+Rxx-2*(V*P+Sx*Rx)+4*np.pi*G*R*C*(rho+pr)
  mp=Px-Sx*P-V*Rx+4*np.pi*G*R*C*f
  F=(Rx*Rx-P*P)/C
  mm=R*(1-F)/(2*G)
  mx=diff(mm,dx)[0]-4*np.pi*R**2*(rho*Rx-f*P)
  constraints.append([max(abs(hp[ok]-2*mp[ok])),max(abs(hp[ok]+2*mp[ok])),max(abs(mx[ok])),min(F[ok])])
  charges.append([simpson(nn[:,lo:hi+1],x=xx,axis=1),np.array([1,-1])*(jj[:,lo]-jj[:,hi])-nn[:,lo]-nn[:,hi]])
  def interp(a,xn):return CubicSpline(xx,a[ok])(xn)
  seg=[]
  for s in (-1,1):
   xn=lab+s*t
   assert min(xn)>=xx[0] and max(xn)<=xx[-1]
   q=rho+pr+2*s*f
   U=(P+s*Rx)/C
   seg.append(np.stack((interp(U,xn),interp(-4*np.pi*G*R*q,xn),interp(q,xn),interp(rho,xn),interp(R,xn)),axis=-1))
  trace.append(seg)
  radi=np.abs(f); e=rho+pr; tp=(rho-pr+np.sqrt(np.maximum(e*e-4*f*f,0)))/2
  # full angular NEC for type I where e>2|f|, and ordinary nonnegative density over witness region.
  mask=(R>=I[0])&(R<=I[1])&ok
  typeI=mask&(e>2*radi)
  bl.append([t,float(np.min((e-2*f)[mask])),float(np.max((e-2*f)[mask])),float(np.min((e+2*f)[mask])),float(np.min(rho[mask])),float(np.min(F[mask])),float(np.min((tp-np.abs(pt))[typeI])) if any(typeI) else float('nan'),int(np.sum(typeI))])
  if i in (0,n//3,n):
   inds=np.flatnonzero(mask)[::max(1,round(.02/dx))]
   sg=gam(H,diff(H,dx)[0],inds)
   gammax=max(gammax,float(np.max(abs(np.array([rho,pr,pt,f])[:,inds].T-sg[:,[0,3,2,0],[0,3,2,3]]))))
  if i<n:
   for j1 in range(steps):H=step_edges(H,t+j1*dt,dt,dx,0.,e0,e1,rhs)
 F=np.asarray(trace); C=np.asarray(constraints); ch=np.asarray(charges);BB=np.asarray(bl)
 qq=F[...,1]; Iq=cumulative_simpson(qq,x=grid,axis=0,initial=0.)
 # PCHIP postprocessing of signed derivative clipping would hide narrow features; report coarse/fine sampled parts.
 q0,q1=qq[:-1],qq[1:]
 def positive_integral(q0,q1):
  pair=(q0>=0)&(q1>=0)
  peak=np.maximum(np.maximum(q0,q1),0)
  cross=np.divide(peak*peak,2*np.abs(q1-q0),out=np.zeros_like(q0),where=q0*q1<0)
  return dx*np.where(pair,.5*(q0+q1),cross)
 pos,neg=positive_integral(q0,q1),positive_integral(-q0,-q1)
 assert np.all(pos>=0) and np.all(neg>=0)
 assert np.allclose(pos-neg,dx*(q0+q1)/2,atol=1e-16)
 Rpos=np.concatenate([np.zeros_like(qq[:1]),np.cumsum(pos,axis=0)])
 Ifrac=Iq[:,0]/abs(F[0,0,:,0]); pfrac=Rpos[:,0]/abs(F[0,0,:,0])
 check=np.max(abs(F[...,0]-F[0,...,0]-Iq))
 witness=(np.max(F[:,0,:,2],axis=1)<0)&(np.min(F[:,0,:,3],axis=1)>0)
 fixed=(BB[:,2]<0)&(BB[:,4]>0)
 def where(a): return [float(grid[a][0]),float(grid[a][-1])] if np.any(a) else None
 ans0=prv[8]+prv[9]
 dqe=diff(np.array([ans0-2*prv[11],ans0+2*prv[11]]),dx)[0]
 et=(T0[1]-T0[0])/(2*eps)+np.array([-dqe[0,j-1],dqe[1,j+1]])
 verify=max(abs(et-np.array([init[0][j-1],init[1][j+1]])))
 cq=ch[:,0]-ch[0,0]-cumulative_simpson(ch[:,1],x=grid,axis=0,initial=0.)
 res=dict(dx=dx,cfl=cfl,beta=b,kappa=k,launch_limit=float(F[0,0,:,0].max()),mass=float(sol.sol(4.5)[0]),fixed_negative=where(fixed),ray_tube_negative=where(witness),min_q_minus=float(F[:,0,:,2].min()),min_q_plus=float(F[:,1,:,2].min()),max_signed=float(Ifrac.max()),max_negative_only=float(pfrac.max()),max_signed_final=float(Ifrac[-1].max()),max_Uminus=float(F[:,0,:,0].max()),max_Uplus=float(F[:,1,:,0].max()),min_Uplus=float(F[:,1,:,0].min()),max_constraint=C[:,:3].max(axis=0).tolist(),Fminimum=float(C[:,3].min()),affine_error=float(check),charge_error=float(np.max(abs(cq))),gamma_error=gammax,derivative_error=float(verify))
 return res,BB,F
if __name__=='__main__':
 import sys
 cases=[(.01,b,k,.25) for b in betas for k in (0,.9,.99,1.)]
 cases+= [(d,b,k,c) for b,k in ((.025,.99),(.20,.99),(.50,.99),(.025,.9)) for d,c in ((.005,.25),(.0025,.125))]
 cases += [(.0025,.025,.99,.25)]
 if 'pilot' in sys.argv: cases=cases[:4]
 summ=[]; data=[]
 for p in cases:
  r,a,F=run(*p); print(json.dumps(r),flush=True);i=len(summ);summ.append(r)
  data.extend([[i,*row] for row in a])
 Path('results.json').write_text(json.dumps(summ,indent=2)+'\n')
 with open('strips.csv','w') as f:
  cw=csv.writer(f);cw.writerow(['case','t','min_qminus','max_qminus','min_qplus','min_rho','min_F','min_typeI_rho_rest_minus_abs_pt','typeIcount']);cw.writerows(data)
