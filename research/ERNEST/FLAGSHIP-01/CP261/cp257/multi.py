import sys,json
from pathlib import Path
import numpy as np
from scipy.linalg import svd
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson, cumulative_simpson, solve_ivp
from prepare import *
from run import source
from explore253 import stress
W=np.array([.6,.8,1,1.5,2.3,3.5,5,8])
C=np.array([[-1.23402,5.80765,-9.43586,14.21917,-34.85704,87.49780,-141.09751,141.87410],[3.99385,-23.29885,34.52814,-36.00663,60.17026,-132.25442,213.92092,-237.99640]])
def exact(x,t):
 return np.einsum('ij,j...->i...',C,np.array([fa(d,x,t) for d in W]))
def geom(x,c,dc,beta):
 a,b=c.transpose(1,0,2); ax,bx=dc.transpose(1,0,2)
 aa=CubicSpline(x,4*np.sum((np.conj(a)*bx-np.conj(b)*ax).real,0))
 bb=CubicSpline(x,8*np.sum((np.conj(a)*b).real,0))
 def rhs(v,y):
  rr,m=y
  rx=np.sqrt(max(0,1+P(rr,beta)**2-(2*G*m/rr if rr>0 else 0)))
  return rx,4*np.pi*(aa(v)+(bb(v)/rr if rr>0 else 0))*rx
 sol=solve_ivp(rhs,[0,x[-1]],[0,0],rtol=4e-12,atol=2e-13,dense_output=True,max_step=.025)
 assert sol.success
 return sol.sol(x)
def build(amp,beta,L=30.,cut=48,dx=.02,pick='weights'):
 x,w=grid(L,dx);k,A,B,Ax,Bx=basis(x,L,int(L*cut/np.pi))
 ex=amp*exact(x,0)[:,:2,:].real
 a0=ex[:,0]@(w[:,None]*A);b0=ex[:,1]@(w[:,None]*B)
 invx=np.divide(1,x,where=x>0,out=np.zeros_like(x))
 def op(R):
  u=np.divide(1,R,where=R>0,out=np.zeros_like(R))-invx
  H=A.T@((w*u)[:,None]*B);H[np.diag_indices_from(H)]+=k
  U,s,Vh=svd(H,full_matrices=False,check_finite=False)
  return U,s,Vh.T
 R=x.copy()
 for j in range(55):
  U,s,V=op(R)
  if pick=='weights':
   phase=np.sign(k@U)
   # Quadrature of the exact continuous coefficient: k*exp(-d*k)
   coeff=amp*np.pi/np.sqrt(2*L)*s*(C@np.exp(-W[:,None]*s))*phase
  else:
   coeff=.5*(a0@U+b0@V)
  a=coeff@U.T;b=coeff@V.T
  cs=np.stack([a@A.T,b@B.T],axis=1);ds=np.stack([a@Ax.T,b@Bx.T],axis=1)
  rn,m=geom(x,cs,ds,beta)
  gap=float(max(abs(rn-R)))
  if gap<1e-9:break
  R=.4*R+.6*rn
 else:raise RuntimeError(('no geometry convergence',gap))
 U2,s2,V2=op(rn)
 pa=(a@U2+b@V2)/np.sqrt(2);ma=(a@U2-b@V2)/np.sqrt(2)
 neg=np.sum(ma**2,axis=1)/np.sum(pa**2+ma**2,axis=1)
 density=np.array([dens(rn,c,dc) for c,dc in zip(cs,ds)]).sum(0)
 density[0,0]=sum(12*(k@ai)*((k*k/3)@bi)*2/L for ai,bi in zip(a,b))
 density[1:,0]=density[0,0]/3
 mask=x<=8
 dec=(density[0]-np.max(abs(density[1:]),axis=0))[mask]
 compact=2*G*np.divide(m,rn,where=rn>0,out=np.zeros_like(m))
 return dict(x=x,R=rn,c=cs,m=m,diag=dict(L=L,cut=cut,prep_dx=dx,amp=amp,beta=beta,pick=pick,it=j+1,gap=gap,m_box=float(m[-1]),compact=float(max(compact)),neg_frac=neg.tolist(),rho0_min=float(min(density[0,mask])),DEC0_min=float(min(dec))),sp=(U,s,V,coeff,A,B,Ax,Bx))
def dif(H,dx):
 parity=np.array([-1,1,-1,1]+[-1,1,-1,1]*2)[:,None]
 Z=np.c_[parity*H[:,2:0:-1],H]
 D=np.zeros_like(H);E=np.zeros_like(H)
 D[:,:-2]=(Z[:,:-4]-8*Z[:,1:-3]+8*Z[:,3:-1]-Z[:,4:])/(12*dx)
 E[:,:-2]=(-Z[:,:-4]+16*Z[:,1:-3]-30*Z[:,2:-2]+16*Z[:,3:-1]-Z[:,4:])/(12*dx*dx)
 return D,E
def enforce(H,dx):
 h=H.copy()
 rx=(8*h[0,1]-h[0,2]).real/(6*dx)
 px=(8*h[2,1]-h[2,2]).real/(6*dx)
 h[1,0]=np.log(rx);h[3,0]=px/rx
 return h
def rhs(H,dx,g,scheme,ret=False):
 if scheme=='project_center': H=enforce(H,dx)
 D,E=dif(H,dx);R,S,Pm,V=H[:4].real;Rx,Sx,Px=D[:3].real;Rxx,Sxx=E[:2].real
 h=[];a=[];Y=H.copy();Y[0,0]=1.
 for j in (4,8):
  hc,ro,pr,pt,fl,n,rad=source(np.r_[Y[:4],Y[j:j+4]],np.r_[D[:4],D[j:j+4]],0.)
  hc[:,:,0]=0;fl[0]=0; n[:,0]=rad[:,0]=0
  for q in (ro,pr,pt):q[0]=(4*q[1]-q[2])/3
  h.append(hc.reshape(4,-1));a.append((ro,pr,pt,fl,n,rad))
 ro,pr,pt,fl=np.sum([l[:4] for l in a],axis=0)
 metric=np.exp(2*S);defect=metric+Pm**2-Rx**2;rr=R[1:]
 if scheme=='knock':
  # Smooth center projection as in prior report; width .3
  off=defect[0]*np.exp(-(rr/.3)**4)
 elif scheme=='wide':
  off=defect[0]*np.exp(-(rr/.45)**4)
 elif scheme=='offset':
  z=.3
  off=defect[0]*np.maximum(0,1-(rr/z)**2)**3
 else:
  off=0.
 ww=np.zeros_like(R)
 ww[1:]=4*np.pi*g*metric[1:]*rr*(ro-pr)[1:]-(defect[1:]-off)/rr
 A=Rxx+ww; B=np.zeros_like(R)
 B[1:]=(Sxx-8*np.pi*g*metric*pt)[1:]-ww[1:]/rr
 B[0]=(4*B[1]-B[2])/3
 out=np.vstack([Pm,V,A,B,-1j*np.concatenate(h)]);out[:,-2:]=0
 out[[0,2,*range(4,12)],0]=0
 if ret:
  return out,(R,S,Pm,V,Rx,Sx,Px,Rxx,ro,pr,pt,fl,[(_,n,jj) for _,_,_,_,n,jj in a],float(defect[0]))
 return out
def step(h,dt,dx,g,sc):
 a=rhs(h,dx,g,sc);b=rhs(h+dt*a/2,dx,g,sc);c=rhs(h+dt*b/2,dx,g,sc);d=rhs(h+dt*c,dx,g,sc)
 h1=h+dt/6*(a+2*b+2*c+d)
 return enforce(h1,dx) if sc=='project_center' else h1
def ledger_flat():
 ts=np.linspace(0,3.6,1801); xx=5-ts
 v=exact(xx,ts)
 stress2=np.array([stress(s,xx) for s in v]).sum(0)
 integ=cumulative_simpson(xx*stress2[-2],x=ts,initial=0)
 return [float(np.interp(1.9,ts,integ)),float(integ[-1]),float(min(integ))]

def evolution(amp,beta,dx,scheme,prep=None,outer=13.,T=3.6,cfl=3):
 n=round(outer/dx); x=dx*np.arange(n+1); flat=prep is None
 if flat:
  R=x.copy();c=amp*exact(x,0)[:,:2,:].real;g=0.;p=np.zeros_like(R);v=p.copy()
 else:
  R=CubicSpline(prep['x'],prep['R'])(x);c=CubicSpline(prep['x'],prep['c'],axis=-1)(x);g=G
  p=P(R,beta);v=-beta*(1-2*(R/1.5)**2)/(1+(R/1.5)**2)**2.5
 h=np.zeros((12,len(x)),complex);h[0]=R;h[2]=p;h[3]=v
 for ii,(a,b) in enumerate(c):
  h[4+4*ii:8+4*ii]=[a,1j*b,a,-1j*b]
 h[[0,2,*range(4,12)],0]=0
 labels=np.array([4.90,4.99,4.999,5.,5.001,5.01,5.10]);xf=np.arange(round(T/dx)+1)*dx
 assert min(labels)-T>.3 and max(labels)+T<outer-T-.3
 ray=[];con=[];charges=[];err=[];circle=[]
 qual=(x>=.10)&(x<=8.9)
 jp=round(8.9/dx);gi=round(.1/dx)
 for t in xf:
  r,dat=rhs(h,dx,g,scheme,True)
  R,S,Pm,V,Rx,Sx,Px,Rxx,ro,pr,pt,fl,fields,defect=dat
  E=np.exp(2*S); F=(Rx**2-Pm**2)/E
  qminus=ro+pr-2*fl;qplus=ro+pr+2*fl
  sam=[]
  for s,qs0 in [(-1,qminus),(1,qplus)]:
   vals=CubicSpline(x,np.stack([(Pm+s*Rx)/E,R*qs0,ro,qs0]),axis=1)(labels+s*t)
   sam.append(vals.tolist())
  ray.append(sam)
  hamilton=r[2].real+Rxx-2*(V*Pm+Sx*Rx)+4*np.pi*g*R*E*(ro+pr)
  momentum=Px-Sx*Pm-V*Rx+4*np.pi*g*R*E*fl
  m=R*(1-F)/(2*G)
  mm=CubicSpline(x,m)(x,1)-4*np.pi*R**2*(ro*Rx-fl*Pm)
  con.append([max(abs(hamilton[qual])),max(abs(momentum[qual])),max(abs(mm[qual])),min(F[qual]),min(Rx[qual]),abs(defect)])
  charges.append([[simpson(n[:,:jp+1].sum(0),x=x[:jp+1]),jj[0,jp]-jj[1,jp]] for _,n,jj in fields])
  circle.append([t,float(min(ro[x<=8.9])),float(min(ro[qual])),float(min(qminus[qual])),float(max(abs(ro[qual])))])
  if flat and (abs(t-1.9)<dx/2 or abs(t-3.6)<dx/2):
   e=amp*exact(x,t); good=x<=8.9
   rr=0
   for i in range(2):
    rr=max(rr,float(max(abs(h[4+4*i,good]-e[i,0,good]))),float(max(abs(h[5+4*i,good]-1j*e[i,1,good]))))
   err.append([t,rr/amp])
  if t<xf[-1]:
   for _ in range(cfl): h=step(h,dx/cfl,dx,g,scheme)
  if not np.isfinite(h).all() or np.any(h[0,1:].real<=0) or max(abs(h[1].real))>5:
   return dict(failed=True,t=float(t),dx=dx,scheme=scheme,amp=amp)
 Z=np.array(ray);u=Z[:,:,0,:]; integ=cumulative_simpson(Z[:,:,1,:]/amp**2,x=xf,axis=0,initial=0.); gain=-4*np.pi*g*amp**2*integ; directgain=u-u[0]
 j=3; k=int(round(1.9/dx)); aidx=xf<=1.902; cs=np.array(con)
 ch=np.array(charges);err_ch=ch[:,:,0]-ch[0,:,0]+cumulative_simpson(ch[:,:,1],x=xf,axis=0,initial=0.)
 ci=np.array(circle)
 audit=dict(amp=amp,beta=beta,dx=dx,outer=outer,cfl=cfl,scheme=scheme,flat=flat,init=prep['diag'] if prep else None,
  targets=labels.tolist(),incoming_I_t19=integ[k,0].tolist(),incoming_I_final=integ[-1,0].tolist(),
  reference_t=float(xf[k]),min_I=integ[:,0].min(axis=0).tolist(),
  affine_gain_t19=gain[k,0].tolist(),metric_gain_t19=directgain[k,0].tolist(),
  max_abs_affine_error=float(np.max(abs(gain-directgain))), max_affine_incoming_error_pre=float(np.max(abs(gain[aidx,0]-directgain[aidx,0]))), max_affine_incoming_error_final=float(np.max(abs(gain[-1,0]-directgain[-1,0]))),abs_affine_error_t19=float(np.max(abs(gain[k,0]-directgain[k,0]))),
  weakest_inward_slope=float(u[:,0,:].max()),min_outward_slope=float(u[:,1,:].min()),
  constraint_sup=cs[:,:3].max(0).tolist(), min_F=float(cs[:,3].min()),min_Rx=float(cs[:,4].min()),max_conical=float(cs[:,5].max()),
  min_density_t19=float(min(ci[aidx,1])), early_constraint_sup=cs[aidx,:3].max(0).tolist(),min_density_all=float(min(ci[:,1])),min_density_excluding_center_t19=float(min(ci[aidx,2])),
  max_charge_error=np.max(abs(err_ch),axis=0).tolist(),early_charge_error=np.max(abs(err_ch[aidx]),axis=0).tolist(),charge0=ch[0,:,0].tolist(),
  exact_flat_field_error=err,t_min_center_ray=float(xf[np.argmin(integ[:,0,j])]))
 trace=np.concatenate([xf[:,None],integ[:,0,:],directgain[:,0,:],u[:,0,:],ci[:,1:]],axis=1)
 return audit,trace
if __name__=='__main__':
 print('EXACT FLAT',ledger_flat(),flush=True)
 work=sys.argv[1] if len(sys.argv)>1 else 'pilot'
 if work=='pilot':
  specs=[(.02,0,.025,'knock',None),(.02,0,.0125,'knock',None),(.06,.025,.025,'knock',(30,45,.02,'weights'))]
 else:
  specs=[(.02,0,.00625,'knock',None),(.026,.025,.0125,'knock',(30,46,.02,'weights')),
   (.0464,.025,.0125,'knock',(30,46,.02,'weights')),(.0656,.025,.0125,'knock',(30,46,.02,'weights')),
   (.0848,.025,.0125,'knock',(30,46,.02,'weights')),(.026,.025,.00625,'knock',(30,46,.02,'weights')),
   (.026,.025,.00625,'project_center',(30,46,.02,'weights')),(.026,.025,.0125,'knock',(42,46,.02,'weights')),
   (.026,.025,.0125,'knock',(42,46,.02,'project')),(.026,0.,.0125,'knock',(30,46,.02,'weights'))]
 cache={};out=[]
 for amp,beta,dx,scheme,args in specs:
  tup=(amp,beta,args)
  if args and tup not in cache:
   cache[tup]=build(amp,beta,*args); print('INITIAL',cache[tup]['diag'],flush=True)
  ret=evolution(amp,beta,dx,scheme,cache.get(tup))
  ix=len(out)
  if isinstance(ret,tuple):
   ret,trace=ret; np.save(f'{work}_trace{ix}.npy',trace)
  print('EVOLVED',ret,flush=True);out.append(ret)
  Path(f'{work}.json').write_text(json.dumps(out,indent=2)+'\n')
