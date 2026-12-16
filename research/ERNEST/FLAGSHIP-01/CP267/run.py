import os,sys,json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from audit import audit
HERE=Path(__file__).resolve().parent
def sample(A,geo):
 # A is the two-chirality characteristic transform for each doublet.
 co=np.stack([A[:,0,1],A[:,1,0]],axis=1).reshape(-1,A.shape[-1]).T
 cross=np.stack([A[:,0,0],A[:,1,1]],axis=1).reshape(-1,A.shape[-1]).T
 return geo,co,cross
def finalize(t,C,n,N,G):
 geom,co,cross=map(np.asarray,zip(*C))
 return audit(t,dict(geom=geom,co=co,cross=cross),G,n,N)
def write(label,arr,out,tr):
 arr.append(out)
 (HERE/(label+'.json')).write_text(json.dumps(arr,sort_keys=True,indent=2)+'\n')
 np.savetxt(HERE/(label+'_'+str(len(arr))+'.csv'),tr[::4],fmt='%.13e',delimiter=',',header='t,K,lambda,D,mu,L,P,P_cap,actual,phase,sharp_measured,sharp_wedge,triangle')
 print(label,{k:out[k] for k in ('phase_identity_err','co_ode_err','Q_identity_err','K_identity_err','wedge_overrun_max','actual_loss','wedge_deadline','n_wedge_deadlines')},flush=True)
def weak():
 p=HERE/'parent/original261';os.chdir(p);sys.path.insert(0,str(p))
 import evolve261 as e
 d=e.d;G=e.G;alpha=.1;beta=.025
 out=[]
 for mode in ('unprojected','spectral'):
  a=e.prep(alpha,beta,mode);ra=a[0]
  for h in (.00625,.003125,.0015625):
   start,cur,_=d.init(h,alpha,beta,mode,a,.05,7.75)
   t=np.arange(round(1.35/h)+3)*h
   I=np.array([2.95,3.,3.05,brentq(lambda x:ra(x)-3,2.8,3.2)])
   x0,R0,S0,A0=start
   # Charge launch interpolated from amplitudes on the initial slice, dense independent grid.
   x=np.linspace(.05,7.75,round(7.70/(h/4))+1)
   c=a[1](x) if a[1] is not None else alpha*e.m.exact(x,0)[:,:2].real
   N=CubicSpline(x,np.sum(abs(d.c_real(c))**2,axis=(0,1,2))).antiderivative()
   def grab(st,tt):
    x,r,s,ch=st;q=I-tt
    assert np.min(I-2*tt)>x0[0]+3*h and np.min(q)>x[0]+2*h and np.max(q)<x[-1]-2*h
    rr=CubicSpline(x,r);ss=CubicSpline(x,s)
    zs=CubicSpline(x,ch,axis=-1)(q)
    Q=d.az(zs);pt=np.exp(-ss(q))*Q/rr(q)**3
    return sample(zs,np.column_stack([rr(q),ss(q),rr(q,1),rr(q,1),pt,Q]))
   C=[grab(start,0)];pr=start
   for j in range(1,len(t)):
    C.append(grab(cur,t[j]));nxt=d.next_step(pr,cur,h,G,'implicit');pr,cur=cur,nxt
   geom,co,cross=map(np.asarray,zip(*C));dr=CubicSpline(t,geom[:,:,0],axis=0)(t[:-2],1)
   dr[0]=d.P(ra(I),beta)-ra(I,1);ge=geom[:-2].copy()
   ge[:,:,3]=dr+2*ge[:,:,2];ge[:,:,2]=-dr*np.exp(-2*ge[:,:,1])
   s,tr=audit(t[:-2],dict(geom=ge,co=co[:-2],cross=cross[:-2]),G,N,I)
   s.update(mode=mode,h=h);write('weak',out,s,tr)
def compact():
 p=HERE/'parent/original241';os.chdir(p);sys.path.insert(0,str(p))
 import reconstruct as q
 from prior233 import rhs,step
 from cp236 import derv
 parts,k,L,_,_=q.make()
 base=json.load(open('result.json'));best=min((u for u in parts if u[3]),key=lambda r:r[3][0]['F'])
 assert abs(best[3][0]['F']-base['extrema']['F'])<1e-9
 out=[]
 for phase,c,g,ext,_ in parts:
  if not ext:continue
  for dx in ((.005,.0025,.00125) if phase==best[0] else (.0025,)):
   ce=ext[0]['s'];x=np.arange(-round(1.60/dx),round(1.60/dx)+1)*dx
   sx=ce+x;R0,_=g.sol(sx);a,b,*_=derv(k,L,c,sx)
   H=np.zeros((8,len(x)),complex);H[0]=R0;H[4:]=[a,b,a.conj(),b.conj()]
   N=CubicSpline(x,2*(abs(a)**2+abs(b)**2)).antiderivative()
   T=np.linspace(0,.20,round(.20/(dx/4))+1);I=np.linspace(-.24,.24,193);A=[]
   for j,t in enumerate(T):
    _,v=rhs(H,dx,0.,True)
    r,s,P,_,rt,*_=v;rho,pr,pt,fl=v[8:12];D=(rt-P)*np.exp(-2*s);V=P+rt
    c0=H[4:].reshape(2,2,-1)
    Q=2*np.imag(c0[0,0].conj()*c0[0,1]-c0[1,0].conj()*c0[1,1])
    ch=np.stack((c0[:,0]+c0[:,1],c0[:,0]-c0[:,1]),axis=1)/np.sqrt(2)
    L0=I-t;assert I.min()-2*t>x[0]+8*dx and I.max()+2*t<x[-1]-8*dx
    Z=CubicSpline(x,np.column_stack([r,s,D,V,pt,Q]),axis=0)(L0)
    v2=CubicSpline(x,ch,axis=-1)(L0)[None,:,:,:]
    A.append(sample(v2,Z))
    if j+1<len(T):H=step(H,T[1],dx,0.)
   row,tr=finalize(T,A,N,I,q.G);row.update(phase=phase,dx=dx,compactness=1-ext[0]['F'])
   write('compact',out,row,tr)
if __name__=='__main__':
 (weak if sys.argv[1]=='weak' else compact)()
