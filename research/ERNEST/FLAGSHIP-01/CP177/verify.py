import json
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.integrate import solve_ivp,simpson
from previous import Star
def modes(st,k,n,ref):
 r0=1e-5;R=st.R;limit=(11 if ref==1 else 14)*R; match=.43*R
 aa0=st.metric(r0)[0];p=abs(k)
 def get(w,dense=False):
  def ode(r,Y):
   A,L,_=st.metric(r);g,h=Y
   return np.array([L*((w/A+1)*h-k*g/r),L*((1-w/A)*g+k*h/r)])
  init=[1.,(1-w/aa0)*r0/(2*p+1)] if k<0 else [(1+w/aa0)*r0/(2*p+1),1.]
  wloc=w/st.metric(limit)[0];assert wloc<1
  opts=dict(rtol=1e-9/ref,atol=1e-12/ref,method='DOP853',dense_output=dense)
  L=solve_ivp(ode,[r0,match],init,**opts)
  U=solve_ivp(ode,[limit,match],[1.,-np.sqrt((1-wloc)/(1+wloc))],**opts)
  assert L.success and U.success
  a,b=L.y[:,-1],U.y[:,-1];sx=np.linalg.norm(a);sy=np.linalg.norm(b)
  den=(a[0]*b[1]-a[1]*b[0])/(sx*sy)
  return den,L,U, float(np.dot(a,b/sy)/sy)
 old=None;q=[]
 for w in np.linspace(aa0+1e-7,min(.987,st.metric(limit)[0]-.0005),210):
  f=get(w)[0]
  if old and old[1]*f<0:
   root=brentq(lambda z:get(z)[0],old[0],w,xtol=2e-13)
   q.append(root)
   if len(q)==n:break
  old=(w,f)
 assert len(q)==n,(st.pc,R,k,n,len(q),q)
 g=np.unique(np.r_[np.geomspace(r0,.30*R,650*ref),np.linspace(.30*R,R,1200*ref),np.linspace(R,limit,3900*ref)])
 out=[]; rs=g<=match
 A,L,_=st.array(g); wgt=L/A
 for w in q:
  err,L,U,s=get(w,True)
  assert abs(err)<8e-10,(st.pc,k,w,err,ref)
  v=np.empty((2,len(g)));v[:,rs]=L.sol(g[rs]);v[:,~rs]=s*U.sol(g[~rs])
  norm=simpson(wgt*(v*v).sum(axis=0),x=g)
  v/=np.sqrt(norm)
  out.append(v)
 out=np.array(out)
 O=np.array([[simpson(wgt*(x*y).sum(axis=0),x=g) for y in out] for x in out])
 error=float(np.max(abs(O-np.eye(n))))
 assert error<1e-5,(st.pc,k,error)
 return g,np.array(q),out,error
def center(M,st,k):
    g,w,d,e=M
    aa=st.metric(g[0])[0]
    if abs(k)>1:return np.zeros((len(w),len(w))),np.zeros((len(w),len(w))),[0.,0.,0.]
    u=d[:,0 if k<0 else 1,0]/(np.sqrt(aa)*g[0]);v=w/aa*u
    C=abs(k)/(2*np.pi)
    rho=C*(np.outer(u,v)+np.outer(v,u))/2
    # κ=-1 has dominant upper component, negative mass term in N;
    # κ=+1 has dominant lower component, positive mass term in N.
    N=4*rho/3+C*np.sign(k)*np.outer(u,u)/3
    A=u@u; B=u@v;D=v@v
    tr=(4*B+np.sign(k)*A)*C/3
    # stable rationalized negative eigenvalue formula (rank-two center).
    det=-4*(C/3)**2*(A*D-B*B)
    low=2*det/(tr+np.sqrt(tr*tr-4*det))
    ev=np.linalg.eigvalsh(N)
    assert np.sum(ev<-1e-12)==1 and abs(ev[0]-low)<2e-13
    return rho,N,[float(A),float(B),float(D)]
def mat_at(M,st,k,r):
    g,w,d,e=M
    A,L,prs=st.array(r)
    # piecewise interpolation dense saved grid; center analytic comparison checks sign
    ga=np.array([np.interp(r,g,u[0]) for u in d]);hb=np.array([np.interp(r,g,u[1]) for u in d])
    D=1/(r*np.sqrt(A))[None,:];W=w[:,None]/A
    U=ga*D;V=hb*D
    UX=((W+1)*hb-k*ga/r)*D
    VX=((1-W)*ga+k*hb/r)*D
    sym=lambda z:(z+z.swapaxes(0,1))/2
    O=lambda x,y:x[:,None,:]*y[None,:,:]
    C=abs(k)/(2*np.pi)
    rho=C*sym(O(U,W*U)+O(V,W*V))
    P=C*sym(O(V,UX)-O(U,VX))
    return rho,rho+P
def optimize_positive(pairs):
    # Primal 0<=γ<=I, rho total >=0; dual price t≥0.
    def loop(t):
       val=0.;dens=0.;nt=0.;occ=[]
       for rho,N in pairs:
          w,V=np.linalg.eigh(N-t*rho)
          idx=w<-1e-12;u=V[:,idx]
          R=float(np.trace(u.T@rho@u));E=float(np.trace(u.T@N@u))
          val+=w[w<0].sum();dens+=R;nt+=E
          occ.append([int(np.count_nonzero(idx)),R,E])
       return float(val),dens,nt,occ
    t=minimize_scalar(lambda t:-loop(t)[0],bounds=(0,3.5),method='bounded',options={'xatol':3.e-10}).x
    val,rho,nt,occ=loop(t)
    free=loop(0.)
    return dict(uncapped_deficit=-free[0],uncapped_density=free[1],uncapped_occupations=free[3],density_nonnegative_dual_lower=val,t=t,dual_occupation_density=rho,dual_occupation_null=nt,max_neg_in_phase_twirl=min(np.min(np.diag(N)) for _,N in pairs),per_ch_min=[float(np.linalg.eigvalsh(N)[0]) for _,N in pairs])
def test(pc,n,ref):
 st=Star(pc,18.); ks=[-1,1,-2,2]
 MM=[modes(st,k,n if abs(k)==1 else (4 if n>=8 else 3),ref) for k in ks]
 ctr=[center(M,st,k) for k,M in zip(ks,MM)]
 r=np.unique(np.r_[np.geomspace(.0008,3.,92), np.linspace(3.1,st.R*.995,95)])
 Rt=[mat_at(M,st,k,r) for k,M in zip(ks,MM)]
 pairs=[(s,t) for s,t,_ in ctr]
 opt=optimize_positive(pairs)
 Nfit=np.stack([np.linalg.eigvalsh(z.transpose(2,0,1))[:,0] for _,z in Rt])
 Neg=-np.sum(np.minimum(Nfit,0),axis=0)
 A,_,Pr=st.array(r);flu=(1+2*Pr)*st.rhoS
 threshold=Neg*.01/flu
 witness=[]
 for idx in [0,int(np.argmin(abs(r-.20))),int(np.argmin(abs(r-1))),int(np.argmax(threshold))]:
  w=optimize_positive([(rho[:,:,idx],Z[:,:,idx]) for rho,Z in Rt]);w.update(radius=float(r[idx]),eta01_over_fluid=float(threshold[idx]))
  witness.append(w)
 # Small radius convergence of κ±1 exact formula, and higher channels vanish
 assert np.max(np.abs(Nfit[:2,0]-np.array(opt['per_ch_min'][:2])))<2e-7
 assert abs(Nfit[2,0])+abs(Nfit[3,0])<1e-7
 return dict(pc=pc,n=n,ref=ref,M=st.M,rhos=st.rhoS,modes={str(k):[M[1].tolist(),M[3],C[2]] for k,M,C in zip(ks,MM,ctr)},center=opt,radius_checks=witness,max_eta01_over_fluid=float(np.max(threshold)),max_eta01_radius=float(r[np.argmax(threshold)]))
if __name__=='__main__':
 res=[]
 for c,n,f in [(.14,5,1),(.32,5,1),(.32,9,1),(.32,9,2)]:
  v=test(c,n,f);res.append(v)
  print(v['pc'],v['n'],v['ref'],v['center'],v['max_eta01_over_fluid'],v['max_eta01_radius'],flush=True)
 json.dump(res,open('result.json','w'),indent=2)
