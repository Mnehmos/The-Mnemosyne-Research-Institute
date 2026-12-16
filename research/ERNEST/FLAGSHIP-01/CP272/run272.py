"""Fixed spectral and strong norm test of nonlocalized amplitude tangent."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.linalg import svd,null_space
from numpy.polynomial.legendre import leggauss
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p/'cp268/cp267/parent/original241'))
from reconstruct import make
from cp236 import basis,block,bq,derv,G
parts,k,L,*_=make()
ph,base,geometry,ext,_=min((u for u in parts if u[3]),key=lambda r:r[3][0]['F'])
center=ext[0]['s'];t0=.026897038468222334
def quad(lo,hi,step,n):
 x,w=leggauss(n);m=int(np.ceil((hi-lo)/step));d=(hi-lo)/m
 return (lo+(np.arange(m)[:,None]+(x+1)[None,:]/2)*d).ravel(),np.tile(w*d/2,m)
def source(x):
 A,B,Ax,Bx=basis(x,k,L,True);u,v=np.split(base,2);r,_=geometry.sol(x)
 u,w,ux,wx=A@u,B@v,Ax@u,Bx@v
 Hu=wx+w/r;Hw=-ux+u/r
 rho=4*np.real(u.conj()*Hu+w.conj()*Hw)/r**2
 bb,Q=bq(u,1j*w,ux,1j*wx)
 assert np.max(abs(rho-(-2*bb/r**2+2*Q/r**3)))<5e-10
 return u,w,Hu,Hw,r
def real(z):return np.c_[z.real,-z.imag]
def rep(cut,nquad):
 x,w=quad(0,L,.095,nquad)
 ks=np.arange(1,int(np.floor(L*cut/np.pi))+1)*np.pi/L
 A,B=basis(x,ks,L);U,E,Vh=svd(block(x,w,ks,A,B,geometry.sol(x)[0]),full_matrices=False,check_finite=False)
 order=np.argsort(E);E=E[order];U=U[:,order];V=Vh.T[:,order]
 outs=[]
 for maxE in (6.,10.,18.,28.):
  kE=E<=maxE;en=E[kE];u=U[:,kE]/np.sqrt(2);v=V[:,kE]/np.sqrt(2)
  W=np.sqrt(1+en**2)
  def get(xx):
   A,B,Ax,Bx=basis(xx,ks,L,True);u0,v0,hu,hv,R=source(xx)
   au=A@u;av=B@v;ahu=(Bx@v)+(B@v)/R[:,None];ahv=-(Ax@u)+(A@u)/R[:,None]
   Uf=u0[:,None];Vf=v0[:,None];Hu=hu[:,None];Hv=hv[:,None]
   den=real((Uf.conj()*ahu+Vf.conj()*ahv+Hu.conj()*au+Hv.conj()*av)/W)
   az=real(4*(Uf.conj()*av+Vf.conj()*au)/W)
   num=real(2*(Uf.conj()*au+Vf.conj()*av)/W)
   pup=real((Uf+1j*Vf).conj()*(au+1j*av)/W)
   pdn=real((Uf-1j*Vf).conj()*(au-1j*av)/W)
   # Return nominal projected coefficient relation independently of actual derivatives.
   gal=real((Uf.conj()*au*en+Vf.conj()*av*en+Hu.conj()*au+Hv.conj()*av)/W)
   return den,az,num,pup,pdn,gal,au,av,ahu,ahv,R
  a=get(x); w0=x*0
  u0,v0,*_=source(x)
  gam=(a[6].T@(w*1j*u0)+a[7].T@(w*1j*v0))*W
  gvec=np.r_[gam.real,gam.imag]
  N=w@a[2]
  C=null_space(np.stack([N/np.linalg.norm(N),gvec/np.linalg.norm(gvec)]),rcond=1e-12)
  # A second nonnested mesh on which no direction is selected.
  tx,tw=quad(.00001,L-.00001,.073,nquad+1);held=get(tx)
  qx,qw=quad(center-2*t0,center,.004,nquad);q=get(qx)
  # delta q = 8 delta e/R² - 2 delta Q/R³.
  gain=qw@(4*np.pi*G*q[1]/q[-1][:,None]**2)
  gain_full=qw@(-16*np.pi*G*q[0]/q[-1][:,None]+4*np.pi*G*q[1]/q[-1][:,None]**2)
  D=np.sqrt(w)[:,None]*a[0]
  positive_projection_error=float(np.linalg.norm(np.sqrt(w)[:,None]*(a[0]-a[5]))/np.linalg.norm(D))
  # Relative realized differential operator defect, not just eigenvector membership.
  defect_norm=float(np.sqrt(np.sum(w[:,None]*((a[8]-a[6]*en)**2+(a[9]-a[7]*en)**2))/np.sum(en**2)))
  rows=[]
  for strict in (False,True):
   F=D if not strict else np.vstack((D,np.sqrt(w)[:,None]*a[3],np.sqrt(w)[:,None]*a[4]))
   PP,sg,Vt=svd(F@C,full_matrices=False,check_finite=False)
   h=Vt@(C.T@gain)
   rr=[]
   for ridge in (1.,.1,.01,.001,.0001,.00001):
    v=h/(sg**2+(ridge*sg[0])**2)
    d=C@(Vt.T@v/np.linalg.norm(v))
    am=d[:len(en)]+1j*d[len(en):]
    uu=held[6]@(am/W);vv=held[7]@(am/W)
    hh=held[8]@(am/W);ii=held[9]@(am/W)
    quadR=np.real(uu.conj()*hh+vv.conj()*ii)
    gg=held[0]@d
    f=lambda x:float(np.sqrt(tw@(abs(x)**2)))
    # Approximate characteristic number variation in the core and global norms.
    rr.append(dict(ridge=ridge,proxy=float(gain@d),full_proxy=float(gain_full@d),density_training=float(np.linalg.norm(a[0]@d*np.sqrt(w))),
      held_density=f(gg),held_characteristic=float(np.hypot(f(held[3]@d),f(held[4]@d))),held_density_sup=float(max(abs(4*gg/held[-1]**2))),
      held_norm_first=float(tw@(held[2]@d)),L2_norm=float(np.linalg.norm(am/W)),held_density_quadratic=f(quadR),
      density_residual_at_0p1=f(.1*gg+.01*quadR),spectral_projection_delta_e=f((held[0]-held[5])@d)))
   rows.append(dict(strict=strict,rank_at_1e_8=int(sum(sg>sg[0]*1e-8)),rank_at_1e_5=int(sum(sg>sg[0]*1e-5)),min_ratio=float(sg[-1]/sg[0]),proxy_norm=float(np.linalg.norm(h)),pareto=rr))
  z=dict(max_E=maxE,nmode=len(en),strong_ridge=rows,spectral_defect_rms=defect_norm,projected_vs_differential_density=positive_projection_error)
  print('cut',cut,nquad,'band',maxE,'modes',len(en),'bounds',[(x['rank_at_1e_5'],x['pareto'][0]['proxy'],x['pareto'][-1]['proxy'],x['pareto'][-1]['held_density']) for x in rows],flush=True)
  outs.append(z)
 return dict(cut=cut,quad_order=nquad,n=len(ks),bands=outs)
out=dict(center=center,t0=t0,ninitial=float(ext[0]['F']),runs=[])
for cutoff,nq in ((44,8),(72,8),(100,10)):
 out['runs'].append(rep(cutoff,nq));(p/'result272.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
