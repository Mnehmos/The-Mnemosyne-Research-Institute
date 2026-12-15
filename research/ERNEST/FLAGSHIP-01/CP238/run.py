import json,numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp, cumulative_simpson, simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import svd
from scipy.special import spherical_jn
from prior234 import R as Rstar, AMPL, y, yp, g0, G
DELTA=.01
TH=float(np.arctan(np.sqrt((1-DELTA)/AMPL)))
LARGE=84.
def massI():
 p=np.linspace(1,2,14001)
 return CubicSpline(p,cumulative_simpson(y(p)*(1-y(p)),x=p,initial=0))
J=massI()
fac=(16/3)*np.tan(TH)**2
def F(r):
 if r<=1:return 1.
 return 1-fac*float(J(min(2,r)))/r
def fode(s,u):
 R,phi=u
 assert R>0
 yy=y(R); M=4*(R*np.sin(TH)*yy/(8*abs(g0)*np.cos(TH)**2))*np.cos(TH)
 return [np.sqrt(F(R)),2*g0*M/R**2]
base=solve_ivp(fode,(1,LARGE),[1.,0.],rtol=2e-12,atol=2e-13,dense_output=True,max_step=.035)
assert base.success
def bg(s):
 s=np.asarray(s);z=base.sol(np.maximum(s,1.));return np.where(s<=1,s,z[0])
def phase(s):
 s=np.asarray(s);return np.where(s<=1,0.,base.sol(np.maximum(s,1.))[1])
sstar=float(solve_ivp(lambda r,q:[1/np.sqrt(F(r))],(1,Rstar),[1.],rtol=2e-12,atol=2e-13,max_step=.003).y[0,-1])
def seed(s):
 R=bg(s); a=np.sqrt(R*np.sin(TH)*y(R)/(8*abs(g0)*np.cos(TH)**2))
 u=a*np.exp(1j*phase(s));return u,u*np.exp(1j*TH)
def quadrature(L,mwidth=.13):
 n=int(np.ceil(L/mwidth));h=L/n
 u,w=np.polynomial.legendre.leggauss(8)
 s=(np.arange(n)[:,None]+.5*(1+u[None,:]))*h
 return s.ravel(),np.tile(w*h/2,n)
def basis(s,k,L,der=False):
 z=np.atleast_1d(s)[:,None]*k
 scale=np.sqrt(2/L)
 A=scale*np.sin(z)
 # Finite-box j=1/2 partner, z j1(z), with regular series at the origin.
 Q=spherical_jn(1,z);B=scale*z*Q
 if der:return A,B,scale*np.cos(z)*k,scale*(Q+z*spherical_jn(1,z,derivative=True))*k
 return A,B
def setup(L,kmax):
 s,w=quadrature(L);k=np.arange(1,int(np.floor(L*kmax/np.pi))+1)*np.pi/L
 A,B=basis(s,k,L)
 a,b=seed(s)
 v=np.r_[A.T@(w*a),B.T@(w*(-1j*b))]
 return s,w,k,A,B,v
def block(s,w,k,A,B,R):
 return np.diag(k)+A.T@((w*(1/R-1/s))[:,None]*B)
def spec(C,v):
 a,b=np.split(v,2)
 U,l,V=svd(C,full_matrices=False,lapack_driver='gesdd',check_finite=False)
 a=U.T@a;b=V@b
 plus=(a+b)/np.sqrt(2);minus=(a-b)/np.sqrt(2)
 vp=np.r_[U@plus,V.T@plus]/np.sqrt(2)
 m=np.linalg.norm(minus)**2;p=np.linalg.norm(plus)**2
 ep=float(l@abs(plus)**2);em=float(l@abs(minus)**2)
 return vp,dict(p=float(p),m=float(m),negative_fraction=float(m/(p+m)),positive_energy=ep,negative_energy_magnitude=em,signed_energy=ep-em,min_sym_E=float(l[-1]))
def exact_seed(s):
 R=bg(s);a,b=seed(s);u=np.zeros_like(R);Y=y(R)
 ok=(R>1)&(R<2)&(Y>1e-250)
 u[ok]=.5*(1/R[ok]+yp(R[ok])/Y[ok])*np.sqrt(np.array([F(r) for r in R[ok]]))
 M=4*abs(a)**2*np.cos(TH)
 p=2*g0*M/R**2
 return a,b,a*(u+1j*p),b*(u+1j*p)
def derv(k,L,c,s):
 A,B,Ax,Bx=basis(s,k,L,True);a,b=np.split(c,2)
 return A@a,1j*(B@b),Ax@a,1j*(Bx@b)
def bq(a,b,ap,bp):
 return np.array([2*np.real(1j*(a.conj()*bp+b.conj()*ap)),4*np.imag(a.conj()*b)])
def comp(R,B,Q):
 rho=-2*B/R**2+2*Q/R**3;pr=-2*B/R**2
 return np.stack([rho,pr,rho+pr,rho/2-pr/2],axis=-1)
def metric_for(L,s,B,Q,scale=1.):
 spl=CubicSpline(s,np.stack([B,Q],axis=-1)*scale**2)
 def src(s,u):
  R,m=u
  F=1-2*G*m/R
  V=np.sqrt(max(F,1e-7));b,q=spl(s)
  return [V,8*np.pi*(-b+q/R)*V]
 def near(s,u):return 1-2*G*u[1]/u[0]-1e-5
 near.terminal=True;near.direction=-1
 sinit=s[0];rho0=comp(sinit,B[0]*scale**2,Q[0]*scale**2)[0]
 m0=4*np.pi/3*rho0*sinit**3
 sol=solve_ivp(src,(sinit,L),[sinit,m0],rtol=3e-10,atol=1e-11,dense_output=True,max_step=.015,events=near)
 assert sol.success
 r,m=sol.y; fc=1-2*G*m/r
 info=dict(final_s=float(sol.t[-1]),R_final=float(r[-1]),m_final=float(m[-1]),
     min_F=float(fc.min()),peak_2Gm_R=float(1-fc.min()),idx_peak_s=float(sol.t[np.argmin(fc)]),
     completed=bool(sol.t[-1]>=L-1e-11))
 return sol,info
def turning_for(L,s,B,Q,scale,max_step=.012):
 spl=CubicSpline(s,np.stack([B,Q],axis=-1)*scale**2)
 def src(x,z):
  r,v=z;b,q=spl(x)
  return [v,(1-v*v)/(2*r)+8*np.pi*G*(b-q/r)/r]
 def turn(x,z):return z[1]
 turn.terminal=True;turn.direction=-1
 x0=s[0];rho0=float(comp(x0,B[0]*scale**2,Q[0]*scale**2)[0])
 u=solve_ivp(src,(x0,L),[x0,1-4*np.pi*G*rho0*x0*x0/3],rtol=4e-11,atol=3e-12,dense_output=True,max_step=max_step,events=turn)
 assert u.success
 R,V=u.y
 return u,dict(turn=bool(u.t[-1]<L-1e-11),s_end=float(u.t[-1]),R_end=float(R[-1]),v_end=float(V[-1]),
            curvature_at_end=float(src(u.t[-1],u.y[:,-1])[1]),min_F=float(np.min(V*V)),m_end=float(R[-1]*(1-V[-1]**2)/(2*G)))
def diag(x,k,L,coef,R):
 v=bq(*(exact_seed(x) if coef is None else derv(k,L,coef,x)))
 rho,pr,null,pt=comp(R,*v).T
 W=R*(np.minimum(0,null))
 return dict(min_null=float(null.min()),min_rho=float(rho.min()),min_at_R=float(R[np.argmin(null)]),
             neg_weight=float(-simpson(W,x=x)))
def validate_prior():
 from prior235 import new_init,initial_stress
 x=np.linspace(-1.6,1.6,641);z,t=new_init(x,'phase',0)
 R=bg(sstar+x);a,b=seed(sstar+x)
 # Constant opposite chiral phases do not affect the source or spectral fractions.
 p=a[np.argmax(abs(a))]/z[4,np.argmax(abs(a))]
 err=max(abs(a-z[4]*p).max(),abs(b-z[5]*p).max(),abs(R-z[0].real).max())
 assert err<2e-7
 dy=np.gradient(phase(sstar+x),x,edge_order=2)
 return dict(sstar=sstar,max_abs_vs_CP235=float(err),peak_abs_phase_grad=float(np.max(abs(dy))),
             seed_min_F=float(F(Rstar)),phase_step=float(phase(4)-phase(1)))
def flat_test():
 s,w,k,A,B,v=setup(9.,24.)
 nn=10
 aa=A[:,nn];bb=B[:,nn]
 ep=np.r_[A.T@(w*aa),B.T@(w*bb)]/np.sqrt(2)
 en=np.r_[A.T@(w*aa),-B.T@(w*bb)]/np.sqrt(2)
 pp,zp=spec(np.diag(k),ep);pn,zn=spec(np.diag(k),en)
 p=np.linalg.norm(pp-ep);n=np.linalg.norm(pn)
 # Independent analytic regular eigenmode equations on flat space.
 x=np.linspace(.025,8.99,307);A0,B0,Ap,Bp=basis(x,k[[nn]],9.,True)
 eq=max(abs(Bp+B0/x[:,None]-k[nn]*A0).max(),abs(-Ap+A0/x[:,None]-k[nn]*B0).max())
 grams=[abs(T.T@(w[:,None]*T)-np.eye(T.shape[1])).max() for T in [A,B]]
 assert max(p,n,eq,*grams)<1e-9
 return dict(proj_plus=float(p),proj_minus=float(n),eig=float(eq),gram=[float(a) for a in grams])
def one(L,kmax,back=False,curve=False):
 s,w,k,A,B,v=setup(L,kmax);C=block(s,w,k,A,B,bg(s))
 c,st=spec(C,v)
 x=np.linspace(1,3.4,1601);R=bg(x)
 V0=diag(x,k,L,None,R)
 W=diag(x,k,L,c,R)
 # Base proper energy = 16 pi times one chirality reduced energy
 # with the complete angular magnetic doublet not normalized by 1/sqrt(4pi).
 shift=np.array([1,np.sqrt(1+st['m']/st['p']),np.sqrt(st['signed_energy']/st['positive_energy'])])
 a0,b0=seed(s); n_input=float(w@(abs(a0)**2+abs(b0)**2))
 st.update(N_reference_quad=n_input,projection_basis_norm_error=float(abs(n_input-st['m']-st['p'])),L=L,N=len(k),k_max=float(k[-1]),seed_diag=V0,pos_diag=W,scale=shift.tolist())
 if back:
  ss=np.linspace(1e-4,L,int(np.ceil(L/.013))+1)
  raw=bq(*derv(k,L,c,ss))
  cases={}
  for i,key in enumerate(['projection','norm_match','proper_energy_match']):
   h,inf=metric_for(L,ss,*raw,scale=shift[i]);ok=inf['completed']
   h2,turn=turning_for(L,ss,*raw,scale=shift[i]);inf['second_order']=turn
   assert turn['turn'] != ok
   if h.t[-1]>x[-1]:
    metR=h.sol(x)[0]
    inf.update(diag(x,k,L,c*shift[i],metR))
   if ok:
    R1=h.sol(s)[0];cnext,states=spec(block(s,w,k,A,B,R1),c)
    inf.update(post_resolve_negative_fraction=states['negative_fraction'],post_resolve_signed_energy=states['signed_energy']*shift[i]**2)
   cases[key]=inf
  st['backreaction']=cases
  if curve:
   extra={}
   for z in [.20,.25,.30,.35,.40,.45]:
    u,r=turning_for(L,ss,*raw,z)
    if not r['turn']:
     R1=u.sol(s)[0];_,wnew=spec(block(s,w,k,A,B,R1),c)
     r['residual_neg_fraction']=wnew['negative_fraction']
    extra[str(z)]=r
   st['amplitude_scan']=extra
 if curve:
  a=bq(*exact_seed(x));b=bq(*derv(k,L,c,x))
  st['curve']=np.column_stack([x,R,comp(R,*a),comp(R,*b)]).tolist()
 return st
def main():
 val=validate_prior(); control=flat_test();rows=[]
 for L,k,b in [(12,24,False),(24,24,False),(48,24,False),(72,24,True),(36,12,False),(36,24,False),(36,36,True),(36,48,True)]:
  r=one(L,k,b,curve=L==36 and k==48)
  rows.append(r);print({u:v for u,v in r.items() if u!='curve'},flush=True)
 Path('result.json').write_text(json.dumps(dict(setup=val,flat=control,rows=rows),indent=1)+'\n')
if __name__=='__main__':main()
