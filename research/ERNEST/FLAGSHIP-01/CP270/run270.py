"""Rebuild, initialize the exact fibre, and evolve both optical margins."""
import json,sys,os
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson
from scipy.optimize import brentq
from phase import Shape,limits
root=Path(__file__).resolve().parent
p=root/'cp268/cp267/parent/original241'
sys.path.insert(0,str(p))
import reconstruct as q
from prior233 import rhs,step,source as src,G
from cp236 import derv,block,basis,spec,setup
from scipy.linalg import svd
args=sys.argv[1:]
parts,k,L,aux,info=q.make()
phase,c,g,ext,_=min((u for u in parts if u[3]),key=lambda r:r[3][0]['F'])
assert abs(phase-np.pi)<1e-13
ce=ext[0]['s']
def source(x):
    z=ce+x
    u,v,up,vp=derv(k,L,c,z)
    r,_=g.sol(z)
    return u,v,up,vp,r,np.zeros_like(r)
grid=np.linspace(-.165,.165,6601)
ll,rr=limits(grid,*source(grid)[:2])
def state(u,v,r):
    z=np.zeros((8,len(r)),complex);z[0]=r;z[4:]=[u,v,u.conj(),v.conj()]
    return z
def derivative(u,v,rp):
    return state(u,v,rp)
# One native Hamiltonian on the exactly unchanged metric; finite basis consistency only.
s,w,kn,A0,B0,_=setup(L,44.)
A,B=basis(s,k,L)
U,EE,Vt=svd(block(s,w,kn,A0,B0,g.sol(s)[0]),full_matrices=False,check_finite=False)
pts=s-ce;native0=source(pts)
def spectral(u,v):
    cv=np.r_[A0.T@(w*u),B0.T@(w*(-1j*v))]
    pp,mm=np.split(cv,2)
    a=U.T@pp;b=Vt@mm
    p=(a+b)/np.sqrt(2);m=(a-b)/np.sqrt(2)
    den=float(np.sum(abs(p)**2+abs(m)**2))
    return dict(negative_fraction=float(np.sum(abs(m)**2)/den),
      signed_energy=float(EE@(abs(p)**2-abs(m)**2)),
      unresolved_relative_charge=float(1-den/(w@(abs(u)**2+abs(v)**2))))
print('fixed support',ll,rr,'center',ce,'F',ext[0]['F'],flush=True)
def line(shape):
    x=np.linspace(-1.6,1.6,16001);u,v,up,vp,r,ss=source(x);rp=g.sol(ce+x)[1]
    U,V,Up,Vp=shape.apply(x,u,v,up,vp,r,ss)
    h0=state(u,v,r);dh0=derivative(up,vp,rp)
    h=state(U,V,r);dh=derivative(Up,Vp,rp)
    b=src(h0,dh0,0);a=src(h,dh,0)
    dQ=4*(np.imag(U.conj()*V)-np.imag(u.conj()*v))
    expected_pt=dQ/r**3
    er=dict(energy=float(np.max(abs(a[1]-b[1]))),flux=float(np.max(abs(a[4]-b[4]))),
      charge=float(np.max(abs(a[5]-b[5]))),number_current=float(np.max(abs(a[6]-b[6]))),
      pressure_identity=float(np.max(abs(a[2]-b[2]+2*expected_pt))),
      angular_identity=float(np.max(abs(a[3]-b[3]-expected_pt))),
      min_rho=float(np.min(a[1])),max_press_shift=float(np.max(abs(a[2]-b[2]))))
    u2,v2,*_=shape.apply(pts,*native0)
    er.update(spectral(u2,v2))
    assert max(er[k] for k in ('energy','flux','charge','number_current','pressure_identity','angular_identity'))<2e-11,er
    return er
def run(eta,dx):
    shape=Shape(source,ll,rr,eta);audit=line(shape)
    x=np.linspace(-1.6,1.6,round(3.2/dx)+1)
    u,v,up,vp,r,s=source(x);u,v,up,vp=shape.apply(x,u,v,up,vp,r,s)
    H=state(u,v,r)
    t=np.linspace(0,.2,round(.2/(dx/4))+1);I=np.linspace(-.24,.24,193)
    led=[];checks=[]
    for i,T in enumerate(t):
      M,Y=rhs(H,dx,0.,True)
      r,s,P,V,rx,sx,px,rxx,rho,pr,pt,fl,norm,rad=Y;C=np.exp(2*s)
      D=(rx-P)/C;O=rx+P;F=(rx**2-P**2)/C
      G0=4*np.pi*G*r*C
      ham=M[2].real+rxx-2*(V*P+sx*rx)+G0*(rho+pr)
      mom=px-sx*P-V*rx+G0*fl
      ok=abs(x)<1.30-T
      checks.append([float(np.max(abs(ham[ok]))),float(np.max(abs(mom[ok]))),float(np.min(rho[ok])),float(np.max(abs(norm[:,ok])))])
      f=CubicSpline(x,np.column_stack([D,r*O,r,rho+pr-2*fl,rho+pr+2*fl,F]),axis=0)
      a=f(I-T)
      # Same-event directions and same initial outgoing sibling independently sampled.
      a=np.c_[a,f(I+T)[:,1]]
      led.append(a)
      if i+1<len(t):H=step(H,t[1],dx,0.)
      assert np.isfinite(H).all()
    D,K,R,minus,plus,F,sibling=np.asarray(led).transpose(2,0,1)
    j=len(I)//2
    ends=[];mask=[]
    for z in range(len(I)):
      ks=np.flatnonzero((K[:-1,z]>0)&(K[1:,z]<=0))
      tx=brentq(CubicSpline(t,K[:,z]),t[ks[0]],t[ks[0]+1]) if len(ks) else None
      ends.append(tx);mask.append(t<=(tx if tx is not None else t[-1]))
    mm=np.stack(mask,axis=1)
    gain=D[0]-D
    xbest=np.unravel_index(np.argmax(np.where(mm,gain/D[0],-np.inf)),gain.shape)
    tf=ends[j] or t[-1]
    inward_ledger=-4*np.pi*G*cumulative_simpson(R*minus,x=t,initial=0,axis=0)
    tr=np.c_[t,D[:,j],K[:,j],minus[:,j],plus[:,j],sibling[:,j],gain[:,j]]
    row=dict(eta=float(eta),dx=dx,analytical=audit,checks=np.asarray(checks)[::max(1,len(t)-1)].tolist(),
      affine_balance_error=float(np.max(abs(gain-inward_ledger))),center_first_K_loss=ends[j],
      center_gain_at_cut=float(CubicSpline(t,gain[:,j])(tf)),start_D=float(D[0,j]),
      maximum_pre_loss_gain_fraction=float(gain[xbest]/D[0,xbest[1]]),best_label=float(I[xbest[1]]),best_time=float(t[xbest[0]]),
      losses=sum(y is not None for y in ends),two_way=int(np.count_nonzero((D<0)&(K>0))),
      min_rho=float(np.min(np.asarray(checks)[:,2])),domain_max_constraint=np.max(np.asarray(checks)[:,:2],axis=0).tolist(),trace=tr[::4].tolist())
    print({s:row[s] for s in row if s!='trace'},flush=True)
    return row
v=[]
def receipt():
    (root/'result270.json').write_text(json.dumps(dict(support=[float(ll),float(rr)],center=ce,ratio=float(ext[0]['F']),rows=v),sort_keys=True,indent=2)+'\n')
for eta in (0.,-.25,.25,-.75,.75,-1.5,1.5,-np.pi,np.pi):
    v.append(run(eta,.005));receipt()
best=max(v[1:],key=lambda r:(r['maximum_pre_loss_gain_fraction'],r['center_gain_at_cut']))
for h in (.0025,.00125):
    for e in (0.,best['eta']):
      v.append(run(e,h));receipt()
