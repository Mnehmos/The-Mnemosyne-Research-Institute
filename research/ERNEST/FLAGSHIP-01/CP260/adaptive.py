"""Cutting-plane proposals. The exact verifier does not import this module."""
import sys,json
from pathlib import Path
import numpy as np, cvxpy as cp
from scipy.linalg import eigh
from fractions import Fraction as F
sys.path.insert(0,'cp259')
from mass import W,mass_matrix,P
from prior import model
w=np.array(list(map(float,W)));T,_=model.whitening(w);n=len(w)
D=json.load(open('cp259/designs.json'))
def fmt(x):return str(F(str(format(x,'.11g'))))
def whiten(x):return np.einsum('ij,...ik,kl->...jl',T,x,T)
def norm(x):return np.max(abs(x),axis=(-2,-1))
def mass(r0):return np.array(mass_matrix(F(r0))).astype(float).mean(axis=2)/P
def rho(r,t):
 # Center-regular expression, using h=z/g² and j=1/g², with x=r².
 r,t=np.broadcast_arrays(r,t)
 z=w+1j*t[...,None];x=r[...,None]**2;g=x+z*z
 J=g**-2;H=z*J
 Jp=-2*g**-3;Hp=z*Jp
 return (48*model.S(H,J)+32*x[...,None]*(model.S(H,Jp)-model.S(J,Hp))).real
for rr,tt in [(.01,.72),(.17,1.88),(2.1,1.0),(13.,2.1)]:
 a=rho(np.array(rr),np.array(tt));b=model.tensor(rr,tt,w)[0]
 assert np.max(abs(a-b))<3e-13*max(np.max(abs(b)),1e-20)
def run(l,y):
 L=float(l);Y=float(y);end=L*(Y-.002)
 R=np.unique(np.r_[np.geomspace(.001,300,800),np.linspace(.025,4,251)])
 pressures=model.radial_launch(R,w)
 radius=np.unique(np.r_[np.geomspace(.001,20,160),np.linspace(.007,3,116),np.geomspace(20.1,200,22)])
 tm=np.linspace(0,end,117)
 rr,tt=np.meshgrid(radius,tm,indexing='ij')
 mats=np.concatenate([whiten(a) for a in pressures]+[whiten(rho(rr.ravel(),tt.ravel()))])
 labels=[(k,fmt(r))for k in ('pt0','q0') for r in R]+[('bulk',fmt(r),fmt(t))for r,t in zip(rr.ravel(),tt.ravel())]
 Nm=np.maximum(norm(mats),1e-40); NM=mats/Nm[:,None,None]
 initkeys=[('mass',x)for x in D['radii']]+[(p,x)for p in ('pt0','q0')for x in D['launch_dec_radii']]
 # New density hypothesis is physically stronger off-ray, but all bulk cuts precede every proposed certified stop.
 for a in json.load(open('cp259/adversaries.json')):
    if a['l']==l and a['y']==y:
       for kind,k in [('pt0','exact_launch_pt'),('q0','exact_launch_q')]:initkeys.append((kind,a[k][0]))
       r,t,*_=a['exact_neg_check_rho']
       if 0<=F(t)<=F(str(end)):initkeys.append(('bulk',r,t))
 # Several baseline on-ray times, strictly before the earliest new window stop.
 for j in range(1,20):
    t=L*Y*j/20;initkeys.append(('bulk',fmt(L-t),fmt(t)))
 def mat(k):
    name,*s=k;q=[float(F(t))for t in s]
    if name=='bulk':return -whiten(rho(np.array(q[0]),np.array(q[1])))
    if name=='mass':return whiten(mass(s[0]))
    return -whiten(model.radial_launch(q[0],w)[name=='q0'])
 keys=dict((a,mat(a))for a in initkeys)
 B=whiten(-model.integral(L,Y,w)); bscale=norm(B)
 history=[]
 for it in range(10):
    A=np.array(list(keys.values()));S=np.maximum(norm(A),1e-40);N=A/S[:,None,None]
    lim=np.array([int(k[0]=='mass')for k in keys])/S
    g=cp.Variable((n,n),PSD=True)
    cons=(cp.hstack([cp.sum(cp.multiply(g,x))for x in N])<=lim)
    P0=cp.Problem(cp.Maximize(cp.sum(cp.multiply(g,B/bscale))),[cons])
    try:P0.solve(solver='CLARABEL',tol_feas=5e-10,tol_gap_abs=5e-10,tol_gap_rel=5e-10,max_iter=250)
    except cp.SolverError:P0.solve(solver='SCS',eps=1.5e-7,max_iters=10000)
    assert g.value is not None
    dv=np.maximum(np.array(cons.dual_value)*bscale/S,0)
    e,U=eigh((g.value+g.value.T)/2);g0=(U*np.maximum(e,0))@U.T
    v=np.einsum('kij,ij->k',NM,g0); ranking=np.argsort(v)
    G=T@g0@T.T
    st=dict(iteration=it,n_constraints=len(keys),objective=float(P0.value*bscale),normalized_outside_min=float(v[ranking[0]]),status=P0.status)
    print(l,y,st,flush=True);history.append(st)
    row=dict(l=l,y=y,end=fmt(end),history=history,weights=[list(k)+[format(h,'.13g')]for k,h in zip(keys,dv) if h>1e-12],numeric_gram=G.tolist())
    Path('dual_'+l+'.json').write_text(json.dumps(row,sort_keys=True,indent=2)+'\n')
    fresh=[j for j in ranking[:120] if v[j]<-1e-7 and labels[j]not in keys]
    if not fresh:break
    for j in fresh[:12]:keys[labels[j]]=-mats[j]
if __name__=='__main__':
 L=sys.argv[1];run(L,{'3':'.30','5':'.38'}[L])
