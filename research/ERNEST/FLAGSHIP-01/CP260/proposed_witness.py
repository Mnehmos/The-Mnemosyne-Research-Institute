"""Candidate lower witnesses. Select mix before the interval check, then freeze."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from adaptive import rho, model, w
old=np.array([[float(x)for x in r]for r in json.load(open('cp259/prior/mixture_exact.json'))['coefficients']])
rg=np.geomspace(.001,200,480)
rq,weight=np.polynomial.legendre.leggauss(100)
def metric(r):
 s=r*(rq+1)/2
 return np.einsum('k,k,kij->ij',weight,s*s,rho(s,np.zeros(len(s))))
real_grid=np.unique(np.r_[np.geomspace(.001,80,211),np.linspace(.005,4.,270)])
Gs=np.array([metric(r)for r in np.geomspace(.08,18,101)])
Bo=max(np.einsum('kij,ij->k',Gs,old.T@old))
rows=[]
for q,y,tmax in [('3',.3,.903),('5',.38,1.902)]:
 G=np.asarray(json.load(open(f'dual_{q}.json'))['numeric_gram'])
 d,U=eigh((G+G.T)/2);ii=d>max(d)*1e-9
 raw=(U[:,ii]*np.sqrt(d[ii])).T
 pp,pm=model.radial_launch(rg,w)
 r,t=np.meshgrid(real_grid,np.linspace(0,tmax,260),indexing='ij')
 A=rho(r,t)*(1+r[...,None,None]**2)**4
 for j in [1,2,5,10,20,35,50,75]:
    f=j/100
    C=np.r_[np.sqrt(1-f)*raw,np.sqrt(f/Bo)*old]
    Z=np.rint(C*1e7)/1e7
    X=Z.T@Z
    c0=np.min(np.einsum('kij,ij->k',pp,X)*(1+rg*rg)**4)
    c1=np.min(np.einsum('kij,ij->k',pm,X)*(1+rg*rg)**4)
    c2=np.min(np.einsum('rtij,ij->rt',A,X))
    Im=np.einsum('ij,ij->',model.integral(float(q),y,w),X)
    numer=-Im/max(np.einsum('kij,ij->k',Gs,X))
    print(q,j,len(C),c0,c1,c2,numer,flush=True)
    rows.append(dict(ell=q,mix=j,coeffs=[[format(v,'.7f')for v in row]for row in Z],rho_dense_min=float(c2),pt_dense_min=float(c0),q_dense_min=float(c1),rough_gain_at_unit_sampled_mass=float(numer),Tmax=format(tmax,'.3f')))
json.dump(rows,open('proposed_witnesses.json','w'),indent=2)
